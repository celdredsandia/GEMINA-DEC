#include "gemina/system/run.hpp"

#include <cmath>
#include <filesystem>
#include <limits>
#include <map>

#include "gemina/core/logging.hpp"
#include "gemina/core/petsc_options.hpp"
#include "gemina/ic/scaled_fields.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/eigen_run.hpp"
#include "gemina/system/simulation.hpp"
#include "gemina/system/steady_run.hpp"

namespace gemina {

namespace {

// The run block of @p config: exactly one of timestepping, steady and eigen.
std::string run_kind(const Config& config)
{
    std::string kind;
    int count = 0;
    for (const char* k : {"timestepping", "steady", "eigen"})
        if (config.has(k)) {
            kind = k;
            count += 1;
        }
    if (count != 1) throw ConfigError(config.path(), "give exactly one of timestepping, steady and eigen");
    return kind;
}

} // namespace

ModelRun::ModelRun(MPI_Comm comm, const Config& config, std::string config_path, const std::string& kind)
    : comm_(comm), config_(config), config_path_(std::move(config_path))
{
    register_builtin_components();
    Config::clear_defaults_used();
    config_.expect_keys({"mesh", "model", "initial-conditions", "timestepping", "steady", "eigen", "output", "petsc", "scales"});
    if (run_kind(config_) != kind)
        throw ConfigError(config_.path(), "expected a '" + kind + "' block, got '" + run_kind(config_) + "'");

    const Config output = config_.child_or_empty("output");
    output.expect_keys({"directory", "stats_every", "fields_every", "exact_fields", "log_level", "units", "wall_layer"});
    if (output.has("log_level")) set_log_level(parse_log_level(output.get<std::string>("log_level")));
    directory_ = output.get<std::string>("directory", "");
    stats_every_ = output.get<int>("stats_every", 1);
    fields_every_ = output.get<int>("fields_every", 0);
    if (stats_every_ < 1) throw ConfigError(output.child("stats_every").path(), "must be at least 1");
    if (fields_every_ < 0) throw ConfigError(output.child("fields_every").path(), "must be 0 or more");
    exact_fields_ = output.get<bool>("exact_fields", false);
    const Real wall_layer = output.get<Real>("wall_layer", 0.0);
    if (!(wall_layer >= 0 && wall_layer < 0.5)) throw ConfigError(output.child("wall_layer").path(), "must be at least 0 and below 0.5");

    insert_petsc_options(config_.child_or_empty("petsc"));

    const Config mesh = config_.child("mesh");
    const Config model = config_.child("model");
    const Config sc = config_.child_or_empty("scales");
    std::shared_ptr<const Scales> scales;
    if (!sc.is_null()) {
        if (kind != "timestepping") throw ConfigError(sc.path(), "only time runs (timestepping) take scales");
        scales = Scales::create(sc, model, mesh.get<int>("dim"));
    }
    if (output.has("units")) {
        const auto units = output.get<std::string>("units");
        const std::string where = output.child("units").path();
        if (units != "physical" && units != "scaled") throw ConfigError(where, "must be physical or scaled");
        scaled_output_ = units == "scaled";
        if (scaled_output_ && !scales) throw ConfigError(where, "scaled needs a scales block");
    } else if (scales) {
        output.note_default("units", std::string("physical"));
    }
    ctx_ = DecContext::create(comm_, mesh, scales);

    const std::string type = model.get<std::string>("type", "metriplectic");
    system_ = SystemRegistry::instance().create(type, model.has("type") ? model.child("type").path() : model.path(), ctx_,
                                                model);
    if (scales && !system_->supports_scales())
        throw ConfigError(sc.path(), "model.type '" + type + "' does not support scaled variables yet");
    if (!ctx_->uniform_cells() && !system_->supports_layouts())
        throw ConfigError(mesh.child("layout").path(), "model.type '" + type + "' needs equal cells (uniform-primal)");
    system_->check_run_kind(kind, config_);
    frame_ = std::make_unique<OutputFrame>(system_->variables(), scaled_output_);

    const Config icc = config_.child("initial-conditions");
    icc.expect_keys({"name", "params"});
    ic_ = make_initial_condition(icc.get<std::string>("name"), icc.child("name").path(), ctx_, icc.child_or_empty("params"));

    state_ = std::make_unique<State>(system_->variables().make_state());
    system_->initialize(*ic_, *state_);
    exact_ = std::make_unique<State>(system_->variables().make_state());
    // An exact solution has to hold after the start too: in an inhomogeneous medium the Maxwell
    // initial conditions only give the initial state.
    // A flow map known at multiples of its period only gives the exact solution at those times.
    has_exact_ = (system_->exact_state(*ic_, 1.0, *exact_) || system_->exact_at_some_times_only()) &&
                 system_->exact_state(*ic_, 0.0, *exact_);
    exact_now_ = has_exact_;
    if (has_exact_) {
        try {
            for (const auto& v : system_->variables().all())
                measures_.push_back(v.boundary ? nullptr : std::make_unique<FormMeasures>(ctx_->space(v.type)));
        } catch (const std::exception&) {
            // A space whose dual cells are laid out differently has no measures: only error_<var> then.
            measures_.clear();
        }
    }
    if (wall_layer > 0) {
        const auto& per = ctx_->periodic();
        if (std::all_of(per.begin(), per.end(), [](bool p) { return p; }))
            throw ConfigError(output.child("wall_layer").path(), "the mesh has no walls");
        for (const auto& v : system_->variables().all())
            interior_.push_back(v.boundary || measures_.empty() ? nullptr
                                                                : std::make_unique<declib::Form>(interior_mask(
                                                                      ctx_->space(v.type), *ctx_, wall_layer)));
    }
    if (exact_fields_ && !has_exact_)
        throw ConfigError(output.child("exact_fields").path(), "the initial condition has no exact solution to write");

}

ModelRun::~ModelRun() = default;

void ModelRun::add_errors(StatsRow& row) const
{
    if (has_exact_) {
        for (std::size_t i = 0; i < system_->variables().size(); ++i) {
            if (!system_->has_exact_variable(i)) continue;
            const std::string& name = system_->variables()[i].name;
            const FormMeasures* m = measures_.empty() ? nullptr : measures_[i].get();
            const int r = m ? m->rank() : 1;
            if (!exact_now_) {
                const Real nan = std::numeric_limits<Real>::quiet_NaN();
                row.add("error_" + name, nan, Unit::one());
                if (!m) continue;
                for (const char* norm : {"l1", "l2", "linf"}) {
                    row.add(std::string("error_") + norm + "_" + name, nan, Unit::one());
                    for (int c = 0; c < r && r > 1; ++c)
                        row.add(std::string("error_") + norm + "_" + name + "_" + std::to_string(c), nan, Unit::one());
                }
                continue;
            }
            declib::Form diff = (*state_)[i].copy();
            diff.axpy(-1, (*exact_)[i]);
            const Real ref = (*exact_)[i].norm2();
            row.add("error_" + name, ref > 0 ? diff.norm2() / ref : diff.norm2(),
                    ref > 0 ? Unit::one() : coefficient_unit(system_->variables()[i]));
            if (!m) continue;
            const Unit linf = Unit::value(name), l1 = linf * Unit::length(ctx_->dim()), l2 = linf * Unit::length(0.5 * ctx_->dim());
            const std::map<std::string, Unit> units{{"l1", l1}, {"l2", l2}, {"linf", linf}};
            const std::vector<std::pair<const char*, std::vector<Real>>> fibers{
                {"l1", r > 1 ? m->fiber_l1(diff) : std::vector<Real>{}},
                {"l2", r > 1 ? m->fiber_l2(diff) : std::vector<Real>{}},
                {"linf", r > 1 ? m->fiber_linf(diff) : std::vector<Real>{}}};
            row.add("error_l1_" + name, m->l1(diff), l1);
            row.add("error_l2_" + name, m->l2(diff), l2);
            row.add("error_linf_" + name, m->linf(diff), linf);
            if (!interior_.empty()) {
                const declib::Form inside = entrywise_product(diff, *interior_[i]);
                row.add("error_l1_interior_" + name, m->l1(inside), l1);
                row.add("error_l2_interior_" + name, m->l2(inside), l2);
                row.add("error_linf_interior_" + name, m->linf(inside), linf);
            }
            for (const auto& [norm, values] : fibers)
                for (std::size_t c = 0; c < values.size(); ++c)
                    row.add(std::string("error_") + norm + "_" + name + "_" + std::to_string(c), values[c], units.at(norm));
        }
        if (exact_now_) system_->field_errors(*ic_, exact_time_, *state_, row);
    }
}

bool ModelRun::refresh_exact(Real t)
{
    exact_time_ = t / time_size();
    exact_now_ = has_exact_ && system_->exact_state(*ic_, exact_time_, *exact_);
    return exact_now_;
}

void ModelRun::make_directory() const
{
    if (directory_.empty()) return;
    int rank = 0;
    MPI_Comm_rank(comm_, &rank);
    if (rank == 0) std::filesystem::create_directories(directory_);
    MPI_Barrier(comm_);
}

void ModelRun::check_finite(const StatsRow& row, const std::string& where) const
{
    for (const auto& [k, v] : row.entries()) {
        // Errors are NaN where the exact solution is not known.
        if (!exact_now_ && k.rfind("error_", 0) == 0) continue;
        if (!std::isfinite(v)) throw Error("statistic '" + k + "' is not finite " + where);
    }
}

std::unique_ptr<ModelRun> make_run(MPI_Comm comm, const Config& config, std::string config_path)
{
    const std::string kind = run_kind(config);
    if (kind == "steady") return std::make_unique<SteadyRun>(comm, config, std::move(config_path));
    if (kind == "eigen") return std::make_unique<EigenRun>(comm, config, std::move(config_path));
    return std::make_unique<Simulation>(comm, config, std::move(config_path));
}

} // namespace gemina
