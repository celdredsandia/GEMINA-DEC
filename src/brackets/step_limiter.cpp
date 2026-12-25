#include "gemina/brackets/step_limiter.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>

#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;

/// Donor-cell substeps of one step; more means a step far beyond the transport's own limit.
constexpr int max_substeps = 50;
/// The widening of bounds other than 0, relative to themselves.
constexpr Real slack = 1e-14;
/// The part of a density that a limited step leaves in a cell, so that round-off does not make it negative.
constexpr Real reserve = 1e-14;
/// Added to that part: a cell with less than this counts as empty, before products of its content lose digits near the
/// smallest number that a double can hold.
constexpr Real floor_content = 1e-290;
/// Added to the square of the largest mass flux, so that a fluid at rest has a ratio.
constexpr Real no_flux = 1e-200;
/// Below this part of the largest mass flux the face ratio comes from the unit flux instead of a quotient of fluxes.
constexpr Real small_flux = 1e-3;

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("step_limiter: PETSc error");
}

Real largest(const declib::Form& f)
{
    PetscReal v = 0;
    check(VecMax(f.global_vec(), nullptr, &v));
    return v;
}

Real least(const declib::Form& f)
{
    PetscReal v = 0;
    check(VecMin(f.global_vec(), nullptr, &v));
    return v;
}

/// a / b, and 0 where b is 0.
void divide(const declib::Form& a, const declib::Form& b, declib::Form& out)
{
    check(VecPointwiseDivide(out.global_vec(), a.global_vec(), b.global_vec()));
}

StepLimiter::Bounds read_bounds(const Config& block)
{
    StepLimiter::Bounds b;
    block.expect_keys({"bounds", "lower", "upper"});
    const auto kind = block.get<std::string>("bounds", "positive");
    using Kind = StepLimiter::Bounds::Kind;
    if (kind == "local") b.kind = Kind::Local;
    else if (kind == "global") b.kind = Kind::Global;
    else if (kind == "none") b.kind = Kind::None;
    else if (kind != "positive") throw ConfigError(block.child("bounds").path(), "must be positive, local, global or none");
    const bool lower = block.has("lower"), upper = block.has("upper");
    if (!lower && !upper) return b;
    if (b.kind != Kind::Global) throw ConfigError(block.child(lower ? "lower" : "upper").path(), "needs bounds: global");
    if (lower != upper) throw ConfigError(block.path(), "give both lower and upper, or neither for those of the initial state");
    b.given = true;
    b.lower = block.get<Real>("lower");
    b.upper = block.get<Real>("upper");
    if (!(b.lower < b.upper)) throw ConfigError(block.child("lower").path(), "must be below upper");
    return b;
}

} // namespace

StepLimiter::StepLimiter(const Config& block) : path_(block.path())
{
    block.expect_keys({"default", "per_variable", "equilibrium"});
    const auto equilibrium = block.get<std::string>("equilibrium", "cap");
    if (equilibrium != "cap" && equilibrium != "none") throw ConfigError(block.path() + ".equilibrium", "must be cap or none");
    caps_sources_ = equilibrium == "cap";
    if (block.has("default")) default_ = read_bounds(block.child("default"));
    const Config each = block.child_or_empty("per_variable");
    if (each.is_null()) return;
    for (const auto& name : each.keys()) per_variable_.emplace_back(name, read_bounds(each.child(name)));
}

StepLimiter::~StepLimiter() = default;

void StepLimiter::bind(const VariableSet& vars, const std::vector<std::string>& names)
{
    if (!vars.contains("h")) throw ConfigError(path_, "needs the depth 'h' (a shallow water model)");
    for (const auto& [name, b] : per_variable_)
        if (std::find(names.begin(), names.end(), name) == names.end())
            throw ConfigError(path_ + ".per_variable." + name, "the bracket carries no density '" + name + "' with h");
    ih_ = vars.index("h");
    cells_ = vars.space("h");
    try {
        limiter_ = declib::FluxLimiter::create(cells_);
        upwind_ = declib::FaceValue::create(cells_);
        minimum_ = declib::NeighbourExtremum::create(cells_, declib::Extremum::Minimum);
        maximum_ = declib::NeighbourExtremum::create(cells_, declib::Extremum::Maximum);
    } catch (const declib::Error& e) {
        throw ConfigError(path_, e.what());
    }
    faces_ = limiter_->fluxes();
    d_ = declib::ExteriorDerivative::create(faces_);
    moved_ = std::make_shared<declib::Form>(faces_->zeros());
    for (auto* f : {&h0_, &h1_}) *f = std::make_shared<declib::Form>(cells_->zeros());
    for (auto* f : {&outflow_, &scratch_}) *f = std::make_unique<declib::Form>(cells_->zeros());
    densities_.clear();
    carried_.clear();
    for (const auto& name : names) {
        carried_.emplace_back(name, vars.index(name));
        Density q;
        q.bounds = default_;
        for (const auto& [other, b] : per_variable_)
            if (other == name) q.bounds = b;
        if (q.bounds.kind == Bounds::Kind::None) continue;
        if (q.bounds.given) {
            const Unit unit = Unit::value(name) / Unit::value("h");
            q.bounds.lower = vars.context().scaled(q.bounds.lower, unit);
            q.bounds.upper = vars.context().scaled(q.bounds.upper, unit);
        }
        q.index = vars.index(name);
        q.name = name;
        q.active = name == "S";
        q.theta = std::make_shared<declib::Form>(faces_->zeros());
        q.theta->fill(1);
        densities_.push_back(std::move(q));
    }
}

const StepLimiter::Density* StepLimiter::find(std::size_t index) const
{
    for (const auto& q : densities_)
        if (q.index == index) return &q;
    return nullptr;
}

bool StepLimiter::keeps_positive(std::size_t index) const
{
    const Density* q = find(index);
    // The ratios of the start of the step are not negative, whatever the bounds.
    return q && (q->bounds.kind != Bounds::Kind::Global || !q->bounds.given || q->bounds.lower >= 0);
}

void StepLimiter::initialized(const State& x)
{
    for (auto& q : densities_) {
        if (q.bounds.kind != Bounds::Kind::Global || q.bounds.given) continue;
        divide(x[q.index], x[ih_], *scratch_);
        q.bounds.lower = least(*scratch_);
        q.bounds.upper = largest(*scratch_);
    }
}

std::map<std::size_t, declib::Expr> StepLimiter::ratios(StageGraph& stage, const Fluxes& f) const
{
    using Kind = Bounds::Kind;
    const declib::ScalarExpr& dt = stage.dt();
    const Real part = 1.0 / stage.substeps();
    const declib::Expr& h0 = stage.start().at(ih_);
    const declib::Expr M = f.mass, mass_side = stage.held(M, "mass flux of the sides"), Mdt = dt * M;
    const declib::Expr dM = (*d_)(Mdt), h1 = h0 - dM;
    stage.watch(Mdt, moved_);
    stage.watch(h0, h0_);
    stage.watch(h1, h1_);

    declib::Form ones = cells_->zeros();
    ones.fill(1);
    const declib::Expr one = declib::Expr::constant(std::move(ones), "1");
    // a / b, and a where b is 0, as a is then.
    const auto quotient = [](const declib::Expr& a, const declib::Expr& b) { return vw::divide(a, b + vw::step(-vw::abs(b))); };
    // The unlimited ratio is the quotient of the fluxes, and where the mass flux is small, continuously, the
    // quotient for a unit flux.
    const declib::Expr MM = vw::multiply(M, M);
    const declib::ScalarExpr e2 = (small_flux * small_flux) * declib::max_of(MM) + no_flux;
    const auto extended = [](const declib::Expr& c, Real sign) { return c + (sign * slack) * vw::abs(c); };

    std::map<std::size_t, declib::Expr> out;
    for (std::size_t k = 0; k < densities_.size(); ++k) {
        const Density& q = densities_[k];
        const declib::Expr& a0 = stage.start().at(q.index);
        declib::Form unit = faces_->zeros();
        unit.fill(1);
        const declib::Expr high = vw::divide(e2 * quotient(f.units.at(k), f.unit) + vw::multiply(f.flux.at(k), M),
                                             MM + e2 * declib::Expr::constant(std::move(unit), "1"));

        // The ratio of the donor cell, or its mean over the substeps, and the ratios that bound the result.
        const declib::Expr& sides = q.active ? mass_side : M;
        declib::Expr cup, cmin, cmax, a = a0, h = h0;
        for (int l = 0; l < stage.substeps(); ++l) {
            const declib::Expr c = vw::divide(a, h);
            if (q.bounds.kind == Kind::Local) {
                const declib::Expr low = (*minimum_)({c}), up = (*maximum_)({c});
                cmin = cmin ? vw::min(cmin, low) : low;
                cmax = cmax ? vw::max(cmax, up) : up;
            }
            const declib::Expr side = (*upwind_)({c, sides});
            cup = cup ? cup + part * side : part * side;
            if (l + 1 == stage.substeps()) break;
            a = a - part * (*d_)(vw::multiply(side, Mdt));
            h = h - part * dM;
        }
        const declib::Expr low = a0 - (*d_)(vw::multiply(cup, Mdt));

        // c_min h_1 and c_max h_1, and a trace of a density that is not negative.
        declib::Expr trace = vw::plus(reserve * (vw::abs(a0) + vw::abs(low)), floor_content), lower, upper;
        if (q.bounds.kind == Kind::Positive) {
            lower = trace;
        } else {
            if (q.bounds.kind == Kind::Global) {
                lower = (q.bounds.lower - slack * std::abs(q.bounds.lower)) * h1;
                upper = (q.bounds.upper + slack * std::abs(q.bounds.upper)) * h1;
            } else {
                lower = vw::multiply(extended(cmin, -1), h1);
                upper = vw::multiply(extended(cmax, 1), h1);
            }
            const declib::Expr positive = vw::step(declib::min_of(a0) * one); // 1 if no cell is negative, else 0
            trace = vw::multiply(positive, trace);
            lower = vw::multiply(positive, vw::max(lower, trace)) + vw::multiply(vw::plus(-positive, 1.0), lower);
        }
        stage.withhold(q.index, trace);

        const declib::Expr A = high - cup, flux = vw::multiply(A, Mdt);
        const declib::Expr theta = stage.decreasing(faces_, "limiter of " + q.name, [&](const declib::Expr& most) {
            return limiter_->factors(low, lower, upper, flux, most).frozen();
        });
        stage.watch(theta, q.theta);
        out[q.index] = cup + vw::multiply(theta, A);
    }
    return out;
}

int StepLimiter::substeps_needed() const
{
    // The mass moves in a straight line from h_0 to h_1, so no cell holds less than the smaller of the two.
    if (!(least(*h1_) > 0)) {
        std::ostringstream msg;
        msg << path_ << ": a sweep of the step takes the last of h out of a cell (h / h_0 down to ";
        divide(*h1_, *h0_, *scratch_);
        msg << least(*scratch_) << "); reduce the time step";
        throw Error(msg.str());
    }
    limiter_->outflow(*moved_, *outflow_);
    divide(*outflow_, *h0_, *scratch_);
    outflow_number_ = largest(*scratch_);
    if (!(outflow_number_ > 1)) return 1;
    check(VecPointwiseMin(scratch_->global_vec(), h0_->global_vec(), h1_->global_vec()));
    divide(*outflow_, *scratch_, *scratch_);
    const Real needed = std::ceil(largest(*scratch_));
    if (needed > max_substeps) {
        std::ostringstream msg;
        msg << path_ << ": the step moves " << needed << " times the mass of a cell; reduce the time step";
        throw Error(msg.str());
    }
    return static_cast<int>(needed);
}

void StepLimiter::statistics(const State& x, StatsRow& row) const
{
    row.add("max_outflow_number", outflow_number_, Unit::one());
    for (const auto& q : densities_) {
        PetscScalar sum = 0;
        check(VecSum(q.theta->global_vec(), &sum));
        row.add("mean_limiter_theta_" + q.name, PetscRealPart(sum) / static_cast<Real>(q.theta->space().global_size()), Unit::one());
    }
    for (const auto& [name, index] : carried_) {
        const Unit unit = Unit::value(name) / Unit::value("h");
        const auto ratio = [this, i = index](const StateExprs& v) { return vw::divide(v.at(i), v.at(ih_)); };
        row.add("min_ratio_" + name, stats_(x, "min ratio " + name, [&](const StateExprs& v) { return declib::min_of(ratio(v)); }),
                unit);
        row.add("max_ratio_" + name, stats_(x, "max ratio " + name, [&](const StateExprs& v) { return declib::max_of(ratio(v)); }),
                unit);
    }
}

} // namespace gemina
