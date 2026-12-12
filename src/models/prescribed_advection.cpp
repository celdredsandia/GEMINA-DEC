#include "gemina/models/prescribed_advection.hpp"

#include <algorithm>
#include <cmath>

#include <petscvec.h>

namespace gemina {

std::shared_ptr<const declib::ExtrusionScheme> make_transport_scheme(const Config& transport)
{
    transport.expect_keys({"reconstruction", "velocity_order", "weno_epsilon", "upwind_switch", "switch_width", "bound",
                           "bound_kappa", "ratio_bounds", "ratio_band", "ratio_relaxation"});
    declib::ExtrusionOptions opt;
    const auto rec = transport.get<std::string>("reconstruction", "upwind");
    if (rec == "centered") opt.reconstruction = declib::Reconstruction::Centered;
    else if (rec == "upwind") opt.reconstruction = declib::Reconstruction::Upwind;
    else if (rec == "weno3") opt.reconstruction = declib::Reconstruction::WENO3;
    else if (rec == "weno5") opt.reconstruction = declib::Reconstruction::WENO5;
    else
        throw ConfigError(transport.child("reconstruction").path(),
                          "unknown reconstruction '" + rec + "' (known: centered, upwind, weno3, weno5)");
    opt.velocity_order = transport.get<int>("velocity_order", 2);
    if (opt.velocity_order != 2 && opt.velocity_order != 4 && opt.velocity_order != 6)
        throw ConfigError(transport.child("velocity_order").path(), "must be 2, 4 or 6");
    if (opt.reconstruction == declib::Reconstruction::WENO3 || opt.reconstruction == declib::Reconstruction::WENO5)
        opt.weno_epsilon = transport.get<Real>("weno_epsilon", opt.weno_epsilon);
    const auto sw = opt.reconstruction == declib::Reconstruction::Centered ? std::string("sign")
                                                                          : transport.get<std::string>("upwind_switch", "sign");
    if (sw == "sign") opt.upwind_switch = declib::UpwindSwitch::Sign;
    else if (sw == "tanh") opt.upwind_switch = declib::UpwindSwitch::Tanh;
    else if (sw == "algebraic") opt.upwind_switch = declib::UpwindSwitch::Algebraic;
    else
        throw ConfigError(transport.child("upwind_switch").path(),
                          "unknown switch '" + sw + "' (known: sign, tanh, algebraic)");
    if (opt.upwind_switch != declib::UpwindSwitch::Sign) opt.switch_width = transport.get<Real>("switch_width", 0.0);
    if (opt.upwind_switch != declib::UpwindSwitch::Sign && !(opt.switch_width > 0))
        throw ConfigError(transport.path(), "a smooth upwind_switch needs a positive switch_width");
    // Bound-preserving limiters of the upwind-biased reconstructions (DecLib++'s FaceBound, RatioBounds).
    const auto bound = transport.get<std::string>("bound", "none");
    if (bound == "positive") opt.bound = declib::FaceBound::Positive;
    else if (bound != "none")
        throw ConfigError(transport.child("bound").path(), "unknown bound '" + bound + "' (known: none, positive)");
    opt.bound_kappa = transport.get<Real>("bound_kappa", opt.bound_kappa);
    const auto rb = transport.get<std::string>("ratio_bounds", "local");
    if (rb == "local") opt.ratio_bounds = declib::RatioBounds::Local;
    else if (rb == "global") opt.ratio_bounds = declib::RatioBounds::Global;
    else if (rb == "relaxed") opt.ratio_bounds = declib::RatioBounds::Relaxed;
    else
        throw ConfigError(transport.child("ratio_bounds").path(),
                          "unknown ratio_bounds '" + rb + "' (known: local, global, relaxed)");
    opt.ratio_band = transport.get<Real>("ratio_band", opt.ratio_band);
    opt.ratio_relaxation = transport.get<Real>("ratio_relaxation", opt.ratio_relaxation);
    try {
        return declib::ExtrusionScheme::create(opt);
    } catch (const declib::Error& e) {
        throw ConfigError(transport.path(), e.what());
    }
}

namespace {

declib::Bundle parse_bundle(const Config& t, int n)
{
    const auto kind = t.get<std::string>("bundle", "scalar");
    if (kind != "trivial" && t.has("rank")) throw ConfigError(t.child("rank").path(), "only for bundle: trivial");
    if (kind != "cotangent" && t.has("fiber_orientation"))
        throw ConfigError(t.child("fiber_orientation").path(), "only for bundle: cotangent");
    if (kind == "scalar") return declib::Bundle::scalar();
    if (kind == "trivial") {
        const int r = t.get<int>("rank", 1);
        if (r < 1) throw ConfigError(t.child("rank").path(), "must be at least 1");
        return r == 1 ? declib::Bundle::scalar() : declib::Bundle::trivial(r);
    }
    if (kind == "tangent") return declib::Bundle::tangent(n);
    if (kind == "cotangent")
        return declib::Bundle::cotangent(n, t.has("fiber_orientation") ? parse_orientation(t.child("fiber_orientation"))
                                                                         : declib::Orientation::Straight);
    throw ConfigError(t.child("bundle").path(),
                      "unknown bundle '" + kind + "' (known: scalar, trivial, tangent, cotangent)");
}

bool all_periodic(const DecContext& ctx)
{
    const auto& per = ctx.periodic();
    return std::all_of(per.begin(), per.end(), [](bool p) { return p; });
}

} // namespace

PrescribedAdvection::PrescribedAdvection(std::shared_ptr<const DecContext> ctx, const Config& model)
    : ctx_(std::move(ctx)), vars_(ctx_)
{
    model.expect_keys({"type", "velocity", "transport", "variables"});
    const int n = ctx_->dim();

    // Velocity.
    const Config vel = model.child("velocity");
    velocity_ = make_velocity(vel, *ctx_, {"representation"});
    const auto rep = vel.get<std::string>("representation", "flux");
    declib::SpacePtr velocity_space;
    if (rep == "flux") {
        velocity_space = ctx_->space({n - 1, declib::Orientation::Twisted, declib::Bundle::scalar()});
        // In 1D the flux is a twisted 0-form: the velocity at each point.
        velocity_kind_ = n == 1 ? declib::FieldKind::Components : declib::FieldKind::NMinusOneForm;
    } else if (rep == "vector") {
        velocity_space = ctx_->space({0, declib::Orientation::Straight, declib::Bundle::tangent(n)});
        velocity_kind_ = declib::FieldKind::Components;
    } else {
        throw ConfigError(vel.child("representation").path(),
                          "unknown representation '" + rep + "' (known: flux, vector)");
    }
    X_ = std::make_unique<declib::Form>(velocity_space->zeros());
    {
        const VelocityField* u = velocity_.get();
        declib::Form X0 = velocity_space->from_function(
            [u, n](std::span<const Real> x, std::span<Scalar> v) {
                std::array<Real, 3> w{};
                u->velocity(x, 0.0, std::span<Real>(w.data(), n));
                for (int a = 0; a < n; ++a) v[a] = w[a];
            },
            velocity_kind_);
        X_->fill(0).axpy(1, X0);
    }

    // Variables.
    const Config vars = model.child("variables");
    vars.expect_keys({"tracers"});
    const Config tracers = vars.child("tracers");
    if (!tracers.is_sequence() || tracers.size() == 0) throw ConfigError(tracers.path(), "expected a non-empty list");
    for (std::size_t i = 0; i < tracers.size(); ++i) {
        const Config t = tracers.at(i);
        t.expect_keys({"name", "degree", "orientation", "bundle", "rank", "fiber_orientation"});
        StateVariable v;
        v.name = t.get<std::string>("name");
        v.type.degree = t.get<int>("degree", n);
        if (v.type.degree < 0 || v.type.degree > n)
            throw ConfigError(t.child("degree").path(), "must be between 0 and " + std::to_string(n));
        v.type.orientation = t.has("orientation") ? parse_orientation(t.child("orientation"))
                                                  : (v.type.degree == n ? declib::Orientation::Twisted
                                                                        : declib::Orientation::Straight);
        v.type.bundle = parse_bundle(t, n);
        v.role = Role::Inactive;
        vars_.add(v, t.path());
        field_paths_.push_back(t.path());
    }

    // The tendency -L_X alpha of every variable, as one expression graph.
    auto scheme = make_transport_scheme(model.child_or_empty("transport"));
    std::vector<declib::Expr> args, outputs;
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        const auto& v = vars_[i];
        try {
            lie_.push_back(declib::LieDerivative::create(*X_, ctx_->space(v.type), scheme));
        } catch (const declib::Error& e) {
            throw ConfigError(field_paths_[i], declib::to_string(v.type) + ": " + e.what());
        }
        args.push_back(declib::Expr::argument(ctx_->space(v.type), v.name));
        outputs.push_back(-(*lie_.back())(args.back()));
    }
    tendency_ = declib::ComposedOperator::create(outputs, args, "prescribed-advection");
    (void)vars_.state_space();

    // Statistics.
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        const auto& t = vars_[i].type;
        const auto kind = t.bundle.kind();
        measures_.push_back(FormMeasures::available(*ctx_) ? std::make_unique<FormMeasures>(ctx_->space(t)) : nullptr);
        // Each component of a trivial bundle is a transported scalar or density; tangent and cotangent fibers mix.
        const bool scalar_fiber = kind == declib::BundleKind::Scalar || kind == declib::BundleKind::Trivial;
        bounded_.push_back(measures_.back() && scalar_fiber &&
                           (t.degree == 0 || (t.degree == n && velocity_->divergence_free())));
    }
    min0_.resize(vars_.size());
    max0_.resize(vars_.size());
}

PrescribedAdvection::~PrescribedAdvection() = default;

void PrescribedAdvection::set_time(Real t) const
{
    if (velocity_->steady() || t == t_X_) return;
    const VelocityField* u = velocity_.get();
    const int n = ctx_->dim();
    declib::Form Xt = X_->space().from_function(
        [u, n, t](std::span<const Real> x, std::span<Scalar> v) {
            std::array<Real, 3> w{};
            u->velocity(x, t, std::span<Real>(w.data(), n));
            for (int a = 0; a < n; ++a) v[a] = w[a];
        },
        velocity_kind_);
    PetscCallAbort(PETSC_COMM_WORLD, VecCopy(Xt.global_vec(), X_->global_vec()));
    t_X_ = t;
}

std::optional<FormProfile> PrescribedAdvection::profile(const InitialCondition& ic, std::size_t i, int& quad_order) const
{
    const auto& name = vars_[i].name;
    if (const FormProfile* p = ic.form(name)) {
        quad_order = 6;
        return *p;
    }
    if (const ScalarField* f = ic.scalar(name)) {
        // A scalar profile: f times every basis form. Not owned: the initial condition outlives the use.
        quad_order = declib::Quadrature{}.order;
        FormProfile p;
        p.parts.push_back({std::shared_ptr<const ScalarField>(f, [](const ScalarField*) {}), {}});
        return p;
    }
    return std::nullopt;
}

void PrescribedAdvection::initialize(const InitialCondition& ic, State& x) const
{
    const int n = ctx_->dim();
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        const auto& v = vars_[i];
        const ScalarField* f = ic.form(v.name) ? nullptr : ic.scalar(v.name);
        if (f && v.type.bundle.rank() == 1 && (v.type.degree == 0 || v.type.degree == n)) {
            discretize_scalar(*f, x[i], field_paths_[i]);
        } else {
            int quad = 0;
            const auto p = profile(ic, i, quad);
            if (!p) throw ConfigError("initial-conditions", "no profile for tracer '" + v.name + "'");
            declib::Form g = x[i].space().from_function(p->function(v.type, n, "initial-conditions.params." + v.name),
                                                       components_kind(v.type, n), declib::Quadrature{quad});
            x[i].fill(0).axpy(1, g);
        }
        if (bounded_[i]) {
            const declib::Form d = measures_[i]->density(x[i]);
            min0_[i] = measures_[i]->component_min(d);
            max0_[i] = measures_[i]->component_max(d);
        }
    }
}

bool PrescribedAdvection::exact_state(const InitialCondition& ic, Real t, State& x) const
{
    // Inflow data on open grids is not set yet, so the exact solution is the numerical one's only when periodic.
    if (!all_periodic(*ctx_)) return false;
    const int n = ctx_->dim();
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        int quad = 0;
        const auto p = profile(ic, i, quad);
        if (!p) return false;
        const auto f = pullback(*p, vars_[i].type, n, *velocity_, t);
        if (!f) return false;
        declib::Form g = x[i].space().from_function(*f, components_kind(vars_[i].type, n), declib::Quadrature{quad});
        x[i].fill(0).axpy(1, g);
    }
    return true;
}

bool PrescribedAdvection::exact_at_some_times_only() const { return !velocity_->flow_known_at_all_times(); }

void PrescribedAdvection::rhs(Real t, const State& x, State& xdot) const
{
    set_time(t);
    tendency_->apply(x, xdot);
}

declib::MultiOpPtr PrescribedAdvection::linearization(Real t, const State& x) const
{
    set_time(t);
    return tendency_->jacobian(x, linearization_quality() == LinearizationQuality::Exact
                                      ? declib::Linearization::Exact
                                      : declib::Linearization::Approximate);
}

LinearizationQuality PrescribedAdvection::linearization_quality() const
{
    const bool exact = std::all_of(lie_.begin(), lie_.end(), [](const auto& l) { return l->has_exact_jacobian(); });
    return exact ? LinearizationQuality::Exact : LinearizationQuality::Approximate;
}

bool PrescribedAdvection::linear() const
{
    // A face bound makes even the upwind reconstruction nonlinear; it also makes the Jacobian inexact.
    return std::all_of(lie_.begin(), lie_.end(),
                       [](const auto& l) { return l->scheme().is_linear_in_form() && l->has_exact_jacobian(); });
}

bool PrescribedAdvection::autonomous() const { return velocity_->steady(); }

Real PrescribedAdvection::max_wavespeed(Real t, const State&) const { return velocity_->max_speed(t); }

void PrescribedAdvection::statistics(Real, const State& x, StatsRow& row) const
{
    const int n = ctx_->dim();
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        const auto& v = vars_[i];
        const declib::Form& q = x[i];
        PetscReal mn = 0, mx = 0;
        VecMin(q.global_vec(), nullptr, &mn);
        VecMax(q.global_vec(), nullptr, &mx);
        if (v.type.degree == n) {
            PetscScalar total = 0;
            VecSum(q.global_vec(), &total);
            row.add("mass_" + v.name, PetscRealPart(total));
        }
        row.add("min_" + v.name, mn);
        row.add("max_" + v.name, mx);
        row.add("norm2_" + v.name, q.norm2());
        if (!measures_[i]) continue;
        row.add("energy_" + v.name, measures_[i]->energy(q));
        if (bounded_[i]) {
            const declib::Form d = measures_[i]->density(q);
            const auto lo = measures_[i]->component_min(d), hi = measures_[i]->component_max(d);
            Real under = 0, over = 0;
            for (std::size_t c = 0; c < lo.size(); ++c) {
                under = std::max(under, min0_[i][c] - lo[c]);
                over = std::max(over, hi[c] - max0_[i][c]);
            }
            row.add("undershoot_" + v.name, under);
            row.add("overshoot_" + v.name, over);
        }
    }
}

} // namespace gemina
