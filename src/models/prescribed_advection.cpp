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

PrescribedAdvection::PrescribedAdvection(std::shared_ptr<const DecContext> ctx, const Config& model)
    : ctx_(std::move(ctx)), vars_(ctx_)
{
    model.expect_keys({"type", "velocity", "transport", "variables"});
    const int n = ctx_->dim();

    // Velocity.
    const Config vel = model.child("velocity");
    velocity_type_ = vel.get<std::string>("type");
    VectorField u;
    if (velocity_type_ == "uniform") {
        vel.expect_keys({"type", "value"});
        const Config v = vel.child("value");
        if (!v.is_sequence() || static_cast<int>(v.size()) != n)
            throw ConfigError(v.path(), "expected " + std::to_string(n) + " components");
        for (int a = 0; a < n; ++a) uniform_.push_back(v.at(a).as<Real>());
        u = [this, n](std::span<const Real>, std::span<Scalar> out) {
            for (int a = 0; a < n; ++a) out[a] = uniform_[a];
        };
    } else if (velocity_type_ == "solid-body") {
        if (n != 2) throw ConfigError(vel.child("type").path(), "solid-body rotation needs dim: 2");
        vel.expect_keys({"type", "angular_velocity", "center"});
        omega_ = vel.get<Real>("angular_velocity");
        center_ = {ctx_->origin()[0] + 0.5 * ctx_->lengths()[0], ctx_->origin()[1] + 0.5 * ctx_->lengths()[1]};
        if (vel.has("center")) {
            const Config c = vel.child("center");
            if (!c.is_sequence() || c.size() != 2) throw ConfigError(c.path(), "expected 2 numbers");
            center_ = {c.at(0).as<Real>(), c.at(1).as<Real>()};
        }
        u = [this](std::span<const Real> x, std::span<Scalar> out) {
            out[0] = -omega_ * (x[1] - center_[1]);
            out[1] = omega_ * (x[0] - center_[0]);
        };
    } else {
        throw ConfigError(vel.child("type").path(),
                          "unknown velocity '" + velocity_type_ + "' (known: uniform, solid-body)");
    }
    auto flux_space = ctx_->space({n - 1, declib::Orientation::Twisted, declib::Bundle::scalar()});
    if (n == 1) {
        // In 1D the flux is a twisted 0-form: the velocity at each point.
        X_ = std::make_unique<declib::Form>(flux_space->from_function(u));
    } else {
        X_ = std::make_unique<declib::Form>(flux_space->from_function(u, declib::FieldKind::NMinusOneForm));
    }

    // Tracers.
    const Config vars = model.child("variables");
    vars.expect_keys({"tracers"});
    const Config tracers = vars.child("tracers");
    if (!tracers.is_sequence() || tracers.size() == 0) throw ConfigError(tracers.path(), "expected a non-empty list");
    for (std::size_t i = 0; i < tracers.size(); ++i) {
        const Config t = tracers.at(i);
        t.expect_keys({"name", "degree", "orientation"});
        StateVariable v;
        v.name = t.get<std::string>("name");
        v.type.degree = t.get<int>("degree", n);
        v.type.orientation = t.has("orientation") ? parse_orientation(t.child("orientation"))
                                                  : (v.type.degree == n ? declib::Orientation::Twisted
                                                                        : declib::Orientation::Straight);
        v.role = Role::Inactive;
        if (v.type.degree != 0 && v.type.degree != n)
            throw ConfigError(t.path(), "prescribed-advection tracers are 0-forms or " + std::to_string(n) +
                                            "-forms; other degrees are not implemented yet");
        vars_.add(v, t.path());
        field_paths_.push_back(t.path());
    }

    auto scheme = make_transport_scheme(model.child_or_empty("transport"));
    for (const auto& v : vars_.all()) {
        try {
            lie_.push_back(declib::LieDerivative::create(*X_, ctx_->space(v.type), scheme));
        } catch (const declib::Error& e) {
            throw ConfigError(model.child_or_empty("transport").path(), std::string(e.what()));
        }
    }
    (void)vars_.state_space();
}

void PrescribedAdvection::initialize(const InitialCondition& ic, State& x) const
{
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        const ScalarField* f = ic.scalar(vars_[i].name);
        if (!f) throw ConfigError("initial-conditions", "no profile for tracer '" + vars_[i].name + "'");
        discretize_scalar(*f, x[i], field_paths_[i]);
    }
}

bool PrescribedAdvection::exact_state(const InitialCondition& ic, Real t, State& x) const
{
    if (velocity_type_ != "uniform") return false;
    const auto& per = ctx_->periodic();
    if (!std::all_of(per.begin(), per.end(), [](bool p) { return p; })) return false;
    const int n = ctx_->dim();
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        const ScalarField* f = ic.scalar(vars_[i].name);
        if (!f) return false;
        // The profiles are periodic, so the translated profile is exact.
        struct Shifted final : ScalarField {
            const ScalarField* f;
            std::vector<Real> shift;
            Real operator()(std::span<const Real> x) const override
            {
                std::array<Real, 3> y{};
                for (std::size_t a = 0; a < shift.size(); ++a) y[a] = x[a] - shift[a];
                return (*f)(std::span<const Real>(y.data(), shift.size()));
            }
        } g;
        g.f = f;
        for (int a = 0; a < n; ++a) g.shift.push_back(uniform_[a] * t);
        discretize_scalar(g, x[i]);
    }
    return true;
}

void PrescribedAdvection::rhs(Real, const State& x, State& xdot) const
{
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        lie_[i]->apply(x[i], xdot[i]);
        xdot[i].scale(-1);
    }
}

declib::MultiOpPtr PrescribedAdvection::linearization(Real, const State& x) const
{
    std::vector<declib::OpPtr> blocks;
    for (std::size_t i = 0; i < vars_.size(); ++i) blocks.push_back(lie_[i]->jacobian(x[i]));
    return -1.0 * declib::block_diag(std::move(blocks));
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

Real PrescribedAdvection::max_wavespeed(Real, const State&) const
{
    if (velocity_type_ == "uniform") {
        Real s = 0;
        for (Real u : uniform_) s += std::abs(u);
        return s;
    }
    // Solid body: |u_x| + |u_y| <= |omega| (max |y - cy| + max |x - cx|).
    Real s = 0;
    for (int a = 0; a < 2; ++a) {
        const Real lo = ctx_->origin()[a], hi = lo + ctx_->lengths()[a];
        s += std::max(std::abs(lo - center_[a]), std::abs(hi - center_[a]));
    }
    return std::abs(omega_) * s;
}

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
    }
}

} // namespace gemina
