#include "gemina/discrete/wall_velocity.hpp"
#include "gemina/models/prescribed_advection.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <tuple>
#include <utility>

#include <petscvec.h>

namespace gemina {

namespace {

/// Sets the reconstruction named @p rec; false for an unknown name.
bool set_reconstruction(const std::string& rec, declib::ExtrusionOptions& o)
{
    using declib::Reconstruction;
    const auto weno_z = [&o](int order) {
        o.reconstruction = Reconstruction::WENO;
        o.recon.order = order;
        o.recon.weights = declib::WenoWeights::Z;
    };
    const auto limited = [&o](declib::SlopeLimiter limiter) {
        o.reconstruction = Reconstruction::Limited;
        o.recon.limiter = limiter;
    };
    if (rec == "centered") o.reconstruction = Reconstruction::Centered;
    else if (rec == "centered4" || rec == "centered6") {
        o.reconstruction = Reconstruction::Centered;
        o.centered_order = rec == "centered4" ? 4 : 6;
    } else if (rec == "upwind") o.reconstruction = Reconstruction::Upwind;
    else if (rec == "weno3") o.reconstruction = Reconstruction::WENO3;
    else if (rec == "weno5") o.reconstruction = Reconstruction::WENO5;
    else if (rec == "weno5-z") weno_z(5);
    else if (rec == "weno7-z") weno_z(7);
    else if (rec == "weno5-z-bvd") {
        weno_z(5);
        o.recon.bvd = true;
    } else if (rec == "teno6") {
        o.reconstruction = Reconstruction::TENO;
        o.recon.order = 6;
    } else if (rec == "mc" || rec == "barth-jespersen") limited(declib::SlopeLimiter::MonotonizedCentral);
    else if (rec == "koren") limited(declib::SlopeLimiter::Koren);
    else if (rec == "superbee") limited(declib::SlopeLimiter::Superbee);
    else if (rec == "mp5") o.reconstruction = Reconstruction::MP5;
    else if (rec == "ppm") o.reconstruction = Reconstruction::PPM;
    else return false;
    return true;
}

declib::RatioBounds parse_ratio_bounds(const Config& c, const std::string& key)
{
    const auto rb = c.get<std::string>(key, "local");
    if (rb == "local") return declib::RatioBounds::Local;
    if (rb == "global") return declib::RatioBounds::Global;
    if (rb == "relaxed") return declib::RatioBounds::Relaxed;
    if (rb == "smooth-extrema") return declib::RatioBounds::SmoothExtrema;
    throw ConfigError(c.child(key).path(), "unknown " + key + " '" + rb + "' (known: local, global, relaxed, smooth-extrema)");
}

declib::RatioNeighbourhood parse_neighbourhood(const Config& c, const std::string& key, const std::string& fallback)
{
    const auto nb = c.get<std::string>(key, fallback);
    if (nb == "axis") return declib::RatioNeighbourhood::Axis;
    if (nb == "star") return declib::RatioNeighbourhood::Star;
    if (nb == "block") return declib::RatioNeighbourhood::Block;
    throw ConfigError(c.child(key).path(), "unknown " + key + " '" + nb + "' (known: axis, star, block)");
}

} // namespace

declib::ExtrusionOptions transport_scheme_options(const Config& transport, const std::vector<std::string>& extra_keys,
                                                  Real velocity_size, int velocity_order,
                                                  const std::string& reconstruction)
{
    std::vector<std::string> keys{"reconstruction", "stencil", "geometric_carrier", "velocity_order", "weno_epsilon",
                                  "upwind_switch", "switch_width", "bound", "bound_kappa", "ratio_bounds",
                                  "ratio_neighbourhood", "ratio_band", "ratio_relaxation"};
    keys.insert(keys.end(), extra_keys.begin(), extra_keys.end());
    transport.expect_keys(keys);
    declib::ExtrusionOptions opt;
    const auto rec = transport.get<std::string>("reconstruction", reconstruction);
    if (!set_reconstruction(rec, opt))
        throw ConfigError(transport.child("reconstruction").path(),
                          "unknown reconstruction '" + rec + "' (known: centered, centered4, centered6, upwind, weno3, "
                          "weno5, weno5-z, weno7-z, weno5-z-bvd, teno6, mc, koren, superbee, mp5, ppm, barth-jespersen)");
    const auto stencil = transport.get<std::string>("stencil", "pencil");
    if (stencil == "block") opt.stencil = declib::ExtrusionStencil::Block;
    else if (stencil != "pencil")
        throw ConfigError(transport.child("stencil").path(), "unknown stencil '" + stencil + "' (known: pencil, block)");
    const bool block = opt.stencil == declib::ExtrusionStencil::Block;
    // DecLib++ limits the gradient of a block with Barth and Jespersen's limiter, whatever slope limiter is named.
    if (block && rec == "mc")
        throw ConfigError(transport.child("reconstruction").path(), "with stencil: block the limited reconstruction is barth-jespersen");
    if (!block && rec == "barth-jespersen")
        throw ConfigError(transport.child("reconstruction").path(), "barth-jespersen needs stencil: block");
    opt.geometric_carrier = transport.get<bool>("geometric_carrier", false);
    opt.velocity_order = transport.get<int>("velocity_order", velocity_order);
    if (opt.velocity_order != 2 && opt.velocity_order != 4 && opt.velocity_order != 6)
        throw ConfigError(transport.child("velocity_order").path(), "must be 2, 4 or 6");
    if (opt.reconstruction == declib::Reconstruction::WENO3 || opt.reconstruction == declib::Reconstruction::WENO5 ||
        ((opt.reconstruction == declib::Reconstruction::WENO || opt.reconstruction == declib::Reconstruction::TENO) &&
         declib::resolved_epsilon_scale(opt.reconstruction, opt.recon, opt.stencil) == declib::EpsilonScale::DomainMean))
        opt.weno_epsilon = transport.get<Real>("weno_epsilon", opt.weno_epsilon);
    else if (transport.has("weno_epsilon") && opt.reconstruction != declib::Reconstruction::Centered &&
             opt.reconstruction != declib::Reconstruction::Upwind)
        throw ConfigError(transport.child("weno_epsilon").path(), "not used by " + rec);
    const auto sw = opt.reconstruction == declib::Reconstruction::Centered ? std::string("sign")
                                                                          : transport.get<std::string>("upwind_switch", "sign");
    if (sw == "sign") opt.upwind_switch = declib::UpwindSwitch::Sign;
    else if (sw == "tanh") opt.upwind_switch = declib::UpwindSwitch::Tanh;
    else if (sw == "algebraic") opt.upwind_switch = declib::UpwindSwitch::Algebraic;
    else
        throw ConfigError(transport.child("upwind_switch").path(),
                          "unknown switch '" + sw + "' (known: sign, tanh, algebraic)");
    if (opt.upwind_switch != declib::UpwindSwitch::Sign)
        opt.switch_width = transport.get<Real>("switch_width", 0.0) / velocity_size;
    if (opt.upwind_switch != declib::UpwindSwitch::Sign && !(opt.switch_width > 0))
        throw ConfigError(transport.path(), "a smooth upwind_switch needs a positive switch_width");
    // Bound-preserving limiters of the upwind-biased reconstructions (DecLib++'s FaceBound, RatioBounds).
    const auto bound = transport.get<std::string>("bound", "none");
    if (bound == "positive") opt.bound = declib::FaceBound::Positive;
    else if (bound == "monotone") opt.bound = declib::FaceBound::Monotone;
    else if (bound == "smooth-extrema") opt.bound = declib::FaceBound::SmoothExtrema;
    else if (bound != "none")
        throw ConfigError(transport.child("bound").path(),
                          "unknown bound '" + bound + "' (known: none, positive, monotone, smooth-extrema)");
    opt.bound_kappa = transport.get<Real>("bound_kappa", opt.bound_kappa);
    opt.ratio_bounds = parse_ratio_bounds(transport, "ratio_bounds");
    opt.ratio_neighbourhood = parse_neighbourhood(transport, "ratio_neighbourhood", "axis");
    opt.ratio_band = transport.get<Real>("ratio_band", opt.ratio_band);
    opt.ratio_relaxation = transport.get<Real>("ratio_relaxation", opt.ratio_relaxation);
    return opt;
}

std::shared_ptr<const declib::ExtrusionScheme> make_transport_scheme(const Config& transport,
                                                                   const std::vector<std::string>& extra_keys,
                                                                   Real velocity_size)
{
    const auto opt = transport_scheme_options(transport, extra_keys, velocity_size);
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

constexpr Real infinity = std::numeric_limits<Real>::infinity();

/// `lower` and `upper` of @p block, both optional.
std::pair<Real, Real> parse_range(const Config& block)
{
    const Real lower = block.get<Real>("lower", -infinity), upper = block.get<Real>("upper", infinity);
    if (!(lower < upper)) throw ConfigError(block.path(), "needs lower < upper");
    return {lower, upper};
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
    ctx_->check_boundary_types({BoundaryType::SlipWall, BoundaryType::Transmissive, BoundaryType::Inflow}, "prescribed-advection");
    const int n = ctx_->dim();
    open_ = !all_periodic(*ctx_);

    // Velocity.
    const Config vel = model.child("velocity");
    velocity_ = make_velocity(vel, *ctx_, {"representation", "density"});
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

    // Density-weighted velocity: X is the mass flux of rho u.
    if (vel.has("density")) {
        const Config d = vel.child("density");
        if (!d.is_map() && d.as<std::string>() == "advected") {
            density_ = DensityKind::Advected;
        } else if (d.is_map()) {
            density_ = DensityKind::Prescribed;
            density_profile_ = make_scalar_field(d, *ctx_);
        } else {
            throw ConfigError(d.path(), "expected a profile block or 'advected'");
        }
    }
    velocity_steady_ = velocity_->steady() && density_ != DensityKind::Advected;
    X_ = std::make_unique<declib::Form>(velocity_space->zeros());
    // An advected density's mass flux needs the initial density: it is set in initialize().
    if (density_ != DensityKind::Advected) discretize_velocity(0.0, *X_);
    if (density_ == DensityKind::Prescribed) {
        const ScalarField* r = density_profile_.get();
        const auto f = [r](std::span<const Real> x, std::span<Scalar> v) { v[0] = (*r)(x); };
        const auto space = ctx_->space({n, declib::Orientation::Twisted, declib::Bundle::scalar()});
        rho_ = std::make_unique<declib::Form>(space->from_function(f, declib::Quadrature{6}));
        if (open_) rho_->set_exterior_values(f, declib::Quadrature{6});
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
    const auto twisted_scalar_density = [n](const declib::FormType& t) {
        return t.degree == n && t.orientation == declib::Orientation::Twisted &&
               t.bundle.kind() == declib::BundleKind::Scalar;
    };
    if (density_ == DensityKind::Advected) {
        if (vars_.size() != 1 || !twisted_scalar_density(vars_[0].type))
            throw ConfigError(vel.child("density").path(),
                              "an advected density needs exactly one tracer, a twisted scalar " + std::to_string(n) +
                                  "-form");
        if (!velocity_->flow_known_at_all_times())
            throw ConfigError(vel.child("density").path(),
                              "an advected density takes its mass flux from the exact density, which the '" +
                                  velocity_->name() + "' field knows only at some times");
    }

    // Transport: the scheme and the model's own keys.
    const Config transport = model.child_or_empty("transport");
    const auto lie_form = transport.get<std::string>("lie_form", "cartan");
    if (lie_form != "cartan" && lie_form != "skew")
        throw ConfigError(transport.child("lie_form").path(), "unknown lie_form '" + lie_form + "' (known: cartan, skew)");
    const bool use_skew = lie_form == "skew";
    const int density_order = transport.get<int>("density_order", 2);
    if (density_order != 2 && density_order != 4)
        throw ConfigError(transport.child("density_order").path(), "must be 2 or 4");
    if (transport.has("density_order") && density_ == DensityKind::None)
        throw ConfigError(transport.child("density_order").path(), "only with velocity.density");
    // Order 4, except where it cannot gain or is not available: F / rho_bar is as accurate as rho_bar, the skew
    // form is centered of second order, and with exterior values order 4 needs a halo of four cells and has no
    // adjoint fiber term.
    int velocity_order = 4;
    if (use_skew) velocity_order = 2;
    else if (density_ != DensityKind::None) velocity_order = density_order;
    else if (open_ && (ctx_->stencil_width() < 4 || transport.get<std::string>("fiber_term", "gradient") == "adjoint")) velocity_order = 2;
    // The brackets keep `upwind`: the study behind this choice (reports/advection/) is of this model.
    const std::string default_reconstruction = "weno5-z";
    auto options = transport_scheme_options(
        transport, {"lie_form", "fiber_term", "density_order", "inflow", "density_bounds", "flux_limiter", "stage_data"}, 1,
        velocity_order, default_reconstruction);
    const declib::MixingRatio density_bounds = read_bounds(transport, options);
    std::shared_ptr<const declib::ExtrusionScheme> scheme;
    try {
        scheme = declib::ExtrusionScheme::create(options);
    } catch (const declib::Error& e) {
        throw ConfigError(transport.path(), e.what());
    }
    // The data of a stage may leave the range of g(t), which would break a bound, and the skew form balances its
    // energy with the data at the midpoint.
    const bool exact_data = options.bound != declib::FaceBound::None || density_bounds.active() || euler_step_ || use_skew;
    const auto stage_data = transport.get<std::string>("stage_data", exact_data ? "exact" : "consistent");
    if (stage_data != "consistent" && stage_data != "exact")
        throw ConfigError(transport.child("stage_data").path(), "unknown stage_data '" + stage_data + "' (known: consistent, exact)");
    stage_data_ = stage_data == "consistent";
    const auto fiber = transport.get<std::string>("fiber_term", "gradient");
    if (fiber != "gradient" && fiber != "adjoint")
        throw ConfigError(transport.child("fiber_term").path(),
                          "unknown fiber_term '" + fiber + "' (known: gradient, adjoint)");
    if (transport.has("inflow")) {
        if (!use_skew) throw ConfigError(transport.child("inflow").path(), "only with lie_form: skew");
        const auto in = transport.get<std::string>("inflow");
        if (in == "strong") skew_inflow_ = declib::SkewInflow::Strong;
        else if (in != "sat")
            throw ConfigError(transport.child("inflow").path(), "unknown inflow '" + in + "' (known: sat, strong)");
    }
    if (use_skew) {
        const auto path = transport.child("lie_form").path();
        if (transport.get<std::string>("reconstruction", default_reconstruction) != "centered")
            throw ConfigError(path, "the skew form needs reconstruction: centered");
        for (const char* key : {"bound", "density_bounds", "flux_limiter"})
            if (transport.has(key)) throw ConfigError(path, std::string("the skew form takes no ") + key);
        if (!velocity_->steady() || !velocity_->divergence_free())
            throw ConfigError(path, "the skew form needs a steady, divergence-free velocity ('" + velocity_->name() +
                                        "' is not)");
        if (density_ != DensityKind::None) throw ConfigError(path, "the skew form takes no velocity.density");
        if (transport.has("fiber_term")) throw ConfigError(path, "the skew form has no fiber_term");
    }
    if (fiber == "adjoint")
        for (std::size_t i = 0; i < vars_.size(); ++i) {
            const auto& t = vars_[i].type;
            if (!(t.degree == n && t.orientation == declib::Orientation::Twisted &&
                  t.bundle.kind() == declib::BundleKind::Cotangent))
                throw ConfigError(transport.child("fiber_term").path(),
                                  "the adjoint fiber term needs covector-valued twisted " + std::to_string(n) +
                                      "-forms; '" + vars_[i].name + "' is " + declib::to_string(t));
        }

    // Open boundaries: which segments take data, and the velocity on the slip walls.
    segment_inflow_.assign(ctx_->boundary_segments().size(), -1);
    for (const auto& seg : ctx_->boundary_segments()) {
        if (seg.type != BoundaryType::Inflow) {
            if (seg.type == BoundaryType::Transmissive) exact_open_ = false;
            continue;
        }
        if (seg.moving && !velocity_->flow_known_at_all_times())
            throw ConfigError(seg.path, "a moving inflow takes the exact solution, which the '" + velocity_->name() +
                                            "' field knows only at some times");
        moving_ = moving_ || seg.moving;
        if (!seg.state.is_null() || !seg.moving) exact_open_ = false;
    }
    if (open_) check_slip_walls(model);

    // From here on the velocity is what the scheme interpolates: closed on the slip walls.
    velocity_order_ = scheme->options().velocity_order;
    carrier_velocity_ = scheme->options().geometric_carrier && std::all_of(vars_.all().begin(), vars_.all().end(), [n](const auto& v) {
        return v.type.degree == n && v.type.bundle.rank() == 1;
    });
    if (open_) close_slip_walls(*X_, *ctx_, velocity_order_, carrier_velocity_);
    if (open_ && !use_skew) closed_walls_ = closed_walls();

    // The tendency -L_X alpha of every variable, as one expression graph.
    std::vector<declib::Expr> args, outputs;
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        const auto& v = vars_[i];
        std::shared_ptr<const declib::NonlinearOperator> L;
        try {
            if (use_skew) {
                skew_.push_back(declib::SkewLieDerivative::create(*X_, ctx_->space(v.type), scheme, skew_inflow_));
                L = skew_.back();
            } else {
                declib::LieOptions o;
                if (fiber == "adjoint") o.fiber = declib::LieFiber::Adjoint;
                if (rho_) o.density = rho_.get();
                o.advected_density = density_ == DensityKind::Advected;
                o.density_order = density_order;
                // The fiber term of tangent and cotangent bundles as accurate as the interpolation of the velocity, where
                // DecLib++ can: not from a flux on a mapped mesh, nor along fewer than five cells.
                const bool wide = std::all_of(ctx_->cells().begin(), ctx_->cells().end(), [](PetscInt c) { return c >= 5; });
                if (velocity_order_ >= 4 && wide && !(ctx_->mapped() && rep == "flux")) o.gradient_order = 4;
                o.mixing_ratio = density_bounds;
                o.closed_walls = closed_walls_;
                if (euler_step_) {
                    o.flux_limiter = declib::LimitedFlux::create(ctx_->space(v.type), limiter_options_);
                    o.time_step = euler_step_.get();
                }
                lie_.push_back(declib::LieDerivative::create(*X_, ctx_->space(v.type), scheme, o));
                L = lie_.back();
            }
        } catch (const declib::Error& e) {
            std::string hint;
            if (use_skew && open_) hint = " (on grids with a boundary the skew form takes primal-hosted 0-forms only)";
            if (std::string(e.what()).find("stencil width") != std::string::npos) hint = " (set mesh.stencil_width)";
            throw ConfigError(field_paths_[i], declib::to_string(v.type) + ": " + e.what() + hint);
        }
        if (open_) {
            // Exterior values need a wider halo than the scheme alone: find out now, not mid-run.
            declib::Form probe = ctx_->space(v.type)->zeros(), out = ctx_->space(v.type)->zeros();
            probe.set_exterior_values(
                [](std::span<const Real>, std::span<Scalar> o) { std::fill(o.begin(), o.end(), Scalar(0)); },
                components_kind(v.type, n));
            try {
                L->apply(probe, out);
            } catch (const std::exception& e) {
                throw ConfigError(field_paths_[i], declib::to_string(v.type) + " with inflow data: " + e.what() +
                                                       " (set mesh.stencil_width)");
            }
        }
        args.push_back(declib::Expr::argument(ctx_->space(v.type), v.name));
        outputs.push_back(-(*L)(args.back()));
    }
    tendency_ = declib::ComposedOperator::create(outputs, args, "prescribed-advection");
    (void)vars_.state_space();

    // Statistics.
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        const auto& t = vars_[i].type;
        const auto kind = t.bundle.kind();
        measures_.push_back(std::make_unique<FormMeasures>(ctx_->space(t)));
        // d of forms on cut dual cells needs their boundary data.
        const auto space = ctx_->space(t);
        const bool cut = open_ && space->cells().complex == declib::Complex::Dual;
        if (t.degree < n && t.bundle.is_trivial() && !cut) {
            d_.push_back(declib::ExteriorDerivative::create(space));
            d_measures_.push_back(std::make_unique<FormMeasures>(d_.back()->range()));
        } else {
            d_.push_back(nullptr);
            d_measures_.push_back(nullptr);
        }
        // Each component of a trivial bundle is a transported scalar or density; tangent and cotangent fibers mix.
        const bool scalar_fiber = kind == declib::BundleKind::Scalar || kind == declib::BundleKind::Trivial;
        bounded_.push_back(scalar_fiber &&
                           (t.degree == 0 || (t.degree == n && velocity_->divergence_free())));
    }
    min0_.resize(vars_.size());
    max0_.resize(vars_.size());
}

declib::MixingRatio PrescribedAdvection::read_bounds(const Config& transport, declib::ExtrusionOptions& options)
{
    const int n = ctx_->dim();
    // Every tracer must be of the kind that a key bounds.
    const auto every = [&](const char* key, const std::string& what, const auto& fits) {
        for (const auto& v : vars_.all())
            if (!fits(v.type))
                throw ConfigError(transport.child(key).path(),
                                  what + "; '" + v.name + "' is " + declib::to_string(v.type));
    };
    const std::string top = std::to_string(n) + "-forms";
    const auto density = [n](const declib::FormType& t) {
        return t.degree == n && t.orientation == declib::Orientation::Twisted && t.bundle.kind() == declib::BundleKind::Scalar;
    };
    if (options.bound == declib::FaceBound::Positive)
        every("bound", "positive is a bound of densities (" + top + ")", [n](const auto& t) { return t.degree == n; });
    else if (options.bound != declib::FaceBound::None)
        every("bound", transport.get<std::string>("bound") + " is a bound of 0-forms", [](const auto& t) { return t.degree == 0; });
    if (options.geometric_carrier)
        every("geometric_carrier", "it is for scalar " + top,
              [n](const auto& t) { return t.degree == n && t.bundle.kind() == declib::BundleKind::Scalar; });

    declib::MixingRatio ratio;
    if (transport.has("density_bounds")) {
        const Config b = transport.child("density_bounds");
        b.expect_keys({"lower", "upper", "rule", "neighbourhood"});
        every("density_bounds", "they are for densities (twisted scalar " + top + ")", density);
        for (const char* key : {"ratio_bounds", "ratio_neighbourhood"})
            if (transport.has(key))
                throw ConfigError(transport.child(key).path(), "set density_bounds.rule and density_bounds.neighbourhood instead");
        if (options.bound != declib::FaceBound::None)
            throw ConfigError(transport.child("bound").path(), "not with density_bounds: lower: 0 keeps the density nonnegative");
        const auto [lower, upper] = parse_range(b);
        options.ratio_bounds = parse_ratio_bounds(b, "rule");
        options.ratio_neighbourhood = parse_neighbourhood(b, "neighbourhood", "axis");
        if (options.ratio_bounds == declib::RatioBounds::Global && lower == -infinity && upper == infinity)
            throw ConfigError(b.path(), "rule: global needs lower or upper");
        ratio = declib::MixingRatio::volume(lower, upper);
    }
    if (transport.has("flux_limiter")) {
        const Config b = transport.child("flux_limiter");
        b.expect_keys({"lower", "upper", "rule", "neighbourhood"});
        every("flux_limiter", "it is for densities (twisted scalar " + top + ")", density);
        for (const char* key : {"bound", "density_bounds"})
            if (transport.has(key)) throw ConfigError(b.path(), std::string("not with ") + key + ": both bound the density");
        std::tie(limiter_options_.lower, limiter_options_.upper) = parse_range(b);
        limiter_options_.bounds = parse_ratio_bounds(b, "rule");
        limiter_options_.neighbourhood = parse_neighbourhood(b, "neighbourhood", "star");
        limiter_options_.relaxation = options.ratio_relaxation;
        if (velocity_kind_ == declib::FieldKind::Components && n > 1)
            throw ConfigError(b.path(), "needs velocity.representation: flux");
        try {
            const auto steps = declib::LimitedFlux::create(ctx_->space(vars_[0].type), limiter_options_)->steps();
            euler_step_ = std::make_unique<declib::Form>(steps->zeros());
        } catch (const declib::Error& e) {
            throw ConfigError(b.path(), e.what());
        }
    }
    return ratio;
}

void PrescribedAdvection::set_euler_step(Real dt) const
{
    if (!euler_step_ || dt <= 0 || dt == dt_euler_) return;
    euler_step_->fill(dt);
    dt_euler_ = dt;
}

void PrescribedAdvection::check_run_kind(const std::string& kind, const Config& config) const
{
    if (euler_step_ && kind != "timestepping")
        throw ConfigError(config.child("model").child("transport").child("flux_limiter").path(),
                          "it bounds time steps: not in a " + kind + " run");
}

std::shared_ptr<const declib::ClosedWalls> PrescribedAdvection::closed_walls() const
{
    const auto open = [](const BoundarySegment& s) { return s.type != BoundaryType::SlipWall; };
    // DecLib++ continues the forms beyond a closed wall from cells inside, which a grid of fewer than four does not have.
    bool any = false;
    for (int a = 0; a < ctx_->dim(); ++a) {
        if (ctx_->periodic()[a]) continue;
        if (ctx_->cells()[a] < 4) return nullptr;
        for (int side = 0; side < 2; ++side) {
            const auto b = ctx_->boundary(a, side);
            any = any || b == BoundaryType::SlipWall || b == BoundaryType::Mixed;
        }
    }
    if (!any) return nullptr;
    return declib::ClosedWalls::create(ctx_->manifold_ptr(), [ctx = ctx_, open](int axis, int side, std::span<const Real> xi) {
        // The centre of a cell at the wall, as a point of the face (a cell cut by another wall is centred on that wall).
        std::array<Real, 3> s{}, x{}, normal{};
        for (std::size_t a = 0; a < xi.size(); ++a)
            s[a] = std::clamp((xi[a] - ctx->origin()[a]) / ctx->lengths()[a], Real(0), Real(1));
        ctx->face_point(axis, side, s, x, normal);
        for (const auto* seg : ctx->segments(axis, side))
            if (seg->contains(std::span<const Real>(x.data(), xi.size()))) return !open(*seg);
        return true;
    });
}

void PrescribedAdvection::check_slip_walls(const Config& model) const
{
    // Sample each face of a non-periodic axis on a grid of points; on the parts that are slip walls (no segment,
    // or a slip-wall segment) the normal velocity must vanish at a few times.
    const int n = ctx_->dim();
    constexpr int samples = 17;
    const Real tol = 1e-10 * std::max(Real(1), velocity_->max_speed(0));
    for (int a = 0; a < n; ++a) {
        if (ctx_->periodic()[a]) continue;
        for (int side = 0; side < 2; ++side) {
            const auto segs = ctx_->segments(a, side);
            const int count = n == 1 ? 1 : (n == 2 ? samples : samples * samples);
            for (int s = 0; s < count; ++s) {
                std::array<Real, 3> at{}, x{}, normal{};
                int r = s;
                for (int b = 0; b < n; ++b) {
                    if (b == a) continue;
                    at[b] = (r % samples + 0.5) / samples;
                    r /= samples;
                }
                ctx_->face_point(a, side, at, x, normal);
                const std::span<const Real> xs(x.data(), n);
                const BoundarySegment* seg = nullptr;
                for (const auto* sg : segs)
                    if (sg->contains(xs)) {
                        seg = sg;
                        break;
                    }
                if (seg && seg->type != BoundaryType::SlipWall) continue;
                for (Real t : {0.0, 0.125, 0.25, 0.5, 1.0}) {
                    std::array<Real, 3> u{};
                    velocity_->velocity(xs, t, std::span<Real>(u.data(), n));
                    if (std::abs(u[0] * normal[0] + u[1] * normal[1] + u[2] * normal[2]) > tol)
                        throw ConfigError(seg ? seg->path : std::string("mesh.boundaries"),
                                          "the " + DecContext::face_name(a, side) +
                                              " face is a slip wall, but the '" + velocity_->name() +
                                              "' velocity crosses it (use inflow or transmissive)");
                    if (velocity_->steady()) break;
                }
            }
        }
    }
    (void)model;
}

std::optional<declib::Form> PrescribedAdvection::flux_of_potential(Real t) const
{
    const int n = ctx_->dim();
    if (density_ != DensityKind::None || velocity_kind_ != declib::FieldKind::NMinusOneForm) return std::nullopt;
    // A potential that grows across the box is not a function on a periodic one; the angle of an annulus is no such axis.
    const auto& periodic = ctx_->periodic();
    bool wraps = false;
    for (int a = 0; a < n; ++a) wraps = wraps || (periodic[a] && !(ctx_->geometry().type == MeshGeometry::Type::Annulus && a == 1));
    std::array<Real, 3> at{}, A{};
    for (int a = 0; a < n; ++a) at[a] = ctx_->origin()[a] + ctx_->lengths()[a] / 2;
    if ((wraps && !velocity_->potential_periodic()) || !velocity_->potential(std::span<const Real>(at.data(), n), t, A)) return std::nullopt;
    const VelocityField* u = velocity_.get();
    const auto f = [u, n, t](std::span<const Real> x, std::span<Scalar> v) {
        std::array<Real, 3> a{};
        u->potential(x, t, a);
        for (int c = 0; c < (n == 2 ? 1 : 3); ++c) v[c] = a[c];
    };
    const auto kind = n == 2 ? declib::FieldKind::Components : declib::FieldKind::OneForm;
    const auto space = ctx_->space({n - 2, declib::Orientation::Twisted, declib::Bundle::scalar()});
    declib::Form potential = space->from_function(f, kind, declib::Quadrature{8});
    // The dual cells that walls cut need the potential there: d of the integrals is then the integral of d.
    if (open_ && space->cells().complex == declib::Complex::Dual) potential.set_boundary_values(declib::BoundaryRegion::all(), f, kind, declib::Quadrature{8});
    const auto d = declib::ExteriorDerivative::create(space);
    declib::Form F = d->range()->zeros();
    d->apply(potential, F);
    return F;
}

void PrescribedAdvection::discretize_velocity(Real t, declib::Form& X) const
{
    const VelocityField* u = velocity_.get();
    const ScalarField* rho = density_profile_.get();
    const int n = ctx_->dim();
    // With an advected density the mass flux carries the exact density at t.
    std::optional<declib::FormFunction> rho_t;
    if (density_ == DensityKind::Advected) {
        rho_t = pullback(*advected_profile_, vars_[0].type, n, *velocity_, t);
        if (!rho_t) throw Error("prescribed-advection: the exact density is not known at t = " + std::to_string(t));
    }
    const declib::FormFunction* re = rho_t ? &*rho_t : nullptr;
    const auto f = [u, rho, re, n, t](std::span<const Real> x, std::span<Scalar> v) {
        std::array<Real, 3> w{};
        u->velocity(x, t, std::span<Real>(w.data(), n));
        Real r = rho ? (*rho)(x) : Real(1);
        if (re) {
            Scalar d = 0;
            (*re)(x, std::span<Scalar>(&d, 1));
            r = PetscRealPart(d);
        }
        for (int a = 0; a < n; ++a) v[a] = r * w[a];
    };
    // On bent faces the integrals need a high order to add up to zero around a cell.
    const declib::Quadrature quad{ctx_->mapped() ? 12 : 4};
    std::optional<declib::Form> dA = flux_of_potential(t);
    const declib::Form Xt = dA ? std::move(*dA) : X.space().from_function(f, velocity_kind_, quad);
    PetscCallAbort(PETSC_COMM_WORLD, VecCopy(Xt.global_vec(), X.global_vec()));
    if (!open_) return;
    X.set_exterior_values(f, velocity_kind_);
    if (velocity_order_ > 0) close_slip_walls(X, *ctx_, velocity_order_, carrier_velocity_);
}

PrescribedAdvection::~PrescribedAdvection() = default;

void PrescribedAdvection::set_time(Real t) const
{
    if (velocity_steady_ || t == t_X_) return;
    // A field that is a function of time times a fixed field is integrated over the cells only once, not with an
    // advected density, which moves. The values beyond walls and their closure at slip walls are linear in the field,
    // so the same factor scales them.
    const std::optional<Real> factor = density_ == DensityKind::Advected ? std::nullopt : velocity_->time_factor(t);
    if (factor) {
        if (!X_start_) {
            X_start_ = std::make_unique<declib::Form>(X_->space().zeros());
            discretize_velocity(0.0, *X_start_);
        }
        PetscCallAbort(PETSC_COMM_WORLD, VecAXPBY(X_->global_vec(), *factor, 0.0, X_start_->global_vec()));
        if (open_) PetscCallAbort(PETSC_COMM_WORLD, VecAXPBY(X_->exterior_vec_mut(), *factor, 0.0, X_start_->exterior_vec()));
    } else {
        discretize_velocity(t, *X_);
    }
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
            const std::string path = "initial-conditions.params." + v.name;
            if (p->potential && (v.type.degree == 0 || !v.type.bundle.is_trivial()))
                throw ConfigError(path + ".potential", "a potential needs a form of degree 1 or more, scalar or in a trivial "
                                                       "bundle, not " + declib::to_string(v.type));
            discretize_function([&](const declib::FormType& type) { return p->function(type, n, path); }, p->potential, x[i],
                                declib::Quadrature{quad});
        }
        if (bounded_[i]) {
            const declib::Form d = measures_[i]->density(x[i]);
            min0_[i] = measures_[i]->component_min(d);
            max0_[i] = measures_[i]->component_max(d);
        }
    }
    if (density_ == DensityKind::Advected) {
        int quad = 0;
        advected_profile_ = profile(ic, 0, quad);
        if (!advected_profile_) throw ConfigError("initial-conditions", "no profile for the advected density");
        if (advected_profile_->potential)
            throw ConfigError("initial-conditions.params." + vars_[0].name + ".potential",
                              "the advected density needs its values, not a potential");
        t_X_ = 0;
        discretize_velocity(0.0, *X_);
    }
    if (!open_) return;

    // Inflow segments: the profiles of their states (the run's or their own), held for the whole run.
    inflows_.clear();
    segment_states_.clear();
    segment_inflow_.assign(ctx_->boundary_segments().size(), -1);
    for (const auto& seg : ctx_->boundary_segments()) {
        if (seg.type != BoundaryType::Inflow) continue;
        InflowSource src;
        src.segment = &seg;
        src.moving = seg.moving;
        const InitialCondition* state = &ic;
        if (!seg.state.is_null()) {
            segment_states_.push_back(InitialConditionRegistry::instance().create(
                seg.state.get<std::string>("name"), seg.state.child("name").path(), ctx_,
                seg.state.child_or_empty("params")));
            state = segment_states_.back().get();
        }
        for (std::size_t i = 0; i < vars_.size(); ++i) {
            int quad = 0;
            auto p = profile(*state, i, quad);
            if (!p)
                throw ConfigError(seg.state.is_null() ? seg.path : seg.state.path(),
                                  "the inflow state has no profile for tracer '" + vars_[i].name + "'");
            if (p->potential)
                throw ConfigError(seg.state.is_null() ? seg.path : seg.state.path(),
                                  "the inflow data of tracer '" + vars_[i].name +
                                      "' need its values, not a potential: give the segment a state of its own");
            src.profiles.push_back(std::move(p));
        }
        segment_inflow_[seg.index] = static_cast<int>(inflows_.size());
        inflows_.push_back(std::move(src));
    }
    w_ = std::make_unique<State>(vars_.make_state());
    wj_ = std::make_unique<State>(vars_.make_state());
    wa_ = std::make_unique<State>(vars_.make_state());
    set_inflow(0.0, *w_);
    set_inflow(0.0, *wj_);
    set_inflow(0.0, *wa_);
    t_w_ = t_wj_ = t_wa_ = InflowTime{};
    stage_.reset();
    nodes_.clear();
    have_inflow_ = true;
}

int PrescribedAdvection::inflow_at(std::span<const Real> x) const
{
    // The face the point lies beyond (the axis it is farthest out along, in cells), then the first segment of
    // that face whose box holds it.
    const int n = ctx_->dim();
    int axis = -1, side = 0;
    Real far = -std::numeric_limits<Real>::infinity();
    std::array<Real, 3> xi{};
    ctx_->preimage(x, std::span<Real>(xi.data(), n));
    for (int a = 0; a < n; ++a) {
        if (ctx_->periodic()[a]) continue;
        const Real h = ctx_->spacing(a);
        const Real below = (ctx_->origin()[a] - xi[a]) / h;
        const Real above = (xi[a] - ctx_->origin()[a] - ctx_->lengths()[a]) / h;
        if (below > far) far = below, axis = a, side = 0;
        if (above > far) far = above, axis = a, side = 1;
    }
    if (axis < 0) return -1;
    for (const auto* seg : ctx_->segments(axis, side))
        if (seg->contains(x)) return segment_inflow_[seg->index];
    return -1; // a slip wall
}

void PrescribedAdvection::set_inflow(Real t, State& w) const
{
    const int n = ctx_->dim();
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        const auto& type = vars_[i].type;
        // The data of each inflow segment at t: its profile, pulled back by the flow when moving.
        std::vector<declib::FormFunction> data;
        for (const auto& src : inflows_) {
            const FormProfile& p = *src.profiles[i];
            if (!src.moving) {
                data.push_back(p.function(type, n, src.segment->path));
            } else {
                auto f = pullback(p, type, n, *velocity_, t);
                if (!f) throw ConfigError(src.segment->path, "the exact solution is not known at t = " + std::to_string(t));
                data.push_back(std::move(*f));
            }
        }
        const auto omega = [this, &data](std::span<const Real> x, std::span<Scalar> v) {
            const int k = inflow_at(x);
            if (k < 0) {
                std::fill(v.begin(), v.end(), Scalar(0));
                return;
            }
            data[static_cast<std::size_t>(k)](x, v);
        };
        // Beyond slip walls DecLib++ continues the forms from inside (closed_walls()), whatever the values there. On grids
        // too coarse for that zeros are data of the cut cells, and without any the walls are closed to a density.
        if (!ctx_->has_open_boundaries() &&
            (closed_walls_ || (type.degree == n && ctx_->space(type)->cells().complex == declib::Complex::Dual)))
            continue;
        w[i].set_exterior_values(omega, components_kind(type, n), declib::Quadrature{6});
    }
}

void PrescribedAdvection::begin_stage(Real t, Real dt, const std::vector<Real>& powers) const
{
    stage_.reset();
    const std::size_t p = powers.size() - 1;
    if (!moving_ || !stage_data_ || p == 0) return;
    // The polynomial through the data at the nodes theta_q = q / p has g^(m)(t) dt^m = sum_q D_mq g_q with
    // sum_q D_mq theta_q^j = j! delta_mj, so the weights W_q = sum_m powers[m] D_mq solve
    // sum_q W_q theta_q^j = j! powers[j].
    std::vector<std::vector<Real>> M(p + 1, std::vector<Real>(p + 2));
    Real factorial = 1;
    for (std::size_t j = 0; j <= p; ++j) {
        if (j) factorial *= static_cast<Real>(j);
        for (std::size_t q = 0; q <= p; ++q) M[j][q] = j ? std::pow(static_cast<Real>(q) / static_cast<Real>(p), j) : 1;
        M[j][p + 1] = factorial * powers[j];
    }
    for (std::size_t c = 0; c <= p; ++c) {
        std::size_t top = c;
        for (std::size_t r = c + 1; r <= p; ++r)
            if (std::abs(M[r][c]) > std::abs(M[top][c])) top = r;
        std::swap(M[c], M[top]);
        for (std::size_t r = 0; r <= p; ++r) {
            if (r == c) continue;
            const Real f = M[r][c] / M[c][c];
            for (std::size_t k = c; k <= p + 1; ++k) M[r][k] -= f * M[c][k];
        }
    }
    InflowTime s{t, dt, std::vector<Real>(p + 1)};
    for (std::size_t q = 0; q <= p; ++q) s.weights[q] = M[q][p + 1] / M[q][q];
    stage_ = std::move(s);
}

void PrescribedAdvection::set_nodes() const
{
    const std::size_t p = stage_->weights.size() - 1;
    std::vector<std::pair<Real, State>> held = std::move(nodes_);
    nodes_.clear();
    for (std::size_t q = 0; q <= p; ++q) {
        const Real tq = stage_->t + stage_->dt * static_cast<Real>(q) / static_cast<Real>(p);
        // The last node of a step is the first of the next one.
        const auto it = std::find_if(held.begin(), held.end(), [tq](const auto& n) { return n.first == tq; });
        if (it != held.end()) {
            nodes_.push_back(std::move(*it));
            held.erase(it);
            continue;
        }
        nodes_.emplace_back(tq, vars_.make_state());
        set_inflow(tq, nodes_.back().second);
    }
}

void PrescribedAdvection::update_inflow(Real t, State& w, InflowTime& held) const
{
    if (!moving_) return;
    const InflowTime now = stage_ ? *stage_ : InflowTime{t, 0, {}};
    if (now == held) return;
    if (!stage_) {
        set_inflow(t, w);
    } else {
        const std::size_t p = stage_->weights.size() - 1;
        if (nodes_.size() != p + 1 || nodes_.front().first != stage_->t || nodes_.back().first != stage_->t + stage_->dt) set_nodes();
        for (std::size_t i = 0; i < vars_.size(); ++i) {
            Vec v = w[i].exterior_vec_mut();
            PetscCallAbort(PETSC_COMM_WORLD, VecZeroEntries(v));
            for (std::size_t q = 0; q <= p; ++q)
                PetscCallAbort(PETSC_COMM_WORLD, VecAXPY(v, stage_->weights[q], nodes_[q].second[i].exterior_vec()));
        }
    }
    held = now;
}

const State& PrescribedAdvection::with_inflow(Real t, const State& x, State& w, InflowTime& held) const
{
    if (!open_) return x;
    if (!have_inflow_) throw Error("prescribed-advection: the inflow data are set by initialize()");
    for (std::size_t i = 0; i < vars_.size(); ++i)
        PetscCallAbort(PETSC_COMM_WORLD, VecCopy(x[i].global_vec(), w[i].global_vec()));
    update_inflow(t, w, held);
    return w;
}

bool PrescribedAdvection::exact_state(const InitialCondition& ic, Real t, State& x) const
{
    // On open grids the pullback is the solution only if the run's own exact solution flows in everywhere.
    if (open_ && !exact_open_) return false;
    const int n = ctx_->dim();
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        int quad = 0;
        const auto p = profile(ic, i, quad);
        if (!p) return false;
        declib::FormType given = vars_[i].type;
        if (p->potential) given.degree -= 1;
        if (!pullback(*p, given, n, *velocity_, t)) return false;
        // The pullback commutes with d, so a potential is pulled back as the (k-1)-form it is.
        discretize_function([&](const declib::FormType& type) { return *pullback(*p, type, n, *velocity_, t); }, p->potential,
                            x[i], declib::Quadrature{quad});
    }
    return true;
}

bool PrescribedAdvection::exact_at_some_times_only() const { return !velocity_->flow_known_at_all_times(); }

void PrescribedAdvection::rhs(Real t, const State& x, State& xdot) const
{
    set_time(t);
    tendency_->apply(with_inflow(t, x, *w_, t_w_), xdot);
}

declib::MultiOpPtr PrescribedAdvection::linearization(Real t, const State& x) const
{
    set_time(t);
    // A copy of its own: the Picard linearization of WENO holds its state.
    return tendency_->jacobian(with_inflow(t, x, *wj_, t_wj_), linearization_of(linearization_quality()));
}

declib::MultiOpPtr PrescribedAdvection::approximate_linearization(Real t, const State& x) const
{
    if (!dense_linearization()) return linearization(t, x);
    set_time(t);
    return tendency_->jacobian(with_inflow(t, x, *wa_, t_wa_), declib::Linearization::Approximate);
}

bool PrescribedAdvection::dense_linearization() const
{
    return linearization_quality() != LinearizationQuality::Approximate && tendency_->has_dense_jacobian();
}

LinearizationQuality PrescribedAdvection::linearization_quality() const
{
    if (!skew_.empty()) return LinearizationQuality::Exact; // affine
    return linearization_quality_of(tendency_->derivative_quality(1));
}

bool PrescribedAdvection::linear() const
{
    if (ctx_->has_inflow()) return false;                    // inflow data make it affine, rhs(t, 0) != 0
    if (!skew_.empty()) return true;
    if (density_ == DensityKind::Advected) return false;     // F / rho_bar(q) for every scheme
    if (euler_step_) return false;                           // the limiter's factors depend on the form
    // A face bound makes even the upwind reconstruction nonlinear; it also makes the Jacobian inexact.
    return std::all_of(lie_.begin(), lie_.end(),
                       [](const auto& l) { return l->scheme().is_linear_in_form() && l->has_exact_jacobian(); });
}

bool PrescribedAdvection::autonomous() const { return velocity_steady_ && !moving_; }

bool PrescribedAdvection::constrained() const
{
    return open_ && !skew_.empty() && skew_inflow_ == declib::SkewInflow::Strong;
}

void PrescribedAdvection::constrain(Real t, State& x) const
{
    if (!constrained()) return;
    if (!have_inflow_) throw Error("prescribed-advection: the inflow data are set by initialize()");
    update_inflow(t, *w_, t_w_);
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        x[i].set_exterior_values((*w_)[i]);
        skew_[i]->impose_inflow(x[i]);
        x[i].clear_exterior_values();
    }
}

std::optional<Real> PrescribedAdvection::boundary_flux(std::size_t i, Real t, const State& x) const
{
    if (skew_.empty() || !skew_.at(i)->bounded()) return std::nullopt;
    return skew_[i]->boundary_energy_rate(with_inflow(t, x, *w_, t_w_)[i]);
}

Real PrescribedAdvection::max_wavespeed(Real t, const State&) const { return velocity_->max_speed(t); }

void PrescribedAdvection::statistics(Real t, const State& x, StatsRow& row) const
{
    const int n = ctx_->dim();
    // The tendency of a density changes its total through the boundary alone.
    std::optional<State> xdot;
    if (open_ && std::any_of(vars_.all().begin(), vars_.all().end(), [n](const auto& v) { return v.type.degree == n; })) {
        xdot.emplace(vars_.make_state());
        rhs(t, x, *xdot);
    }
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
            if (xdot) {
                VecSum((*xdot)[i].global_vec(), &total);
                row.add("mass_rate_" + v.name, PetscRealPart(total));
            }
        }
        row.add("min_" + v.name, mn);
        row.add("max_" + v.name, mx);
        row.add("norm2_" + v.name, q.norm2());
        if (const auto flux = boundary_flux(i, t, x)) row.add("boundary_flux_" + v.name, *flux);
        row.add("energy_" + v.name, measures_[i]->energy(q));
        row.add("l1_" + v.name, measures_[i]->l1(q));
        row.add("linf_" + v.name, measures_[i]->linf(q));
        if (d_[i]) {
            declib::Form dq = d_[i]->range()->zeros();
            d_[i]->apply(q, dq);
            row.add("linf_d_" + v.name, d_measures_[i]->linf(dq));
        }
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
