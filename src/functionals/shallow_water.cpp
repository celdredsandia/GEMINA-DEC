#include "gemina/functionals/shallow_water.hpp"

#include <algorithm>
#include <cmath>

#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/hodge_options.hpp"
#include "gemina/ic/scaled_fields.hpp"
#include "../discrete/boundary_faces.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("thermal-shallow-water: PETSc error");
}

/// The options of the `kinetic_energy` key: a scheme's name, or a block with the scheme and its parameter.
declib::PhiOptions kinetic_energy_options(const Config& block)
{
    std::string scheme;
    if (block.is_map()) {
        block.expect_keys({"scheme", "blend", "cross_weight"});
        scheme = block.get<std::string>("scheme");
    } else {
        scheme = block.as<std::string>();
    }
    declib::PhiOptions o;
    if (scheme == "combinatorial") o.scheme = declib::PhiScheme::Combinatorial;
    else if (scheme == "metric") o.scheme = declib::PhiScheme::Metric;
    else if (scheme == "blended") o.scheme = declib::PhiScheme::Blended;
    else if (scheme == "hollingsworth") o.scheme = declib::PhiScheme::Hollingsworth;
    else
        throw ConfigError(block.is_map() ? block.child("scheme").path() : block.path(),
                          "must be combinatorial, metric, blended or hollingsworth");
    if (!block.is_map()) return o;
    const auto weight = [&block, &scheme](const char* key, const char* owner, Real fallback) {
        if (!block.has(key)) return fallback;
        const std::string path = block.child(key).path();
        if (scheme != owner) throw ConfigError(path, std::string("needs scheme: ") + owner);
        const Real w = block.get<Real>(key);
        if (!(w >= 0 && w <= 1)) throw ConfigError(path, "must lie in [0, 1]");
        return w;
    };
    o.blend = weight("blend", "blended", o.blend);
    o.cross_weight = weight("cross_weight", "hollingsworth", o.cross_weight);
    return o;
}

} // namespace

Unit ThermalShallowWaterHamiltonian::buoyancy_gradient_unit()
{
    return Unit::velocity() * Unit::velocity() * Unit::value("h") / Unit::value("S");
}

ThermalShallowWaterHamiltonian::ThermalShallowWaterHamiltonian(std::shared_ptr<const DecContext> ctx,
                                                               const Config& block, bool moist)
    : ctx_(std::move(ctx)), path_(block.path()), moist_(moist)
{
    if (moist_) block.expect_keys({"type", "topography", "kinetic_energy", "latent_energy", "hodge_star"});
    else block.expect_keys({"type", "topography", "kinetic_energy", "hodge_star"});
    if (moist_) {
        L_ = block.get<Real>("latent_energy", 0.0);
        if (!(L_ >= 0)) throw ConfigError(block.path() + ".latent_energy", "must not be negative");
        // -L Qv is an energy: with it the ratio L / pi is that of the unscaled model.
        L_ = ctx_->scaled(L_, Unit::velocity() * Unit::velocity() * Unit::value("h") / Unit::value("Qv"));
    }
    if (ctx_->scales()) P_ = ctx_->scales()->potential_factor();
    if (ctx_->dim() > 2)
        throw ConfigError(block.path(), "shallow water needs dim 1 or 2, the mesh has dim " + std::to_string(ctx_->dim()));
    if (block.has("kinetic_energy")) kinetic_ = kinetic_energy_options(block.child("kinetic_energy"));
    if (const Config stars = block.child_or_empty("hodge_star"); !stars.is_null()) {
        stars.expect_keys({"velocity", "density"});
        velocity_star_ = read_hodge_options(stars.child_or_empty("velocity"));
        density_star_ = read_hodge_options(stars.child_or_empty("density"));
        if (kinetic_ && kinetic_->scheme == declib::PhiScheme::Hollingsworth && !velocity_star_.is_diagonal())
            throw ConfigError(block.path() + ".kinetic_energy", "hollingsworth needs the diagonal star of the velocity (hodge_star.velocity)");
        if (moist_ && !density_star_.is_diagonal())
            throw ConfigError(stars.child("density").path(), "the moist physics needs the diagonal star");
    }
    topography_ = block.child_or_empty("topography");
    if (!topography_.is_null() && topography_.is_map()) (void)make_coefficient_field(topography_, *ctx_, Unit::value("b")); // validate now
    else if (!topography_.is_null()) (void)topography_.as<Real>();
}

std::vector<StateVariable> ThermalShallowWaterHamiltonian::variables() const
{
    const int n = ctx_->dim();
    const declib::FormType density{n, declib::Orientation::Twisted, declib::Bundle::scalar()};
    std::vector<StateVariable> v;
    v.push_back({"h", density, Role::Active, "B_h", ""});
    v.push_back({"S", density, Role::Active, "B_S", ""});
    if (moist_)
        for (const char* q : {"Qv", "Qc", "Qr"}) v.push_back({q, density, Role::Inactive, "", ""});
    return v;
}

void ThermalShallowWaterHamiltonian::bind(const VariableSet& vars)
{
    const int n = ctx_->dim();
    velocity_form_ = vars.contains("v");
    if (velocity_form_ == vars.contains("m"))
        throw ConfigError(path_, velocity_form_ ? "the model has both the momentum m and the velocity v"
                                                : "needs the momentum m of a lie-poisson bracket or the velocity v of "
                                                  "a curl-form bracket");
    if (kinetic_ && !velocity_form_)
        throw ConfigError(path_ + ".kinetic_energy", "chooses the kinetic energy of the velocity v of a curl-form bracket; the "
                                                     "energy of the momentum m has no such choice");
    if (!velocity_form_ && !velocity_star_.is_diagonal())
        throw ConfigError(path_ + ".hodge_star.velocity", "is the star of the velocity v of a curl-form bracket; the energy of the momentum m has none");
    if (velocity_form_ && ctx_->has_open_boundaries() && !velocity_star_.is_diagonal() && velocity_star_.order > 2)
        throw ConfigError(path_ + ".hodge_star.velocity", "open boundaries need a star of order 2: the wide rows of the others do not converge next to them");
    im_ = vars.index(velocity_form_ ? "v" : "m");
    ih_ = vars.index("h");
    iS_ = vars.index("S");
    if (moist_) {
        iv_ = vars.index("Qv");
        ic_ = vars.index("Qc");
        ir_ = vars.index("Qr");
    }
    names_.clear();
    for (std::size_t i = 0; i < vars.size(); ++i) names_.push_back(vars[i].name);
    const auto hspace = vars.space("h");
    if (!(vars[iS_].type == vars[ih_].type))
        throw ConfigError(path_, "h and S must be forms of the same type");
    if (!velocity_form_ && vars.space("m")->local_size() != hspace->local_size() * static_cast<std::size_t>(n))
        throw ConfigError(path_, "m and h do not share their cells (use mesh.grid_mapping: twisted-on-primal)");
    const auto centers = hspace->dual_space();

    // 1/|cell|: the Hodge star of the n-form whose cell integrals are 1.
    declib::Form ones = hspace->zeros();
    ones.fill(1);
    inv_vol_ = std::make_unique<declib::Form>(centers->zeros());
    point_value_star(hspace, ctx_->orthogonal())->apply(ones, *inv_vol_);

    const auto periodic = ctx_->periodic();
    const bool walls = !std::ranges::all_of(periodic, [](bool p) { return p; });
    if (velocity_form_ && walls && vars.space("v")->cells().complex != declib::Complex::Dual) {
        // The boundary runs through the centers of the outer cells of h.
        declib::Form one = centers->zeros();
        one.fill(1);
        inner_cells_ = std::make_unique<declib::Form>((*declib::boundary_projection(centers, {declib::BoundaryRegion::all()}))(one));
        one.axpy(-1, *inner_cells_);
        wall_cells_ = std::make_unique<declib::Form>(centers->zeros());
        check(VecPointwiseDivide(wall_cells_->global_vec(), one.global_vec(), inv_vol_->global_vec()));
    }

    if (topography_.is_null()) {
        b_ = std::make_unique<declib::Form>(centers->zeros());
    } else if (topography_.is_map()) {
        // Means over the cells, like the depth, so that h + b is uniform on the grid where it is uniform.
        const auto prof = make_coefficient_field(topography_, *ctx_, Unit::value("b"));
        declib::Form volumes = hspace->zeros();
        discretize_density(*prof, volumes, path_ + ".topography");
        b_ = std::make_unique<declib::Form>(centers->zeros());
        check(VecPointwiseMult(b_->global_vec(), volumes.global_vec(), inv_vol_->global_vec()));
    } else {
        b_ = std::make_unique<declib::Form>(centers->zeros());
        b_->fill(ctx_->scaled(topography_.as<Real>(), Unit::value("b")));
    }
    if (!density_star_.is_diagonal()) {
        // The potential energy 1/2 S^T M h + b^T S with the star's matrix M, and b = M b' for the integrals b' of the topography over
        // the cells: on a uniform mesh a surface h + b' that is level stays so in dH/dS.
        declib::HodgeOptions o = density_star_;
        o.sparse_from.fill(hspace->cells().complex);
        try {
            mass_ = mass_matrix(hspace, o);
        } catch (const std::exception& e) {
            throw ConfigError(path_ + ".hodge_star.density", e.what());
        }
        declib::Form volumes = hspace->zeros(), values = hspace->zeros();
        check(VecPointwiseDivide(volumes.global_vec(), b_->global_vec(), inv_vol_->global_vec()));
        mass_->apply(volumes, values);
        check(VecCopy(values.global_vec(), b_->global_vec()));
    }
    // The graph's coefficients in the layout of h, and the per-cell maps between m and h.
    inv_vol_h_ = std::make_unique<declib::Form>(hspace->zeros());
    check(VecCopy(inv_vol_->global_vec(), inv_vol_h_->global_vec()));
    half_inv_vol_h_ = std::make_unique<declib::Form>(hspace->zeros());
    check(VecAXPY(half_inv_vol_h_->global_vec(), 0.5 * P_, inv_vol_->global_vec()));
    b_h_ = std::make_unique<declib::Form>(hspace->zeros());
    check(VecCopy(b_->global_vec(), b_h_->global_vec()));
    b_h_->scale(P_);
    noise_ = GridNoise(hspace, n);
    if (velocity_form_) {
        uniform_.clear();
        // The energies that are no product of two velocities take a difference, with a step of the same size in every scaling.
        unit_velocity_ = kinetic_ && kinetic_->scheme == declib::PhiScheme::Hollingsworth ? ctx_->scaled(1, Unit::velocity()) : 1;
        for (int a = 0; a < n; ++a)
            uniform_.push_back(vars.space("v")->from_function([a, size = unit_velocity_](std::span<const Real>, std::span<Scalar> u) {
                u[static_cast<std::size_t>(a)] = size;
            },
                                                              declib::FieldKind::OneForm));
        const declib::SpacePtr edges = vars.space("v");
        if (velocity_star_.is_diagonal() && !ctx_->orthogonal())
            throw ConfigError(path_ + ".hodge_star.velocity", "the diagonal star needs an orthogonal mesh (mesh.geometry: rectilinear, stretched or annulus), not " +
                                                                  ctx_->geometry().name + "; choose galerkin, metric-averaged, discrete-geometric or collocation");
        if (!velocity_star_.is_diagonal() && walls && edges->cells().complex == declib::Complex::Dual)
            throw ConfigError(path_ + ".hodge_star.velocity", "walls with mesh.grid_mapping: twisted-on-primal need the diagonal star; "
                                                              "use straight-on-primal");
        declib::HodgeOptions o = velocity_star_;
        o.sparse_from.fill(edges->cells().complex); // v -> *v is the sparse direction
        try {
            star_ = declib::HodgeStar::create(edges, o);
        } catch (const std::exception& e) {
            throw ConfigError(path_ + ".hodge_star.velocity", e.what());
        }
        const declib::PhiOptions energy = kinetic_.value_or(declib::PhiOptions{});
        if (energy.scheme == declib::PhiScheme::Hollingsworth)
            modified_energy_ = declib::KineticEnergy::create(vars.space("v"), energy, star_);
        else phi_ = declib::TriskPhi::create(vars.space("v"), energy);
        if (walls && vars.space("v")->cells().complex == declib::Complex::Dual) {
            // The flux edges *e that lie in a wall are primal cells, the edges e of v that cross it dual ones.
            const declib::SpacePtr flux = vars.dual_space("v");
            const auto closed = ctx_->has_open_boundaries() ? ctx_->regions(BoundaryType::SlipWall)
                                                            : std::vector{declib::BoundaryRegion::all()};
            const auto segments = ctx_->boundary_segments();
            const bool mixed = std::any_of(segments.begin(), segments.end(), [&](const BoundarySegment& s) { return ctx_->boundary(s.axis, s.side) == BoundaryType::Mixed; });
            if (closed.empty() && !mixed) return;
            if (mixed) { // sides that are walls in parts
                declib::Form open = flux->zeros();
                open.fill(1).axpy(-1, detail::wall_faces(*ctx_, flux));
                no_flux_ = declib::diagonal(std::move(open));
            } else {
                no_flux_ = declib::boundary_projection(flux, closed);
            }
            to_flux_ = declib::layout_identity(vars.space("v"), flux);
            from_flux_ = declib::layout_identity(flux, vars.space("v"));
            declib::Form one = flux->zeros();
            one.fill(1);
            no_flux_mask_ = std::make_unique<declib::Form>((*no_flux_)(one));
        }
        return;
    }
    const std::vector<Scalar> unit(static_cast<std::size_t>(n), 1);
    fiber_sum_ = declib::fiber_map(vars.space("m"), hspace, unit);
    fiber_copy_ = declib::fiber_map(hspace, vars.space("m"), unit);
}

declib::Expr ThermalShallowWaterHamiltonian::squared_speed(const StateExprs& x) const
{
    if (modified_energy_) return 2.0 * (*modified_energy_)(x.at(im_));
    // Two nodes instead of declib::KineticEnergy, which has no third derivative: with them the tendency
    // has second-order adjoints.
    return (*phi_)(x.at(im_), (*star_)(x.at(im_)));
}

declib::Expr ThermalShallowWaterHamiltonian::kinetic_density(const StateExprs& x) const
{
    namespace vw = declib::valuewise;
    if (velocity_form_) return vw::multiply(depth(x), squared_speed(x));
    // 1/2 sum_a m_ca^2 / h_c per cell, without the 1/2.
    return (*fiber_sum_)(vw::divide(vw::multiply(x.at(im_), x.at(im_)), (*fiber_copy_)(x.at(ih_))));
}

declib::Expr ThermalShallowWaterHamiltonian::potential_density(const StateExprs& x) const
{
    // P S_c (h_c / (2|c|) + b_c) per cell.
    return declib::valuewise::multiply(x.at(iS_), buoyancy_gradient(x));
}

declib::Expr ThermalShallowWaterHamiltonian::buoyancy_gradient(const StateExprs& x) const
{
    const declib::Expr half_depth = mass_ ? (0.5 * P_) * (*mass_)(x.at(ih_))
                                          : declib::valuewise::multiply(x.at(ih_), declib::Expr::constant(half_inv_vol_h_->copy(), "P/(2|c|)"));
    return half_depth +
           declib::Expr::constant(b_h_->copy(), "P b");
}

declib::Expr ThermalShallowWaterHamiltonian::depth(const StateExprs& x) const
{
    return declib::valuewise::multiply(x.at(ih_), declib::Expr::constant(inv_vol_h_->copy(), "1/|c|"));
}

std::optional<declib::ScalarExpr> ThermalShallowWaterHamiltonian::expression(const StateExprs& x) const
{
    const declib::ScalarExpr e = 0.5 * declib::sum_of(kinetic_density(x)) + declib::sum_of(potential_density(x));
    return L_ > 0 ? e - L_ * declib::sum_of(x.at(iv_)) : e;
}

Real ThermalShallowWaterHamiltonian::max_wavespeed(const State& x) const
{
    return stats_(x, "wave speed", [this](const StateExprs& v) {
        namespace vw = declib::valuewise;
        // max_c sum_a |m_ca / h_c| + sqrt(P S_c / |c|), the gravity wave speed clipped at 0.
        const declib::Expr iv = declib::Expr::constant(inv_vol_h_->copy(), "1/|c|");
        const declib::Expr u =
            velocity_form_ ? vw::sqrt(vw::max(2.0 * vw::multiply(squared_speed(v), iv), 0))
                           : (*fiber_sum_)(vw::abs(vw::divide(v.at(im_), (*fiber_copy_)(v.at(ih_)))));
        return declib::max_of(u + sound_speed(v));
    });
}

declib::Expr ThermalShallowWaterHamiltonian::sound_speed(const StateExprs& x) const
{
    namespace vw = declib::valuewise;
    const declib::Expr c2 = vw::multiply(x.at(iS_), declib::Expr::constant(inv_vol_h_->copy(), "1/|c|"));
    return vw::sqrt(vw::max(P_ == 1 ? c2 : P_ * c2, 0));
}

Real ThermalShallowWaterHamiltonian::kinetic_energy(const State& x) const
{
    return stats_(x, "kinetic energy", [this](const StateExprs& v) { return 0.5 * declib::sum_of(kinetic_density(v)); });
}

Real ThermalShallowWaterHamiltonian::momentum(const State& x, int axis) const
{
    return stats_(x, "momentum " + std::to_string(axis), [this, axis](const StateExprs& v) {
        if (!velocity_form_) {
            std::vector<Scalar> component(static_cast<std::size_t>(ctx_->dim()), 0);
            component[static_cast<std::size_t>(axis)] = 1;
            return declib::sum_of((*declib::fiber_map(v.at(im_).space(), v.at(ih_).space(), component))(v.at(im_)));
        }
        const declib::Expr e = declib::Expr::constant(uniform_[static_cast<std::size_t>(axis)].copy(), "e");
        const declib::Expr& u = v.at(im_);
        // |u|^2 = B(u, u): the derivative of the energy along the uniform velocity e is sum h B(u, e).
        if (!modified_energy_)
            return 0.5 * declib::sum_of(declib::valuewise::multiply(depth(v), (*phi_)(u, (*star_)(e)) + (*phi_)(e, (*star_)(u))));
        // K is quadratic in u: 2 B(u, e) = K(u + e) - K(u - e) exactly.
        return (0.5 / unit_velocity_) * declib::sum_of(declib::valuewise::multiply(depth(v), (*modified_energy_)(u + e) - (*modified_energy_)(u - e)));
    });
}

Real ThermalShallowWaterHamiltonian::close_energy(Real change, Real scale, State& x) const
{
    const Real K = kinetic_energy(x);
    if (!(K > 1e-12 * scale)) return 0;
    const Real square = 1 + change / K;
    if (!(square > 0))
        throw Error("thermal-shallow-water: the kinetic energy " + std::to_string(K) + " cannot give up the " +
                    std::to_string(-change) + " that the energy of the step is off by; reduce the time step or take more sweeps");
    const Real alpha = std::sqrt(square);
    x[im_].scale(alpha);
    for (std::size_t i = 0; i < names_.size(); ++i)
        if (velocity_form_ && names_[i] == "v_wall") x[i].scale(alpha);
    return alpha - 1;
}

StateExprs ThermalShallowWaterHamiltonian::closure_expression(const declib::ScalarExpr& change, const StateExprs& x) const
{
    const declib::ScalarExpr alpha = declib::scalar::sqrt(1.0 + change / (0.5 * declib::sum_of(kinetic_density(x))));
    StateExprs out(x.size());
    for (std::size_t i = 0; i < names_.size(); ++i)
        if (i == im_ || (velocity_form_ && names_[i] == "v_wall")) out[i] = alpha * x[i];
    return out;
}

bool ThermalShallowWaterHamiltonian::admissible(const State& x) const
{
    for (const std::size_t i : {ih_, iS_}) {
        PetscReal least = 0;
        check(VecMin(x[i].global_vec(), nullptr, &least));
        if (!(least > 0)) return false;
    }
    return true;
}

void ThermalShallowWaterHamiltonian::state_weights(const State& x, State& w) const
{
    const auto mean = [&x](std::size_t i) {
        PetscReal s = 0;
        check(VecNorm(x[i].global_vec(), NORM_1, &s));
        return s / static_cast<Real>(x[i].space().global_size());
    };
    PetscScalar cells = 0;
    check(VecSum(inv_vol_->global_vec(), &cells));
    const Real n = static_cast<Real>(inv_vol_->space().global_size());
    const Real width = std::pow(n / PetscRealPart(cells), 1.0 / ctx_->dim());
    const Real h = mean(ih_), c = max_wavespeed(x);
    for (std::size_t i = 0; i < names_.size(); ++i) {
        const bool momentum = i == im_ || names_[i] == "v_wall";
        const Real q = momentum ? c * (velocity_form_ ? width : h) : mean(i);
        // A water density that is still zero is measured by h.
        w[i].fill(1 / (q > 0 ? q * q : (h > 0 ? h * h : 1)));
    }
}

void ThermalShallowWaterHamiltonian::statistics(const State& x, StatsRow& row) const
{
    row.add("kinetic_energy", kinetic_energy(x), Unit::energy());
    row.add("potential_energy", stats_(x, "potential energy",
                                       [this](const StateExprs& v) { return declib::sum_of(potential_density(v)); }),
            Unit::energy());
    const Unit depth_unit = Unit::value("h"), buoyancy_unit = Unit::value("S") / Unit::value("h");
    row.add("min_h", stats_(x, "min h", [this](const StateExprs& v) { return declib::min_of(depth(v)); }), depth_unit);
    row.add("max_h", stats_(x, "max h", [this](const StateExprs& v) { return declib::max_of(depth(v)); }), depth_unit);
    const auto buoyancy = [this](const StateExprs& v) { return declib::valuewise::divide(v.at(iS_), v.at(ih_)); };
    row.add("min_buoyancy", stats_(x, "min buoyancy", [&](const StateExprs& v) { return declib::min_of(buoyancy(v)); }),
            buoyancy_unit);
    row.add("max_buoyancy", stats_(x, "max buoyancy", [&](const StateExprs& v) { return declib::max_of(buoyancy(v)); }),
            buoyancy_unit);
    const char* const axes[] = {"momentum_x", "momentum_y"};
    for (int a = 0; a < ctx_->dim(); ++a)
        row.add(axes[a], momentum(x, a), depth_unit * Unit::velocity() * Unit::length(ctx_->dim()));
    if (velocity_form_)
        row.add("min_specific_kinetic_energy", stats_(x, "min kinetic energy", [this](const StateExprs& v) {
                    return declib::min_of(0.5 * declib::valuewise::multiply(squared_speed(v), declib::Expr::constant(inv_vol_h_->copy(), "1/|c|")));
                }), Unit::velocity() * Unit::velocity());
    row.add("noise_h", noise_.share(stats_, x, "h", [this](const StateExprs& v) { return depth(v); }), Unit::one());
    row.add("noise_buoyancy", noise_.share(stats_, x, "buoyancy", buoyancy), Unit::one());
    if (!moist_) return;
    const auto total = [this, &x](const char* key, std::size_t i) {
        return stats_(x, key, [i](const StateExprs& v) { return declib::sum_of(v.at(i)); });
    };
    const Real vapour = total("total vapour", iv_), cloud = total("total cloud", ic_), rain = total("total rain", ir_);
    const Unit water = Unit::value("Qv") * Unit::length(ctx_->dim());
    row.add("latent_energy", -L_ * vapour, Unit::energy());
    row.add("total_water", vapour + cloud + rain, water);
    row.add("total_cloud", cloud, water);
    row.add("total_rain", rain, water);
}

void ThermalShallowWaterHamiltonian::constrain(declib::MultiForm& v, const std::vector<std::size_t>& vars) const
{
    if (!no_flux_) return;
    // The mask is the same diagonal for v and for its gradient (one value per edge in one order).
    for (std::size_t i : vars)
        if (i == im_) check(VecPointwiseMult(v[i].global_vec(), v[i].global_vec(), no_flux_mask_->global_vec()));
}

std::vector<declib::Expr> ThermalShallowWaterHamiltonian::constraint_expression(const StateExprs& v,
                                                                                const std::vector<std::size_t>& vars) const
{
    if (!no_flux_) return {};
    std::vector<declib::Expr> out = v;
    for (std::size_t i : vars)
        if (i == im_) out[i] = (*from_flux_)((*no_flux_)((*to_flux_)(v[i])));
    return out;
}

void ThermalShallowWaterHamiltonian::discretize_density(const ScalarField& f, declib::Form& out, const std::string& path) const
{
    discretize_scalar(f, out, path);
    if (!wall_cells_) return;
    // The value of a cell that the boundary cuts acts on the boundary, where the cell's center lies.
    const declib::Form at = wall_cells_->space().from_function([&f](std::span<const Real> x, std::span<Scalar> v) { v[0] = f(x); });
    check(VecPointwiseMult(out.global_vec(), out.global_vec(), inner_cells_->global_vec()));
    declib::Form walls = out.space().zeros();
    check(VecPointwiseMult(walls.global_vec(), at.global_vec(), wall_cells_->global_vec()));
    out.axpy(1, walls);
}

bool ThermalShallowWaterHamiltonian::discretize(std::size_t var, const InitialCondition& ic, Real t,
                                                declib::Form& out) const
{
    if (t > 0 && !ic.has_exact_solution()) return false;
    const bool wall_velocity = velocity_form_ && var < names_.size() && names_[var] == "v_wall";
    if (var != im_ && !wall_velocity) {
        // Scalars (h, S, the water densities, tracers): cell integrals of the density, at t > 0 from the
        // initial condition's exact solution.
        InitialCondition::ScalarFunction f;
        if (var >= names_.size() || !ic.scalar_at(names_[var], t, f)) return false;
        struct Field final : ScalarField {
            const InitialCondition::ScalarFunction* f;
            Real operator()(std::span<const Real> x) const override { return (*f)(x); }
        } field;
        field.f = &f;
        discretize_density(field, out, "initial-conditions");
        return true;
    }
    InitialCondition::ScalarFunction h;
    InitialCondition::VectorFunction u;
    if (!ic.scalar_at("h", t, h) || !ic.vector_field("u", t, u)) {
        if (t > 0) return false;
        throw ConfigError("initial-conditions", "shallow water needs the scalar 'h' and the vector field 'u'");
    }
    if (velocity_form_) {
        declib::Form v = out.space().from_function(
            [&u](std::span<const Real> x, std::span<Scalar> c) { u(x, c); }, declib::FieldKind::OneForm);
        out.fill(0).axpy(1, v);
        return true;
    }
    const int n = ctx_->dim();
    declib::Form g = out.space().from_function([&h, &u, n](std::span<const Real> x, std::span<Scalar> v) {
        u(x, v);
        const Real hx = h(x);
        for (int a = 0; a < n; ++a) v[a] *= hx;
    });
    out.fill(0).axpy(1, g);
    return true;
}

} // namespace gemina
