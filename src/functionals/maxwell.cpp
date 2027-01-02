#include "gemina/functionals/maxwell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <mpi.h>
#include <petscvec.h>

#include "gemina/core/errors.hpp"
#include "gemina/discrete/constrained_star.hpp"
#include "gemina/discrete/hodge_options.hpp"
#include "gemina/ic/scaled_fields.hpp"

namespace gemina {

MaxwellStars read_maxwell_stars(const Config& block, const DecContext& ctx)
{
    MaxwellStars stars;
    auto& [electric, magnetic] = stars;
    using declib::HodgeScheme;
    const std::vector<std::string> more{"sparse_side", "tolerance"};
    const bool split = block.is_map() && (block.has("electric") || block.has("magnetic"));
    if (split) block.expect_keys({"electric", "magnetic"});
    const Config e = split ? block.child_or_empty("electric") : block, m = split ? block.child_or_empty("magnetic") : block;
    const auto read = [&](const Config& b, bool electric) {
        if (b.is_null() || (split && b.is_map() && b.size() == 0)) return declib::HodgeOptions();
        return read_hodge_options(b, electric || !split ? more : std::vector<std::string>{});
    };
    electric = read(e, true);
    magnetic = read(m, false);
    if (!electric.is_diagonal()) {
        // By default the inverse is sparse where that costs no order: E is then explicit but for the walls.
        const bool explicit_star = electric.scheme == HodgeScheme::MetricAveraged ||
                                   (electric.scheme == HodgeScheme::HighOrder && electric.variant != declib::HighOrderVariant::Sbp);
        const auto side = e.get<std::string>("sparse_side", explicit_star ? "dual" : "primal");
        if (side != "primal" && side != "dual") throw ConfigError(e.child("sparse_side").path(), "must be primal or dual");
        electric.sparse_from[1] = side == "dual" ? declib::Complex::Dual : declib::Complex::Primal;
        electric.inverse_solver.rtol = e.get<Real>("tolerance", electric.inverse_solver.rtol);
        if (!(electric.inverse_solver.rtol > 0 && electric.inverse_solver.rtol < 1))
            throw ConfigError(e.child("tolerance").path(), "must be between 0 and 1");
    } else if (e.is_map()) {
        for (const auto& key : more)
            if (e.has(key)) throw ConfigError(e.child(key).path(), "does not apply to the diagonal star");
    }
    // The bracket pairs forms dof by dof, in which the mass matrices are symmetric, not the cross-paired stars.
    electric.collocation_variant = magnetic.collocation_variant = declib::CollocationVariant::Mass;
    if (!(electric.is_diagonal() && magnetic.is_diagonal()) && ctx.grid_mapping_name() != "straight-on-primal")
        throw ConfigError(block.path(), "stars other than the diagonal one need mesh.grid_mapping: straight-on-primal");
    return stars;
}

MaxwellHamiltonian::MaxwellHamiltonian(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "epsilon", "mu", "internal_energy", "hodge_star", "momentum"});
    momentum_ = block.get<bool>("momentum", false);
    if (ctx_->dim() != 3)
        throw ConfigError(block.path(), "maxwell needs dim 3, the mesh has dim " + std::to_string(ctx_->dim()));
    // In scaled variables mu holds the factor (velocity scale / light speed)^2 of the magnetic energy.
    eps_ = read_coefficient(block, "epsilon", Unit::value("D") / Unit::value("E"));
    mu_ = read_coefficient(block, "mu", Unit::value("B") / Unit::value("H"));
    if (block.has("hodge_star")) stars_ = read_maxwell_stars(block.child("hodge_star"), *ctx_);
    const auto needs_constant = [&](const Coefficient& c, const declib::HodgeOptions& o, const char* key) {
        if (c.profile && o.scheme == declib::HodgeScheme::HighOrder)
            throw ConfigError(path_ + ".hodge_star", std::string("scheme high-order needs a constant ") + key +
                                                "; use collocation (the same star as variant sbp on orthogonal grids) or galerkin");
    };
    needs_constant(eps_, stars_.electric, "epsilon");
    needs_constant(mu_, stars_.magnetic, "mu");
    if (block.has("internal_energy")) {
        const Config u = block.child("internal_energy");
        if (!u.is_map() && !u.is_null()) throw ConfigError(u.path(), "expected a block");
        u.expect_keys({"heat_capacity", "reference_temperature"});
        thermal_ = true;
        heat_capacity_ = u.get<Real>("heat_capacity", 1.0);
        T0_ = u.get<Real>("reference_temperature", 1.0);
        if (!(heat_capacity_ > 0)) throw ConfigError(u.path() + ".heat_capacity", "must be positive");
        if (!(T0_ > 0)) throw ConfigError(u.path() + ".reference_temperature", "must be positive");
        heat_capacity_ = ctx_->scaled(heat_capacity_, Unit::value("s"));
        T0_ = ctx_->scaled(T0_, Unit::temperature());
    }
}

MaxwellHamiltonian::~MaxwellHamiltonian()
{
}

declib::MaterialPtr MaxwellHamiltonian::weight(const Coefficient& c, const declib::HodgeOptions& star) const
{
    if (!c.profile) return nullptr;
    const bool electric = &c == &eps_;
    if (!CellAverage::applies(*ctx_, star))
        return star.is_diagonal() ? material(c)
                                  : sampled_material(*ctx_, std::cref(*c.profile), electric ? InterfaceMean::Arithmetic : InterfaceMean::Harmonic);
    const CellAverage cells(*ctx_);
    return cells.material([cells, f = c.profile.get()](std::span<const Real> x, std::span<Real> v) { cells.layered(std::cref(*f), x, v); },
                          electric ? declib::FieldKind::OneForm : declib::FieldKind::NMinusOneForm);
}

std::vector<std::string> MaxwellHamiltonian::required_variables() const
{
    if (thermal_) return {"D", "B", "s"};
    return {"D", "B"};
}

std::vector<StateVariable> MaxwellHamiltonian::variables() const
{
    if (!thermal_) return {};
    StateVariable s{"s", declib::FormType{3, declib::Orientation::Twisted, declib::Bundle::scalar()}, Role::Active, "T",
                    ""};
    return {s};
}

MaxwellHamiltonian::Coefficient MaxwellHamiltonian::read_coefficient(const Config& block, const std::string& key, const Unit& unit) const
{
    Coefficient c;
    c.value = ctx_->scaled(c.value, unit);
    if (!block.has(key)) return c;
    const Config v = block.child(key);
    if (v.is_map()) {
        c.profile = make_coefficient_field(v, *ctx_, unit);
    } else {
        c.value = v.as<Real>();
        if (!(c.value > 0)) throw ConfigError(v.path(), "must be positive");
        c.value = ctx_->scaled(c.value, unit);
    }
    return c;
}

std::shared_ptr<const declib::Material> MaxwellHamiltonian::material(const Coefficient& c) const
{
    const auto& geom = ctx_->manifold().geometry_ptr();
    if (!c.profile) return declib::Material::constant(geom, c.value);
    const ScalarField* f = c.profile.get();
    return declib::Material::from_function(geom, [f](std::span<const Real> x, std::span<Real> v) { v[0] = (*f)(x); });
}

void MaxwellHamiltonian::bind(const VariableSet& vars)
{
    iD_ = vars.index("D");
    iB_ = vars.index("B");
    const declib::MaterialPtr eps = weight(eps_, stars_.electric), mu = weight(mu_, stars_.magnetic);
    if (stars_.electric.is_diagonal())
        starE_ = declib::HodgeStar::create(vars.space("D"), declib::HodgeScheme::Diagonal, (eps ? eps : material(eps_))->reciprocal());
    if (stars_.magnetic.is_diagonal()) {
        starH_ = declib::HodgeStar::create(vars.space("B"), declib::HodgeScheme::Diagonal, (mu ? mu : material(mu_))->reciprocal());
    } else {
        const Real factor = mu ? 1 : mu_.value;
        try {
            starH_ = (1 / factor) * declib::OpPtr(declib::HodgeStar::create(vars.space("B"), stars_.magnetic, mu ? mu->reciprocal() : nullptr));
        } catch (const declib::Error& e) {
            throw ConfigError(path_ + ".hodge_star", e.what());
        }
    }

    // E vanishes on the conducting walls. On the open faces the born-infeld bracket sets H.
    const std::vector<declib::BoundaryRegion> walls = ctx_->regions(BoundaryType::SlipWall);
    if (!walls.empty()) {
        try {
            projection_ = declib::boundary_projection(vars.dual_space("D"), walls);
        } catch (const declib::Error& e) {
            throw ConfigError(path_, "perfectly conducting walls need mesh.grid_mapping: straight-on-primal (" +
                                         std::string(e.what()) + ")");
        }
    }
    if (projection_) {
        // D (on the dual faces of the primal edges) and E (on the primal edges)
        // share their dof layout with the Yee mapping, so one mask zeroes both.
        const auto& sD = *vars.space("D");
        const auto& sE = *vars.dual_space("D");
        if (sD.global_size() != sE.global_size() || sD.local_size() != sE.local_size())
            throw ConfigError(path_, "perfectly conducting walls need D and E to share their layout (straight-on-primal)");
        declib::Form ones = vars.dual_space("D")->zeros();
        ones.fill(1);
        wall_mask_ = std::make_unique<declib::Form>(vars.dual_space("D")->zeros());
        projection_->apply(ones, *wall_mask_);
        declib::Form mD = vars.space("D")->zeros();
        PetscCallAbort(PETSC_COMM_WORLD, VecCopy(wall_mask_->global_vec(), mD.global_vec()));
        wall_mask_D_ = declib::diagonal(std::move(mD));
    }
    if (!stars_.electric.is_diagonal()) {
        const Real factor = eps ? 1 : eps_.value;
        const auto& sE = vars.dual_space("D");
        try {
            starE_ = (1 / factor) * constrained_star(vars.space("D"), sE, stars_.electric, eps, walls);
            star_J_ = declib::HodgeStar::create(sE, stars_.electric);
            star_D_ = eps ? declib::OpPtr(declib::HodgeStar::create(sE, stars_.electric, eps)) : factor * star_J_;
        } catch (const declib::Error& e) {
            throw ConfigError(path_ + ".hodge_star", e.what());
        }
    }
    if (!stars_.diagonal()) {
        curl_ = declib::ExteriorDerivative::create(vars.dual_space("D"));
        dual_curl_ = declib::ExteriorDerivative::create(starH_->range());
    }
    if (thermal_) {
        is_ = vars.index("s");
        const auto& space = vars.space("s");
        volume_ = std::make_unique<declib::Form>(
            space->from_function([](std::span<const Real>, std::span<Scalar> v) { v[0] = 1; }));
        abs_volume_ = std::make_unique<declib::Form>(declib::valuewise::abs(*volume_));
        inv_cV_ = std::make_unique<declib::Form>(declib::valuewise::divide(1.0 / heat_capacity_, *volume_));
    }

    // Fastest light speed 1 / sqrt(eps mu), bounded by the smallest coefficients.
    auto min_of = [this](const Coefficient& c, const std::shared_ptr<const declib::Material>& m) {
        if (!c.profile) return c.value;
        declib::Form cells = m->cell_values(ctx_->manifold());
        PetscReal v = 0;
        PetscCallAbort(PETSC_COMM_WORLD, VecMin(cells.global_vec(), nullptr, &v));
        return static_cast<Real>(v);
    };
    speed_ = 1.0 / std::sqrt(min_of(eps_, eps) * min_of(mu_, mu));
}

void MaxwellHamiltonian::constrain(declib::MultiForm& v, const std::vector<std::size_t>& vars) const
{
    if (!wall_mask_) return;
    for (const std::size_t i : vars)
        if (i == iD_) {
            Vec x = v[iD_].global_vec();
            PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseMult(x, wall_mask_->global_vec(), x));
        }
}

declib::Expr MaxwellHamiltonian::electric_field(const declib::Expr& D) const
{
    const declib::Expr E = (*starE_)(D);
    return projection_ ? (*projection_)(E) : E;
}

declib::HodgeOptions MaxwellHamiltonian::low_order_star() const
{
    declib::HodgeOptions star(ctx_->orthogonal() ? declib::HodgeScheme::Diagonal : declib::HodgeScheme::Galerkin);
    star.sparse_from.fill(declib::Complex::Primal);
    return star;
}

MaxwellHamiltonian::EdgeMass MaxwellHamiltonian::edge_mass(bool medium) const
{
    if (!medium) return edge_mass_of(nullptr, nullptr);
    const Real factor = eps_.profile ? 1 : eps_.value;
    EdgeMass m = edge_masses(weight(eps_, stars_.electric), weight(eps_, low_order_star()), factor);
    if (!m.mass) m.inverse = starE_;
    return m;
}

MaxwellHamiltonian::EdgeMass MaxwellHamiltonian::edge_mass_of(const declib::MaterialPtr& weight, const declib::MaterialPtr& low) const
{
    EdgeMass m = edge_masses(weight, low, 1);
    if (!m.mass) m.inverse = constrained_star(starE_->domain(), starE_->range(), stars_.electric, weight, ctx_->regions(BoundaryType::SlipWall));
    return m;
}

MaxwellHamiltonian::EdgeMass MaxwellHamiltonian::edge_masses(const declib::MaterialPtr& weight, const declib::MaterialPtr& low, Real factor) const
{
    const declib::SpacePtr &flux = starE_->domain(), &edges = starE_->range();
    const auto mass = [&](const declib::HodgeOptions& star, const declib::MaterialPtr& w) -> declib::OpPtr {
        if (star.is_diagonal()) {
            const auto inverse = declib::HodgeStar::create(flux, star, w ? w->reciprocal() : nullptr);
            declib::Form ones = flux->zeros();
            ones.fill(1);
            return declib::diagonal(declib::valuewise::divide(factor, declib::valuewise::abs((*inverse)(ones))));
        }
        declib::HodgeOptions o = star;
        o.collocation_variant = declib::CollocationVariant::Mass;
        o.galerkin_variant = declib::GalerkinVariant::Mass;
        return factor * mass_matrix_of(*declib::HodgeStar::create(edges, o, w));
    };
    EdgeMass m;
    m.low = mass(low_order_star(), low);
    if (stars_.electric.is_diagonal() || stars_.electric.sparse_from[1] == declib::Complex::Primal) m.mass = mass(stars_.electric, weight);
    return m;
}

MaxwellHamiltonian::FaceStar MaxwellHamiltonian::face_star(bool medium) const
{
    if (!medium) return face_star_of(nullptr, nullptr);
    const declib::HodgeOptions low = low_order_star();
    const declib::MaterialPtr mu = weight(mu_, low);
    return {starH_, (mu ? 1 : 1 / mu_.value) * declib::OpPtr(declib::HodgeStar::create(starH_->domain(), low, mu ? mu->reciprocal() : nullptr))};
}

MaxwellHamiltonian::FaceStar MaxwellHamiltonian::face_star_of(const declib::MaterialPtr& weight, const declib::MaterialPtr& low) const
{
    const auto star = [&](const declib::HodgeOptions& o, const declib::MaterialPtr& w) { return declib::OpPtr(declib::HodgeStar::create(starH_->domain(), o, w)); };
    return {star(stars_.magnetic, weight), star(low_order_star(), low)};
}

std::optional<declib::ScalarExpr> MaxwellHamiltonian::expression(const StateExprs& x) const
{
    namespace vw = declib::valuewise;
    const declib::Expr& D = x.at(iD_);
    const declib::Expr& B = x.at(iB_);
    declib::ScalarExpr H = 0.5 * declib::pair(D, electric_field(D)) + 0.5 * declib::pair(B, (*starH_)(B));
    if (thermal_) {
        // U = c T0 sum_i |V_i| exp(s_i / (c V_i)), one fused value-wise chain.
        const declib::Expr u = vw::multiply(declib::Expr::constant(abs_volume_->copy(), "|V|"), exp_s(x));
        H = H + (heat_capacity_ * T0_) * declib::sum_of(u);
    }
    return H;
}

std::vector<declib::Expr> MaxwellHamiltonian::constraint_expression(const StateExprs& v,
                                                                    const std::vector<std::size_t>& vars) const
{
    if (!wall_mask_D_) return {};
    StateExprs out = v;
    for (const std::size_t i : vars)
        if (i == iD_) out[i] = (*wall_mask_D_)(v[i]);
    return out;
}

int MaxwellHamiltonian::polynomial_degree_in(const std::vector<std::size_t>& group) const
{
    return std::all_of(group.begin(), group.end(), [this](std::size_t i) { return i == iD_ || i == iB_; }) ? 2 : polynomial_degree();
}

bool MaxwellHamiltonian::separable(const std::vector<std::size_t>& group) const
{
    return group.size() == 1 && (group[0] == iD_ || group[0] == iB_);
}

Real MaxwellHamiltonian::max_wavespeed(const State&) const
{
    if (!curl_) return speed_;
    if (grid_speed_ == 0) grid_speed_ = largest_frequency() * ctx_->min_spacing() / (2 * std::sqrt(3.0));
    return grid_speed_;
}

Real MaxwellHamiltonian::largest_frequency() const
{
    // w^2 = max <B', star_mu^-1 B'> / <D, E>, with B' = -d E. The start is a fixed rough field, the same on any number of
    // ranks and in any units; the quotient rises to its limit from below.
    const Real k = 1e4 / ctx_->scaled(1, Unit::length());
    declib::Form D = starE_->domain()->from_vector_field(
        [k](std::span<const Real> x, std::span<Scalar> v) {
            for (int a = 0; a < 3; ++a) v[a] = std::sin(k * (x[0] * (a + 1) + 1.7 * x[1] + 2.9 * x[2]) + a);
        },
        declib::FieldKind::NMinusOneForm);
    const auto pair_D = declib::TopologicalPairing::create(starE_->domain());
    const auto mask = [this](declib::Form& f) {
        if (wall_mask_) PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseMult(f.global_vec(), f.global_vec(), wall_mask_->global_vec()));
    };
    mask(D);
    Real w2 = 0;
    for (int i = 0; i < 200; ++i) {
        D.scale(1 / D.norm2());
        declib::Form E = (*starE_)(D);
        if (projection_) E = (*projection_)(E);
        declib::Form next = (*dual_curl_)((*starH_)((*curl_)(E)));
        mask(next);
        const Real last = w2;
        w2 = std::abs(PetscRealPart((*pair_D)(next, E)) / PetscRealPart((*pair_D)(D, E)));
        if (i >= 20 && w2 - last < 2e-4 * w2) break;
        D = std::move(next);
    }
    return 1.01 * std::sqrt(w2);
}

void MaxwellHamiltonian::weighted_flux(const declib::OpPtr& star, const declib::Form& E, declib::Form& out) const
{
    declib::Form inside = E.copy();
    if (projection_) projection_->apply(E, inside);
    out.fill(0).axpy(1, (*star)(inside));
    if (wall_mask_) PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseMult(out.global_vec(), out.global_vec(), wall_mask_->global_vec()));
}

bool MaxwellHamiltonian::discretize_source(std::size_t var, const InitialCondition::VectorFunction& f, declib::Form& out) const
{
    if (var != iD_ || stars_.electric.is_diagonal()) return false;
    weighted_flux(star_J_, star_J_->domain()->from_vector_field(f, declib::FieldKind::OneForm), out);
    return true;
}

void MaxwellHamiltonian::statistics(const State& x, StatsRow& row) const
{
    // Scalar nodes of the state: the parts of the energy, and the extreme temperatures.
    row.add("electric_energy", stats_(x, "electric energy", [this](const StateExprs& v) {
        return 0.5 * declib::pair(v[iD_], electric_field(v[iD_]));
    }), Unit::energy());
    if (momentum_)
        // P . a = int D x B . a = <D, i_a B>, for the constant fields a.
        for (std::size_t a = 0; a < 3; ++a)
            row.add(std::string("momentum_") + "xyz"[a], stats_(x, std::string("momentum ") + "xyz"[a], [this, a](const StateExprs& v) {
                const auto contract = declib::InteriorProduct::create(starE_->domain(), starH_->domain(), declib::ExtrusionScheme::centered());
                declib::Form along = starE_->domain()->from_vector_field([a](std::span<const Real>, std::span<Scalar> u) {
                    std::fill(u.begin(), u.end(), 0);
                    u[a] = 1;
                }, declib::FieldKind::NMinusOneForm);
                return declib::pair(v[iD_], (*contract)(declib::Expr::constant(std::move(along), "a"), v[iB_]));
            }), Unit::energy() * Unit::time() / Unit::length());
    row.add("magnetic_energy", stats_(x, "magnetic energy", [this](const StateExprs& v) {
        return 0.5 * declib::pair(v[iB_], (*starH_)(v[iB_]));
    }), Unit::energy());
    if (thermal_) {
        row.add("internal_energy", stats_(x, "internal energy", [this](const StateExprs& v) {
            return (heat_capacity_ * T0_) * declib::sum_of(declib::valuewise::multiply(
                                                declib::Expr::constant(abs_volume_->copy(), "|V|"), exp_s(v)));
        }), Unit::energy());
        row.add("min_T", stats_(x, "min T", [this](const StateExprs& v) { return T0_ * declib::min_of(exp_s(v)); }),
                Unit::temperature());
        row.add("max_T", stats_(x, "max T", [this](const StateExprs& v) { return T0_ * declib::max_of(exp_s(v)); }),
                Unit::temperature());
    }
}

declib::Expr MaxwellHamiltonian::exp_s(const StateExprs& x) const
{
    // T / T0 = exp(s_i / (c V_i)) per dual cell.
    return declib::valuewise::exp(
        declib::valuewise::multiply(declib::Expr::constant(inv_cV_->copy(), "1/(cV)"), x.at(is_)));
}

declib::Form MaxwellHamiltonian::temperatures(const declib::Form& s) const
{
    if (!thermal_) throw Error("maxwell: no internal energy, no temperature");
    declib::Form T = declib::valuewise::exp(declib::valuewise::multiply(*inv_cV_, s));
    T.scale(T0_);
    return T;
}

declib::Form MaxwellHamiltonian::entropies(const declib::Form& T) const
{
    if (!thermal_) throw Error("maxwell: no internal energy, no temperature");
    const declib::Form log = declib::valuewise::log((1 / T0_) * T);
    declib::Form s = inv_cV_->space().zeros();
    PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseDivide(s.global_vec(), log.global_vec(), inv_cV_->global_vec()));
    return s;
}

declib::Form MaxwellHamiltonian::heat_capacities() const
{
    if (!thermal_) throw Error("maxwell: no internal energy, no heat capacity");
    declib::Form c = abs_volume_->copy();
    c.scale(heat_capacity_);
    return c;
}

declib::Expr MaxwellHamiltonian::heated(const StateExprs& x, const declib::Expr& heat) const
{
    namespace vw = declib::valuewise;
    using declib::Expr;
    if (!thermal_) throw Error("maxwell: no internal energy to heat");
    const Expr energy = vw::multiply((heat_capacity_ * T0_) * Expr::constant(abs_volume_->copy(), "|V|"), exp_s(x));
    declib::Form one = volume_->space().zeros();
    one.fill(1);
    return x.at(is_) + heat_capacity_ * vw::multiply(Expr::constant(volume_->copy(), "V"),
                                                     vw::log(Expr::constant(std::move(one), "1") + vw::divide(heat, energy)));
}

void MaxwellHamiltonian::field_errors(const InitialCondition& ic, Real t, const State& x, StatsRow& row) const
{
    if (ctx_->grid_mapping_name() != "straight-on-primal") return;
    InitialCondition::VectorFunction e, h;
    if (!ic.vector_field("E", t, e) || !ic.vector_field("H", t, h)) return;
    const auto& edges = starE_->range();
    const auto& faces = starH_->domain();
    if (!norm_E_) {
        const declib::HodgeOptions whitney(declib::HodgeScheme::Galerkin);
        norm_E_ = mass_matrix(edges, whitney, material(eps_));
        norm_B_ = mass_matrix(faces, whitney, material(mu_)->reciprocal());
        edges_ = std::make_unique<FormMeasures>(edges);
    }
    const auto square = [](const declib::OpPtr& M, const declib::Form& f) {
        const declib::Form Mf = (*M)(f);
        Scalar d = 0;
        PetscCallAbort(PETSC_COMM_WORLD, VecDot(Mf.global_vec(), f.global_vec(), &d));
        return PetscRealPart(d);
    };
    declib::Form E = edges->from_vector_field(e, declib::FieldKind::OneForm);
    const Coefficient& mu = mu_;
    declib::Form B = faces->from_vector_field(
        [&h, &mu](std::span<const Real> p, std::span<Scalar> v) {
            h(p, v);
            const Real w = mu(p);
            for (auto& vi : v) vi *= w;
        },
        declib::FieldKind::NMinusOneForm);
    const Real E2 = square(norm_E_, E), B2 = square(norm_B_, B);
    declib::Form Eh = (*starE_)(x[iD_]);
    if (projection_) Eh = (*projection_)(Eh);
    E.scale(-1).axpy(1, Eh);
    B.scale(-1).axpy(1, x[iB_]);
    const Real dE2 = square(norm_E_, E), dB2 = square(norm_B_, B), exact2 = E2 + B2;
    const auto add = [&row, exact2](const char* name, Real d2) {
        // No error yet in a run from rest.
        row.add(name, d2 > 0 ? std::sqrt(d2 / exact2) : 0, Unit::one());
    };
    add("error_fields", dE2 + dB2);
    add("error_fields_E", dE2);
    add("error_fields_B", dB2);
    row.add("error_linf_E", edges_->linf(E), Unit::value("E"));
}

bool MaxwellHamiltonian::discretize(std::size_t var, const InitialCondition& ic, Real t, declib::Form& out) const
{
    if (thermal_ && var == is_) {
        if (t > 0) return false;
        // s = c V ln(T / T0) with the T of the vertex, the value that exp(s / c V) gives back; T0 without an initial T.
        const ScalarField* T = ic.scalar("T");
        if (!T) {
            out.fill(0);
            return true;
        }
        const Real T0 = T0_;
        const auto vertices = ctx_->space(declib::FormType{0, declib::Orientation::Straight, declib::Bundle::scalar()});
        const declib::Form g = vertices->from_function([T, T0](std::span<const Real> x, std::span<Scalar> v) {
            const Real Tx = (*T)(x);
            if (!(Tx > 0)) throw ConfigError("initial-conditions", "the initial temperature T must be positive");
            v[0] = std::log(Tx / T0);
        });
        PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseDivide(out.global_vec(), g.global_vec(), inv_cV_->global_vec()));
        return true;
    }
    if (var != iD_ && var != iB_) return false;
    const bool electric_field = var == iD_;
    // Most exact solutions are for uniform media: in an inhomogeneous one they only start the run.
    if (t > 0 && (eps_.profile || mu_.profile) && !ic.exact_in_medium()) return false;
    if (electric_field) {
        // An electrostatic potential phi: E = -d phi on the primal edges (exactly curl-free), D = star_eps E.
        InitialCondition::ScalarFunction phi;
        if (ic.scalar_at("phi", t, phi)) {
            auto vertices = ctx_->space(declib::FormType{0, declib::Orientation::Straight, declib::Bundle::scalar()});
            declib::Form p = vertices->from_function([&phi](std::span<const Real> x, std::span<Scalar> v) { v[0] = phi(x); });
            auto d0 = declib::ExteriorDerivative::create(vertices);
            declib::Form E = d0->range()->zeros();
            d0->apply(p, E);
            E.scale(-1);
            if (star_D_) {
                weighted_flux(star_D_, E, out);
                return true;
            }
            auto star = declib::HodgeStar::create(d0->range(), declib::HodgeScheme::Diagonal, material(eps_));
            declib::Form D = star->range()->zeros();
            star->apply(E, D);
            if (D.space().global_size() != out.space().global_size() || D.space().local_size() != out.space().local_size())
                throw ConfigError("initial-conditions", "an electrostatic potential needs mesh.grid_mapping: straight-on-primal");
            PetscCallAbort(PETSC_COMM_WORLD, VecCopy(D.global_vec(), out.global_vec()));
            return true;
        }
    }
    InitialCondition::VectorFunction f;
    if (!ic.vector_field(electric_field ? "E" : "H", t, f)) {
        if (t > 0) return false;
        throw ConfigError("initial-conditions",
                          std::string("maxwell needs the field '") + (electric_field ? "E" : "H") +
                              "' from the initial condition");
    }
    if (electric_field && star_D_) {
        // The D whose discrete field is the edge integrals of E.
        weighted_flux(star_D_, star_D_->domain()->from_vector_field(f, declib::FieldKind::OneForm, {ic.quadrature_order()}), out);
        return true;
    }
    const Coefficient& c = electric_field ? eps_ : mu_;
    if (c.profile && (electric_field || stars_.magnetic.is_diagonal())) {
        // In a varying medium D = star_eps E and B = star_mu H with the intensity taken as line integrals on
        // the (primal or dual) edges: then E = star_eps^-1 D returns exactly those integrals. The flux
        // integral of eps E over a face that straddles a jump in eps would sample eps at the jump and
        // spoil the convergence near material interfaces (an O(1) error in one row of cells).
        const auto& star = electric_field ? starE_ : starH_;
        declib::Form w = star->range()->from_vector_field(f, declib::FieldKind::OneForm, {ic.quadrature_order()});
        auto forward = declib::HodgeStar::create(star->range(), declib::HodgeScheme::Diagonal, weight(c, declib::HodgeOptions(declib::HodgeScheme::Diagonal)));
        forward->apply(w, out);
        return true;
    }
    declib::Form g = out.space().from_vector_field(
        [&f, &c](std::span<const Real> x, std::span<Scalar> v) {
            f(x, v);
            const Real w = c(x);
            for (auto& vi : v) vi *= w;
        },
        declib::FieldKind::NMinusOneForm, {ic.quadrature_order()});
    out.fill(0).axpy(1, g);
    return true;
}

} // namespace gemina
