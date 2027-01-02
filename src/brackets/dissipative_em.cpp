#include "gemina/brackets/dissipative_em.hpp"

#include <algorithm>
#include <cmath>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/constrained_star.hpp"
#include "gemina/discrete/hodge_options.hpp"
#include "gemina/discrete/sampled_material.hpp"
#include "gemina/functionals/electric_step.hpp"
#include "gemina/functionals/heat_step.hpp"
#include "gemina/functionals/implicit_field.hpp"
#include "gemina/functionals/maxwell.hpp"
#include "gemina/ic/scaled_fields.hpp"
#include "gemina/system/functional.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("dissipative-em: PETSc error");
}

/// |diag(star)|: the star of a diagonal scheme with the weight @p material (null: 1) applied to ones, made positive.
std::unique_ptr<declib::Form> star_weights(const declib::SpacePtr& space, declib::MaterialPtr material = nullptr)
{
    auto star = declib::HodgeStar::create(space, declib::HodgeScheme::Diagonal, std::move(material));
    declib::Form ones = space->zeros();
    ones.fill(1);
    declib::Form d = star->range()->zeros();
    star->apply(ones, d);
    auto w = std::make_unique<declib::Form>(space->zeros());
    check(VecCopy(d.global_vec(), w->global_vec()));
    check(VecAbs(w->global_vec()));
    return w;
}

} // namespace

struct DissipativeEM::Ops {
    declib::SpacePtr S0, S1, S2; // straight 0-, 1-, 2-forms on the primal complex
    declib::SpacePtr T1, T2;     // twisted 1- and 2-forms on the dual complex (H and D)
    declib::OpPtr d0, d1, dt1;   // S0 -> S1, S1 -> S2, T1 -> T2
    std::shared_ptr<const declib::Wedge> w01, w02;
    Vec sign_s = nullptr, sign_D = nullptr, sign_B = nullptr;
    // Graph operators: transposes of the wedges in their left argument, layout identities
    // (dual faces <-> primal edges, dual edges -> primal faces, primal vertices -> dual cells)
    // and the pairing signs as diagonal operators on the state spaces.
    declib::BilinearPtr w01T, w02T;
    declib::OpPtr T2_to_S1, S1_to_T2, T1_to_S2, S0_to_s, s_to_S0, sigma_s, sigma_D, sigma_B;
    // Diagonal stars: |star| on the edges, on the faces and, in the edge layout, on the dual faces.
    std::unique_ptr<declib::Form> star1, starQ, star2, starE; // starQ: with the weight of heat conduction
    // The same for Ohmic conduction, where the conductivity is a weight inside the star if it varies in space (else the star
    // of the edges again). energy_massJ is that matrix of the energy's star, for advance_electric(),
    // built by energy_mass().
    std::unique_ptr<declib::Form> starJ;
    declib::OpPtr massJ, energy_massJ;
    std::shared_ptr<const declib::WeightedMass> vertexJ;
    // Other stars: their mass matrices on the edges and faces, and on the dual faces, in the edge layout, the
    // inverse of the edges' matrix with the wall edges left out, between the signs of the pairing.
    declib::OpPtr mass1, massQ, mass2, massE;
    // `temperature: vertices`: the mass matrices of the edges and faces with a weight at every vertex.
    std::shared_ptr<const declib::WeightedMass> vertex1, vertexQ, vertex2;
    std::unique_ptr<declib::Form> wall; // 0 on wall edges, 1 elsewhere
    std::unique_ptr<declib::Form> ones1, ones2;
    std::unique_ptr<declib::Form> dS; // the gradient of the total entropy (the pairing signs of s), for statistics
    declib::OpPtr hall;      // K of the Hall current, zero on the edges of the walls, or null
    declib::OpPtr stiffness; // `heat_form: potential`: d0^T M d0 with M the mass matrix of the edges
    declib::OpPtr fieldE;    // `temperature: vertices`: a form of the dual faces, in the edge layout -> the E that has it as its D
    std::shared_ptr<const declib::WeightedMass> vertexE; // the edges' matrix that fieldE inverts
    bool heat = false, ohmic = false, magnetic = false, polarization = false;

    ~Ops()
    {
        if (sign_s) VecDestroy(&sign_s);
        if (sign_D) VecDestroy(&sign_D);
        if (sign_B) VecDestroy(&sign_B);
    }
};

struct DissipativeEM::Step {
    std::unique_ptr<ElectricStep> field;
    declib::ComposedPtr graph; // the state, h a and the coefficients of field -> D, and s or the heat of the vertices
    // advance_magnetic(): the solve for E* at the step h, dH(B) off the walls, and E*, B -> the heat of the vertices over h.
    std::unique_ptr<ImplicitField> relaxation;
    Real h = 0;
    declib::OpPtr back;
    declib::ComposedPtr heat;
    std::unique_ptr<HeatStep> conduction;
    declib::ComposedPtr heated; // the state and a heat -> s
};

DissipativeEM::DissipativeEM(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys(
        {"type", "coefficients", "heat_conduction", "thermoelectric", "conductivity", "hall_conductivity", "magnetization_relaxation",
         "polarization_relaxation", "hodge_star", "heat_law", "heat_form", "temperature", "heat_walls"});
    if (ctx_->dim() != 3)
        throw ConfigError(block.path(), "dissipative-em needs dim 3, the mesh has dim " + std::to_string(ctx_->dim()));
    const auto form = block.get<std::string>("coefficients", "hat");
    if (form == "hat") ottinger_ = false;
    else if (form == "ottinger") ottinger_ = true;
    else throw ConfigError(block.child("coefficients").path(), "unknown coefficients '" + form + "' (known: hat, ottinger)");
    const auto law = block.get<std::string>("heat_law", "coefficients");
    if (law != "coefficients" && law != "fourier")
        throw ConfigError(block.child("heat_law").path(), "unknown heat_law '" + law + "' (known: coefficients, fourier)");
    fourier_ = law == "fourier";
    const auto heat_form = block.get<std::string>("heat_form", "weighted");
    if (heat_form != "weighted" && heat_form != "potential")
        throw ConfigError(block.child("heat_form").path(), "unknown heat_form '" + heat_form + "' (known: weighted, potential)");
    potential_ = heat_form == "potential";
    const auto place = block.get<std::string>("temperature", "edges");
    if (place != "edges" && place != "vertices")
        throw ConfigError(block.child("temperature").path(), "unknown temperature '" + place + "' (known: edges, vertices)");
    vertices_ = place == "vertices";
    // Each coefficient is a flux over its force: J / E, J / grad T, (entropy flux) / grad T, H / curl E, E / curl H.
    // Ottinger's are over a power of the temperature more.
    const Unit L = Unit::length(), J = Unit::value("D") / Unit::time(), E = Unit::value("E"), H = Unit::value("H");
    const Unit entropy_flux = Unit::value("s") * L / Unit::time();
    const Unit T = Unit::temperature(), T1 = ottinger_ ? T : Unit::one(), T2 = T1 * T1;
    heat_ = TransportCoefficient::read(block, "heat_conduction", *ctx_, entropy_flux * L / T * (fourier_ ? T : T1 * T2));
    sigma_ = TransportCoefficient::read(block, "conductivity", *ctx_, J / E * T1);
    hall_ = HallConductivity::read(block, "hall_conductivity", *ctx_, J / E);
    if (!hall_.zero() && ottinger_) throw ConfigError(block.path() + ".hall_conductivity", "needs coefficients: hat");
    magnetization_ = TransportCoefficient::read(block, "magnetization_relaxation", *ctx_, H * L / E * T1);
    polarization_ = TransportCoefficient::read(block, "polarization_relaxation", *ctx_, E * L / H * T1);
    Cqq_ = heat_.value();
    Cjj_ = sigma_.value();
    CHH_ = magnetization_.value();
    CEE_ = polarization_.value();
    Cqj_ = block.get<Real>("thermoelectric", 0.0);
    if (!std::isfinite(Cqj_)) throw ConfigError(block.path() + ".thermoelectric", "must be finite");
    if (fourier_ && Cqj_ != 0)
        throw ConfigError(block.path() + ".thermoelectric", "does not apply with heat_law: fourier");
    if (potential_ && Cqj_ != 0)
        throw ConfigError(block.path() + ".thermoelectric", "does not apply with heat_form: potential");
    Cqj_ = ctx_->scaled(Cqj_, J * L / T * T2);
    if (Cqj_ != 0 && !(heat_.uniform() && sigma_.uniform()))
        throw ConfigError(block.path() + ".thermoelectric", "needs a constant conductivity and heat_conduction, as numbers");
    if (Cqj_ * Cqj_ > Cqq_ * Cjj_)
        throw ConfigError(block.path() + ".thermoelectric",
                          "needs thermoelectric^2 <= heat_conduction * conductivity (a positive semidefinite "
                          "coefficient matrix)");
    if (block.has("heat_walls")) {
        if (!(Cqq_ > 0)) throw ConfigError(block.path() + ".heat_walls", "needs heat_conduction");
        heat_walls_ = std::make_unique<HeatWalls>(ctx_, block.child("heat_walls"));
    }
    if (block.has("hodge_star")) stars_ = read_maxwell_stars(block.child("hodge_star"), *ctx_);
}

DissipativeEM::~DissipativeEM() = default;

std::vector<StateVariable> DissipativeEM::variables() const
{
    if (!heat_walls_) return {};
    return {{"Q_w", declib::FormType{3, declib::Orientation::Twisted, declib::Bundle::scalar()}, Role::Diagnostic, "", ""}};
}

void DissipativeEM::adjust_initial_state(State& x) const
{
    if (!heat_walls_ || !heat_walls_->fixed()) return;
    namespace vw = declib::valuewise;
    const auto& maxwell = dynamic_cast<const MaxwellHamiltonian&>(*H_);
    const declib::Form here = (*ops_->S0_to_s)(heat_walls_->free()), held = maxwell.entropies((*ops_->S0_to_s)(heat_walls_->temperature()));
    declib::Form one = here.copy();
    one.fill(1);
    check(VecCopy((vw::multiply(here, x[is_]) + vw::multiply(one - here, held)).global_vec(), x[is_].global_vec()));
}

std::vector<declib::Expr> DissipativeEM::boundary_expression(const StateExprs& x, const GradientExprs& dH, const StateExprs& tendency) const
{
    namespace vw = declib::valuewise;
    using declib::Expr;
    if (!heat_walls_ || !dH.at(is_)) return {};
    const auto& o = *ops_;
    const Expr& T = dH[is_];
    Expr in = Expr::constant(heat_walls_->load().copy(), "heat load") - vw::multiply(Expr::constant(heat_walls_->exchange().copy(), "heat transfer"), T);
    StateExprs out(x.size());
    out[is_] = (*o.sigma_s)((*o.S0_to_s)(vw::divide(in, T)));
    if (heat_walls_->fixed() && tendency.at(is_)) {
        declib::Form held = heat_walls_->free().copy();
        held.fill(1);
        const Expr back = vw::multiply(Expr::constant(held - heat_walls_->free(), "held"), (*o.s_to_S0)((*o.sigma_s)(tendency[is_])));
        out[is_] = out[is_] - (*o.sigma_s)((*o.S0_to_s)(back));
        in = in - vw::multiply(T, back);
    }
    out[iQ_] = (*o.S0_to_s)(in);
    return out;
}

void DissipativeEM::bind(const VariableSet& vars, const Hamiltonian& H)
{
    for (const char* v : {"D", "B", "s"})
        if (!vars.contains(v))
            throw ConfigError(path_, std::string("dissipative-em needs the variable '") + v +
                                         "' (the born-infeld bracket and a maxwell Hamiltonian with internal_energy)");
    iD_ = vars.index("D");
    iB_ = vars.index("B");
    is_ = vars.index("s");
    H_ = &H;
    const auto& ts = vars[is_].type;
    if (!(ts.degree == 3 && ts.orientation == declib::Orientation::Twisted))
        throw ConfigError(path_, "dissipative-em needs s to be a twisted 3-form");

    ops_ = std::make_unique<Ops>();
    auto& o = *ops_;
    o.S0 = vars.dual_space("s");
    o.S1 = vars.dual_space("D");
    o.S2 = vars.space("B");
    if (o.S0->type().orientation != declib::Orientation::Straight || o.S0->type().degree != 0 ||
        o.S1->type().degree != 1 || o.S2->type().degree != 2)
        throw ConfigError(path_, "dissipative-em: unexpected form types of s, D and B");
    try {
        o.w01 = declib::Wedge::create(o.S0, o.S1, declib::CupProduct::create(declib::CupProduct::Variant::Symmetrized));
        o.w02 = declib::Wedge::create(o.S0, o.S2, declib::CupProduct::create(declib::CupProduct::Variant::Symmetrized));
    } catch (const declib::Error& e) {
        throw ConfigError(path_, std::string("dissipative-em needs mesh.grid_mapping: straight-on-primal (") + e.what() +
                                     ")");
    }
    if (heat_walls_) {
        if (!dynamic_cast<const MaxwellHamiltonian*>(&H)) throw ConfigError(path_ + ".heat_walls", "needs the maxwell Hamiltonian");
        iQ_ = vars.index("Q_w");
        heat_walls_->bind(o.S0);
    }
    o.d0 = declib::ExteriorDerivative::create(o.S0);
    o.d1 = declib::ExteriorDerivative::create(o.S1);
    o.T1 = vars.dual_space("B");
    o.T2 = vars.space("D");
    o.dt1 = declib::ExteriorDerivative::create(o.T1);
    o.sign_s = declib::TopologicalPairing::signs(*vars.space("s"));
    o.sign_D = declib::TopologicalPairing::signs(*vars.space("D"));
    o.sign_B = declib::TopologicalPairing::signs(*vars.space("B"));
    // Polarization relaxation identifies each dual face with its primal edge (the Yee layout).
    if (o.T2->global_size() != o.S1->global_size() || o.T2->local_size() != o.S1->local_size())
        throw ConfigError(path_, "dissipative-em needs the dual faces and primal edges to share their layout "
                                 "(mesh.grid_mapping: straight-on-primal)");
    auto make = [](const declib::SpacePtr& s) { return std::make_unique<declib::Form>(s->zeros()); };
    o.ones1 = make(o.S1);
    o.ones1->fill(1);
    o.ones2 = make(o.S2);
    o.ones2->fill(1);
    o.wall = make(o.S1);
    o.wall->fill(1);
    const auto& walls = walls_ = ctx_->regions(BoundaryType::SlipWall);
    if (!walls.empty()) declib::boundary_projection(o.S1, walls)->apply(*o.ones1, *o.wall);

    // The stars: the block's, else the energy's.
    const auto* maxwell = dynamic_cast<const MaxwellHamiltonian*>(&H);
    const MaxwellStars stars = stars_ ? *stars_ : maxwell ? maxwell->stars() : MaxwellStars();
    step_.reset();
    variables_ = vars.size();
    spaces_.clear();
    for (std::size_t i = 0; i < vars.size(); ++i) spaces_.push_back(vars.space(vars[i].name));
    // The conductivity as a weight inside the star, or null.
    try {
        const declib::MaterialPtr sigma = conductivity_weight(stars.electric), heat = heat_weight(stars.electric),
                                  magnetization = magnetization_.weight(*ctx_, declib::FieldKind::NMinusOneForm),
                                  resistance = polarization_.weight(*ctx_, declib::FieldKind::OneForm, true); // 1 / C_EE
        if (stars.electric.is_diagonal()) {
            o.star1 = star_weights(o.S1);
            o.starJ = star_weights(o.S1, sigma);
            o.starQ = star_weights(o.S1, heat);
            o.starE = std::make_unique<declib::Form>(declib::valuewise::divide(1, *star_weights(o.S1, resistance)));
        } else {
            declib::HodgeOptions primal = stars.electric;
            primal.sparse_from.fill(declib::Complex::Primal);
            if (!vertices_) {
                o.mass1 = mass_matrix(o.S1, primal);
                o.massJ = sigma ? mass_matrix(o.S1, primal, sigma) : o.mass1;
                o.massQ = heat ? mass_matrix(o.S1, primal, heat) : o.mass1;
            }
            if (CEE_ > 0 && !vertices_) {
                // f^T W f = <f, star f> for the dual faces' form f: constrained_star() after the signs of the pairing.
                declib::Form signs = o.S1->zeros();
                check(VecCopy(o.sign_D, signs.global_vec()));
                o.massE = declib::diagonal(std::move(signs)) * constrained_star(o.T2, o.S1, stars.electric, resistance, walls) *
                          declib::layout_identity(o.S1, o.T2);
            }
        }
        if (!hall_.zero()) {
            o.hall = hall_.matrix(*ctx_, o.S1, stars.electric);
            if (!walls.empty()) {
                const declib::OpPtr inside = declib::diagonal(o.wall->copy());
                o.hall = inside * o.hall * inside;
            }
        }
        if (stars.magnetic.is_diagonal()) o.star2 = star_weights(o.S2, magnetization);
        else if (!vertices_) o.mass2 = mass_matrix(o.S2, stars.magnetic, magnetization);
        if (vertices_) {
            // On a mesh that is not orthogonal the energy's collocation star enters with the `split` metric stencil, a sum of
            // squares on every mesh; its `averaged` stencil is one only where the mesh is little skewed.
            const bool skewed = !ctx_->orthogonal();
            const auto weights = [&](declib::HodgeOptions star) {
                if (!stars_ && skewed && star.scheme == declib::HodgeScheme::Collocation) star.metric_stencil = declib::MetricStencil::Split;
                return star;
            };
            if ((Cqq_ > 0 && !heat) || (Cjj_ > 0 && !sigma)) o.vertex1 = declib::WeightedMass::create(o.S1, weights(stars.electric));
            if (Cjj_ > 0) o.vertexJ = sigma ? declib::WeightedMass::create(o.S1, weights(stars.electric), sigma) : o.vertex1;
            if (Cqq_ > 0) o.vertexQ = heat ? declib::WeightedMass::create(o.S1, weights(stars.electric), heat) : o.vertex1;
            if (CHH_ > 0) o.vertex2 = declib::WeightedMass::create(o.S2, weights(stars.magnetic), magnetization);
            if (CEE_ > 0) {
                // The same matrix on both sides, so that the temperatures cancel in the field equations.
                declib::HodgeOptions primal = weights(stars.electric);
                primal.sparse_from.fill(declib::Complex::Primal);
                o.vertexE = o.vertex1 && !resistance ? o.vertex1 : declib::WeightedMass::create(o.S1, weights(stars.electric), resistance);
                o.fieldE = constrained_star(o.T2, o.S1, primal, resistance, walls) * declib::layout_identity(o.S1, o.T2);
            }
        }
        if (Cqq_ > 0 && potential_) o.stiffness = declib::transpose(o.d0) * heat_mass().first * o.d0;
    } catch (const declib::Error& e) {
        throw ConfigError(path_ + (stars_ ? ".hodge_star" : ""), e.what());
    }

    o.dS = make(o.S0);
    check(VecCopy(o.sign_s, o.dS->global_vec()));
    o.w01T = declib::transpose_left(o.w01);
    o.w02T = declib::transpose_left(o.w02);
    o.T2_to_S1 = declib::layout_identity(o.T2, o.S1);
    o.S1_to_T2 = declib::layout_identity(o.S1, o.T2);
    o.T1_to_S2 = declib::layout_identity(o.T1, vars.space("B"));
    o.S0_to_s = declib::layout_identity(o.S0, vars.space("s"));
    o.s_to_S0 = declib::layout_identity(vars.space("s"), o.S0);
    auto signs = [](const declib::SpacePtr& space, Vec sign) {
        declib::Form f = space->zeros();
        check(VecCopy(sign, f.global_vec()));
        return declib::diagonal(std::move(f));
    };
    o.sigma_s = signs(vars.space("s"), o.sign_s);
    o.sigma_D = signs(vars.space("D"), o.sign_D);
    o.sigma_B = signs(vars.space("B"), o.sign_B);
    o.heat = Cqq_ > 0;
    o.ohmic = Cjj_ > 0;
    o.magnetic = CHH_ > 0;
    o.polarization = CEE_ > 0;
}

void DissipativeEM::vertex_terms(const declib::Expr& T, const declib::Expr& E, const declib::Expr& dHc, const declib::Expr& as, const declib::Expr& aD,
                                 const declib::Expr& daB, std::vector<declib::Expr>& rs, std::vector<declib::Expr>& rD, declib::Expr& yE) const
{
    namespace vw = declib::valuewise;
    using declib::Expr;
    const auto& o = *ops_;
    const Expr At = vw::abs(T);
    // C T^-p, for the weights C / T^p of the forces at a vertex.
    const auto over = [&](Real C, int p) {
        if (p == 0) {
            declib::Form c = o.S0->zeros();
            c.fill(C);
            return Expr::constant(std::move(c), "C");
        }
        Expr t = p > 0 ? At : vw::divide(1, At);
        for (int i = 1; i < std::abs(p); ++i) t = vw::multiply(t, p > 0 ? At : vw::divide(1, At));
        return vw::divide(C, t);
    };
    // The force of a process at vertex v is a_s F - T G, with a force field F and a derivative G of the gradient (or none).
    struct Force {
        Expr F, G;
    };
    // Adds the terms of the weight C / T^p between the forces a (the tested one) and b to r_s, and to the flux of a.
    const auto couple = [&](const declib::WeightedMass& M, const Force& a, const Force& b, Real C, int p, std::vector<Expr>& flux) {
        const auto density = declib::transpose_left(std::static_pointer_cast<const declib::BilinearOperator>(M.shared_from_this()));
        // C / T^p a_s, C / T^(p-1) a_s and C / T^(p-2): with C / T the middle one is C a_s, whatever T.
        const Expr first = p == 1 ? C * as : vw::multiply(over(C, p - 1), as);
        rs.push_back(vw::multiply(vw::multiply(over(C, p), as), (*density)(a.F, b.F)));
        flux.push_back(M(first, b.F));
        if (!b.G) return;
        rs.push_back(-(p == 1 ? C * (*density)(a.F, b.G) : vw::multiply(over(C, p - 1), (*density)(a.F, b.G))));
        flux.push_back(-M(over(C, p - 2), b.G));
    };
    const auto sum = [](const std::vector<Expr>& t) {
        Expr r = t[0];
        for (std::size_t k = 1; k < t.size(); ++k) r = r + t[k];
        return r;
    };
    const Expr wall = Expr::constant(o.wall->copy(), "wall");
    const bool heat = o.heat && !potential_;
    if (heat || o.ohmic) {
        Force q, j;
        if (heat) q = {(*o.d0)(T), (*o.d0)(as)};
        if (o.ohmic) {
            j.F = vw::multiply(wall, E);
            if (aD) j.G = vw::multiply(wall, aD);
        }
        std::vector<Expr> yq, yj;
        if (heat) couple(*o.vertexQ, q, q, Cqq_, fourier_ ? 2 : ottinger_ ? 4 : 1, yq);
        if (o.ohmic) couple(*o.vertexJ, j, j, Cjj_, ottinger_ ? 2 : 1, yj);
        if (Cqj_ != 0) {
            const Real C = ottinger_ ? -Cqj_ : Cqj_;
            couple(*o.vertex1, q, j, C, ottinger_ ? 3 : 1, yq);
            couple(*o.vertex1, j, q, C, ottinger_ ? 3 : 1, yj);
        }
        if (heat) rs.push_back(-(*declib::transpose(o.d0))(sum(yq)));
        if (o.ohmic) rD.push_back(-vw::multiply(wall, sum(yj)));
    }
    if (o.magnetic) {
        Force h{(*o.d1)(E), aD ? (*o.d1)(aD) : Expr()};
        std::vector<Expr> yH;
        couple(*o.vertex2, h, h, CHH_, ottinger_ ? 2 : 1, yH);
        rD.push_back(-(*declib::transpose(o.d1))(sum(yH)));
    }
    if (dHc) {
        // The dual faces' form f has the norm f^T M^-1 f = e^T M e with e = M^-1 f, and M is a sum over the vertices.
        Force e{(*o.fieldE)(dHc), daB ? (*o.fieldE)(daB) : Expr()};
        std::vector<Expr> y;
        couple(*o.vertexE, e, e, CEE_, ottinger_ ? 2 : 1, y);
        yE = (*declib::transpose(o.fieldE))(sum(y));
    }
}

std::vector<declib::Expr> DissipativeEM::expression(const StateExprs& x, const GradientExprs& dH,
                                                     const GradientExprs& dS, const StateExprs&) const
{
    namespace vw = declib::valuewise;
    using declib::Expr;
    auto& o = *ops_;
    if (!dH.at(is_) || !dH.at(iD_) || !dS.at(is_)) return {};
    StateExprs out(x.size());
    if (!o.heat && !o.ohmic && !o.magnetic && !o.polarization && !o.hall) return out;
    // The processes with one temperature per edge and face.
    const bool heat = o.heat && !vertices_ && !potential_, ohmic = o.ohmic && !vertices_, magnetic = o.magnetic && !vertices_;
    const bool edges = heat || ohmic;
    auto cst = [](const declib::Form& f, const char* name) { return Expr::constant(f.copy(), name); };

    // The frozen data of prepare(): T, E, their derivatives and the averaged temperatures.
    const Expr& T = dH[is_];
    const Expr& E = dH[iD_];
    const Expr Tbar1 = (*o.w01)(T, cst(*o.ones1, "1"));
    const Expr Tbar2 = (*o.w02)(T, cst(*o.ones2, "1"));
    const Expr A1 = vw::abs(Tbar1);
    const Expr wall = cst(*o.wall, "wall");

    // The forces of the gradient a = dS.
    const Expr& as = dS[is_];
    const Expr aD = dS[iD_] ? dS[iD_] : cst(o.S1->zeros(), "0");
    Expr fq, fj, fH, fE, dT, dE, dHc;
    if (heat) {
        dT = (*o.d0)(T);
        fq = (*o.w01)(as, dT) - vw::multiply((*o.d0)(as), Tbar1);
    }
    if (ohmic) fj = (*o.w01)(as, E) - vw::multiply(aD, Tbar1);
    if (magnetic) {
        dE = (*o.d1)(E);
        fH = (*o.w02)(as, dE) - vw::multiply((*o.d1)(aD), Tbar2);
    }
    Expr daB;
    if (o.polarization) {
        if (!dH.at(iB_)) return {};
        dHc = (*o.T2_to_S1)((*o.dt1)(dH[iB_]));
        if (dS[iB_]) daB = (*o.T2_to_S1)((*o.dt1)(dS[iB_]));
        if (!vertices_) fE = daB ? (*o.w01)(as, dHc) - vw::multiply(daB, Tbar1) : (*o.w01)(as, dHc);
    }

    // The weight C / T of a process: with a diagonal star, a factor per dof; with a mass matrix M,
    // C p M p with p^2 = 1 / T (p^2 = 1 / T^2 for Ottinger's C / T), which is symmetric and positive.
    const auto root = [this](const Expr& Tbar) { return ottinger_ ? vw::divide(1, Tbar) : vw::divide(1, vw::sqrt(Tbar)); };
    const auto weigh = [&](Real C, const declib::Form* star, const char* name, const declib::OpPtr& M, const Expr& Tbar,
                           const Expr& f) {
        if (M) {
            const Expr p = root(Tbar);
            return C * vw::multiply(p, (*M)(vw::multiply(p, f)));
        }
        const Expr s = vw::divide(cst(*star, name), Tbar);
        return vw::multiply(ottinger_ ? vw::multiply(s, vw::divide(C, Tbar)) : C * s, f);
    };

    // The product of the two end temperatures of an edge, in Fourier's weight kappa / (T_1 T_2).
    const Expr ends = fourier_ && heat ? vw::multiply(A1, A1) - 0.25 * vw::multiply(dT, dT) : Expr();

    // r_s (S0 layout), r_D (S1 layout) and the B tendency: L^T W f.
    std::vector<Expr> rs, rD;
    if (edges) {
        // Edge block [C_qq C_qj; C_qj C_jj] / T times the star, Ohmic and cross terms off on wall edges.
        Expr yq, yj;
        if (o.mass1) {
            // y_k = p_k M sum_l C_kl p_l f_l, with p_q^2 = 1 / T^4 for Ottinger's C_qq / T^3.
            const Expr pq = ends ? vw::divide(1, vw::sqrt(ends)) : ottinger_ ? vw::divide(1, vw::multiply(A1, A1)) : root(A1),
                       pj = vw::multiply(root(A1), wall);
            const Real cross = ottinger_ ? -Cqj_ : Cqj_;
            const auto row = [&](const declib::OpPtr& M, Real Cq, Real Cj) {
                const Expr q = Cq != 0 ? Cq * vw::multiply(pq, fq) : Expr(), j = Cj != 0 ? Cj * vw::multiply(pj, fj) : Expr();
                return (*M)(q && j ? q + j : q ? q : j);
            };
            if (heat) yq = vw::multiply(pq, row(o.massQ, Cqq_, cross));
            if (ohmic) yj = vw::multiply(pj, row(o.massJ, cross, Cjj_));
        } else {
            const Expr s1 = vw::divide(cst(*o.star1, "|star1|"), A1); // |star| / T on the edges
            const Expr sQ = heat_.uniform() ? s1 : vw::divide(cst(*o.starQ, "|star1 C_qq|"), A1);
            const Expr sJ = !sigma_.uniform() ? vw::divide(cst(*o.starJ, "|star1 sigma|"), A1) : s1;
            Expr kqq, kqj, kjj;
            if (ottinger_) {
                const Expr T2e = vw::multiply(A1, A1);
                kqq = vw::multiply(sQ, vw::divide(Cqq_, vw::multiply(T2e, A1)));
                kqj = vw::multiply(vw::multiply(s1, vw::divide(-Cqj_, T2e)), wall);
                kjj = vw::multiply(vw::multiply(sJ, vw::divide(Cjj_, A1)), wall);
            } else {
                kqq = Cqq_ * sQ;
                kqj = vw::multiply(Cqj_ * s1, wall);
                kjj = vw::multiply(Cjj_ * sJ, wall);
            }
            if (ends) kqq = Cqq_ * vw::divide(cst(*o.starQ, "|star1 C_qq|"), ends);
            std::vector<Expr> yq_terms, yj_terms;
            if (fq) {
                yq_terms.push_back(vw::multiply(kqq, fq));
                yj_terms.push_back(vw::multiply(kqj, fq));
            }
            if (fj) {
                yq_terms.push_back(vw::multiply(kqj, fj));
                yj_terms.push_back(vw::multiply(kjj, fj));
            }
            yq = yq_terms.size() == 2 ? yq_terms[0] + yq_terms[1] : yq_terms[0];
            yj = yj_terms.size() == 2 ? yj_terms[0] + yj_terms[1] : yj_terms[0];
        }
        // heat: R_dT^T y_q - d0^T (Tbar1 y_q); Ohmic: R_E^T y_j into s, -Tbar1 y_j into D
        if (yq) {
            if (!dT) dT = (*o.d0)(T);
            rs.push_back((*o.w01T)(dT, yq));
            rs.push_back(-(*declib::transpose(o.d0))(vw::multiply(yq, Tbar1)));
        }
        if (yj) {
            rs.push_back((*o.w01T)(E, yj));
            rD.push_back(-vw::multiply(yj, Tbar1));
        }
    }
    Expr yE; // the covector of polarization relaxation on d a_B
    if (vertices_) vertex_terms(T, E, dHc, as, dS[iD_], daB, rs, rD, yE);
    if (o.stiffness) {
        // T s' = -L phi(T) with L = d0^T M d0 and phi' the conductivity, as a symmetric form that vanishes on a_s = T.
        const auto L = [&](const Expr& f) { return (*o.stiffness)(f); };
        const Expr t = vw::abs(T);
        if (ottinger_ && !fourier_) { // phi = -C / T
            rs.push_back(Cqq_ * vw::divide(L(vw::divide(as, t)), t));
        } else if (fourier_) { // phi = C T
            rs.push_back(Cqq_ * (L(as) - vw::multiply(as, vw::divide(L(t), t))));
        } else { // phi = C T^2 / 2
            const Expr own = vw::multiply(t, L(t)) + L(vw::multiply(t, t));
            rs.push_back((Cqq_ / 2) * (vw::multiply(t, L(as)) + L(vw::multiply(t, as)) - vw::multiply(as, vw::divide(own, t))));
        }
    }
    if (magnetic) {
        // y_H = kH f_H: R_dE^T y_H into s, -d1^T (Tbar2 y_H) into D
        const Expr yH = weigh(CHH_, o.star2.get(), "|star2|", o.mass2, vw::abs(Tbar2), fH);
        rs.push_back((*o.w02T)(dE, yH));
        rD.push_back(-(*declib::transpose(o.d1))(vw::multiply(yH, Tbar2)));
    }
    Expr rB;
    if (o.polarization) {
        // y_E = kE f_E: R_dH^T y_E into s, -dt1^T c^T (Tbar1 y_E) into B
        if (!vertices_) {
            const Expr y = vw::multiply(weigh(CEE_, o.starE.get(), "|starE|", o.massE, A1, fE), wall);
            rs.push_back((*o.w01T)(dHc, y));
            yE = vw::multiply(y, Tbar1);
        }
        rB = -(*o.sigma_B)((*o.T1_to_S2)((*declib::transpose(o.dt1))((*o.S1_to_T2)(yE))));
    }
    // xdot_v += sigma_v r_v.
    auto sum = [](const std::vector<Expr>& t) {
        Expr r = t[0];
        for (std::size_t k = 1; k < t.size(); ++k) r = r + t[k];
        return r;
    };
    if (o.hall) rD.push_back(-(*o.hall)((*o.w01)(as, E))); // a_s is 1 for the total entropy
    if (!rs.empty()) out[is_] = (*o.sigma_s)((*o.S0_to_s)(sum(rs)));
    if (!rD.empty()) out[iD_] = (*o.sigma_D)((*o.S1_to_T2)(sum(rD)));
    if (rB) out[iB_] = rB;
    return out;
}

std::string DissipativeEM::conduction_obstacle(Conduction how) const
{
    if (!(Cjj_ > 0) || Cqq_ > 0 || CHH_ > 0 || CEE_ > 0 || !hall_.zero()) return "it covers conductivity alone, without another coefficient";
    return step_obstacle(how, ctx_->has_open_boundaries());
}

std::string DissipativeEM::step_obstacle(Conduction how, bool open) const
{
    const bool electric = Cjj_ > 0 || CHH_ > 0 || !hall_.zero(), fields = electric || CEE_ > 0;
    if (!fields && !(Cqq_ > 0)) return "the bracket has no coefficient";
    if (Cqj_ != 0) return "it takes no thermoelectric coefficient, which couples the field to the temperature";
    if (fields && ottinger_) return "it needs coefficients: hat (with ottinger the rate depends on the temperature)";
    if (CEE_ > 0 && (electric || open))
        return std::string("polarization_relaxation is a loss of B, and the step solves the losses of one field: it does not go with ") +
               (electric ? "conductivity, hall_conductivity or magnetization_relaxation" : "open boundaries");
    if (CEE_ > 0 && how == Conduction::Exact) return "polarization_relaxation has no exact step: use conduction: midpoint";
    const auto* maxwell = dynamic_cast<const MaxwellHamiltonian*>(H_);
    if (!maxwell || !maxwell->has_internal_energy()) return "it needs the maxwell Hamiltonian with internal_energy";
    if (fields && stars_ && !(maxwell->stars().diagonal() && stars_->diagonal()))
        return "the bracket has a hodge_star of its own, so the field does not decay at one rate";
    if (electric || open)
        if (const std::string why = ElectricStep::obstacle(*maxwell, how, sigma_.uniform(), open, CHH_ > 0, !hall_.zero()); !why.empty()) return why;
    try {
        if (Cjj_ > 0 && !maxwell->stars().electric.is_diagonal()) (void)energy_mass();
        if (Cqq_ > 0) (void)heat_mass();
    } catch (const declib::Error& e) {
        return e.what();
    }
    return "";
}

std::pair<declib::OpPtr, declib::OpPtr> DissipativeEM::heat_mass() const
{
    const auto& o = *ops_;
    const auto& maxwell = dynamic_cast<const MaxwellHamiltonian&>(*H_);
    const declib::HodgeOptions sparse = maxwell.low_order_star();
    const declib::OpPtr low = mass_matrix(o.S1, sparse, heat_.tensor() ? heat_.diagonal_weight(*ctx_) : heat_weight(sparse));
    if (o.starQ) return {declib::diagonal(o.starQ->copy()), low};
    if (o.massQ) return {o.massQ, low};
    declib::HodgeOptions primal = stars_ ? stars_->electric : maxwell.stars().electric;
    primal.sparse_from.fill(declib::Complex::Primal);
    return {mass_matrix(o.S1, primal, heat_weight(primal)), low};
}

const declib::OpPtr& DissipativeEM::energy_mass() const
{
    auto& o = *ops_;
    if (o.energy_massJ) return o.energy_massJ;
    if (o.massJ) return o.energy_massJ = o.massJ; // step_obstacle() refuses another star in the bracket
    declib::HodgeOptions primal = dynamic_cast<const MaxwellHamiltonian&>(*H_).stars().electric;
    primal.sparse_from.fill(declib::Complex::Primal);
    return o.energy_massJ = mass_matrix(o.S1, primal, conductivity_weight(primal));
}

declib::MaterialPtr DissipativeEM::conductivity_weight(const declib::HodgeOptions& star) const
{
    const auto* maxwell = dynamic_cast<const MaxwellHamiltonian*>(H_);
    if (sigma_.uniform() || sigma_.tensor() || !maxwell || !CellAverage::applies(*ctx_, star)) return sigma_.weight(*ctx_);
    const CellAverage cells(*ctx_);
    return cells.material([this, cells, maxwell](std::span<const Real> x, std::span<Real> v) {
        cells.conduction([this](std::span<const Real> y) { return sigma_.at(y); },
                         [maxwell](std::span<const Real> y) { return maxwell->permittivity(y); }, x, v);
    }, declib::FieldKind::OneForm);
}

declib::MaterialPtr DissipativeEM::heat_weight(const declib::HodgeOptions& star) const
{
    if (heat_.uniform() || heat_.tensor() || !CellAverage::applies(*ctx_, star)) return heat_.weight(*ctx_);
    // The heat flux through an interface is continuous, as D is: layers in series along an edge.
    const CellAverage cells(*ctx_);
    return cells.material([this, cells](std::span<const Real> x, std::span<Real> v) {
        cells.layered([this](std::span<const Real> y) { return heat_.at(y); }, x, v);
    }, declib::FieldKind::OneForm);
}

void DissipativeEM::advance(State& x, Real dt) const { advance_electric(x, nullptr, dt, Conduction::Exact); }

declib::Expr DissipativeEM::share(const declib::Expr& edges, const declib::Expr& faces) const
{
    // The heat of an edge goes to its two ends in equal parts, that of a face to its corners.
    using declib::Expr;
    const auto& o = *ops_;
    Expr q;
    if (edges) q = (*o.w01T)(Expr::constant(o.ones1->copy(), "1"), edges);
    if (faces) {
        const Expr f = (*o.w02T)(Expr::constant(o.ones2->copy(), "1"), faces);
        q = q ? q + f : f;
    }
    return (*o.S0_to_s)(q);
}

void DissipativeEM::take_up(State& x, const declib::Form& q, Real dt) const
{
    using declib::Expr;
    const auto& maxwell = dynamic_cast<const MaxwellHamiltonian&>(*H_);
    if (!step_->heated) {
        StateExprs v(variables_);
        for (std::size_t i = 0; i < v.size(); ++i) v[i] = Expr::argument(spaces_[i]);
        std::vector<Expr> args = v;
        args.push_back(Expr::argument(spaces_[is_], "heat"));
        step_->heated = declib::ComposedOperator::create({maxwell.heated(v, args.back())}, args, "heat of the vertices");
    }
    declib::Form gain = q.copy(), s = x[is_].copy();
    if (Cqq_ > 0) {
        if (!step_->conduction) {
            const auto [mass, low] = heat_mass();
            const auto law = fourier_ ? HeatStep::Law::Fourier : ottinger_ ? HeatStep::Law::InverseSquare : HeatStep::Law::Linear;
            step_->conduction = std::make_unique<HeatStep>(maxwell, law, Cqq_, mass, low, ops_->S0, heat_walls_.get());
        }
        declib::Form through = q.copy();
        gain = step_->conduction->gain(x[is_], q, dt, heat_walls_ ? &through : nullptr);
        if (heat_walls_) x[iQ_].axpy(1, through);
    }
    std::vector<const declib::Form*> in;
    for (std::size_t i = 0; i < x.size(); ++i) in.push_back(&x[i]);
    in.push_back(&gain);
    step_->heated->apply(in, {&s});
    PetscReal size = 0;
    check(VecNorm(s.global_vec(), NORM_2, &size)); // carries a NaN of any rank
    if (!std::isfinite(size)) throw Error("dissipative-em: the step takes more heat from a vertex than it has; use a smaller step");
    check(VecCopy(s.global_vec(), x[is_].global_vec()));
}

void DissipativeEM::advance_electric(State& x, const declib::Form* source, Real dt, Conduction how, const AbsorbingBoundary* open) const
{
    using declib::Expr;
    const auto& o = *ops_;
    const auto& maxwell = dynamic_cast<const MaxwellHamiltonian&>(*H_);
    const bool lossy = o.ohmic || o.magnetic;
    if (!step_ || (step_->field && (step_->field->how() != how || step_->field->open() != open))) {
        if (const std::string why = step_obstacle(how, open != nullptr); !why.empty())
            throw Error("dissipative-em: no step: " + why);
        step_ = std::make_unique<Step>();
    }
    if (!lossy && !open && !o.hall) { // heat conduction alone
        if (source) x[iD_].axpy(dt, *source);
        take_up(x, spaces_[is_]->zeros(), dt);
        return;
    }
    if (!step_->field) {
        std::optional<ElectricStep::Conductor> medium;
        if (o.ohmic) {
            medium.emplace();
            medium->mass = maxwell.stars().electric.is_diagonal() ? declib::diagonal(o.starJ->copy()) : energy_mass();
            const declib::HodgeOptions low = maxwell.low_order_star();
            medium->low = Cjj_ * mass_matrix(o.S1, low, sigma_.tensor() ? sigma_.diagonal_weight(*ctx_) : conductivity_weight(low));
            medium->tensor = sigma_.tensor();
            if (sigma_.uniform()) {
                medium->mass = Cjj_ * medium->mass;
                medium->uniform = Cjj_;
            }
            medium->sigma = [this](std::span<const Real> p) { return sigma_.at(p); };
        }
        step_->field = std::make_unique<ElectricStep>(*ctx_, maxwell, how, std::move(medium), open, CHH_, magnetization_.weight(*ctx_, declib::FieldKind::NMinusOneForm),
                                                      magnetization_.diagonal_weight(*ctx_, declib::FieldKind::NMinusOneForm), o.hall);
    }
    // The graph ends with s where the heat stays where it arises, else with the heats.
    const bool stays = lossy && !(Cqq_ > 0);
    if (step_->field->prepare(dt) || !step_->graph) {
        StateExprs v(variables_);
        for (std::size_t i = 0; i < v.size(); ++i) v[i] = Expr::argument(spaces_[i]);
        std::vector<Expr> args = v;
        args.push_back(Expr::argument(o.T2, "h a"));
        const auto next = step_->field->expressions(v[iD_], args.back(), args);
        std::vector<Expr> out{next.D};
        if (lossy) {
            const Expr q = share(next.heat, next.face_heat);
            out.push_back(stays ? maxwell.heated(v, q) : q);
        }
        step_->graph = declib::ComposedOperator::create(out, args, "lossy step of D");
    }

    declib::Form D = x[iD_].copy(), s = x[is_].copy(), impulse = o.T2->zeros();
    if (source) impulse.axpy(dt, *source);
    std::vector<const declib::Form*> in;
    for (std::size_t i = 0; i < x.size(); ++i) in.push_back(&x[i]);
    in.push_back(&impulse);
    step_->field->append(in);
    std::vector<declib::Form*> out{&D};
    if (lossy) out.push_back(&s);
    step_->graph->apply(in, out);
    check(VecCopy(D.global_vec(), x[iD_].global_vec()));
    if (!stays) {
        if (!lossy) s.fill(0);
        take_up(x, s, dt);
        return;
    }
    PetscReal size = 0;
    check(VecNorm(s.global_vec(), NORM_2, &size)); // carries a NaN of any rank
    if (!std::isfinite(size)) throw Error("dissipative-em: the step takes more heat from a vertex than it has; use a smaller step");
    check(VecCopy(s.global_vec(), x[is_].global_vec()));
}

void DissipativeEM::advance_magnetic(State& x, const declib::Form& source, Real dt) const
{
    using declib::Expr;
    const auto& maxwell = dynamic_cast<const MaxwellHamiltonian&>(*H_);
    if (!step_) {
        if (const std::string why = step_obstacle(Conduction::Midpoint, false); !why.empty()) throw Error("dissipative-em: no step: " + why);
        step_ = std::make_unique<Step>();
    }
    if (!step_->relaxation || step_->h != dt) {
        step_->h = dt;
        const ImplicitField::Maps maps(maxwell);
        auto mass = maxwell.edge_mass_of(polarization_.weight(*ctx_, declib::FieldKind::OneForm, true), polarization_.diagonal_weight(*ctx_, declib::FieldKind::OneForm, true));
        for (declib::OpPtr* m : {&mass.mass, &mass.low})
            if (*m) *m = (1 / CEE_) * *m;
        if (mass.inverse) mass.inverse = CEE_ * mass.inverse;
        const auto curls = maps.curl_curl(maxwell.face_star());
        step_->relaxation = std::make_unique<ImplicitField>(maxwell, mass, ImplicitField::Part{(dt / 2) * curls.op, (dt / 2) * curls.low}, "magnetic_step_");
        const auto& star = maxwell.magnetic_star();
        step_->back = declib::OpPtr(declib::ExteriorDerivative::create(star->range())) * star;
        if (maxwell.flux_mask()) step_->back = maxwell.flux_mask() * step_->back;
        const Expr E = Expr::argument(ops_->S1, "E*"), B = Expr::argument(spaces_[iB_], "mean B");
        step_->heat = declib::ComposedOperator::create(
            {share(dt * declib::valuewise::multiply(E, (*maps.to_edges)((*step_->back)(B))), Expr())}, {E, B}, "heat of polarization relaxation");
    }
    declib::Form& B = x[iB_];
    declib::Form mean = B.copy(), E = ops_->S1->zeros(), q = spaces_[is_]->zeros();
    mean.axpy(dt / 2, source);
    step_->relaxation->apply((*step_->back)(mean), E);
    const declib::Form dE = (*ops_->d1)(E);
    mean.axpy(-dt / 2, dE);
    B.axpy(dt, source);
    B.axpy(-dt, dE);
    step_->heat->apply({&E, &mean}, {&q});
    take_up(x, q, dt);
}

void DissipativeEM::statistics(const State& x, StatsRow& row) const
{
    if (heat_walls_) {
        PetscScalar Q = 0;
        check(VecSum(x[iQ_].global_vec(), &Q));
        row.add("wall_heat", PetscRealPart(Q), Unit::energy());
    }
    // (S, S) = <dS, M(x; dH) dS>, with dH the energy graph's gradient: a scalar node of the bracket's graph.
    row.add("entropy_production", stats_(x, "entropy production", [this](const StateExprs& v) {
        const auto energy = H_->expression(v);
        if (!energy) throw Error("dissipative-em: the energy has no graph");
        const auto Hf = declib::ComposedFunctional::create(*energy, v, "energy");
        GradientExprs dH(v.size()), dS(v.size());
        for (std::size_t j = 0; j < v.size(); ++j) dH[j] = Hf->gradient_expression(static_cast<int>(j));
        dS[is_] = declib::Expr::constant(ops_->dS->copy(), "dS");
        const StateExprs r = expression(v, dH, dS, StateExprs(v.size()));
        if (r.empty() || !r[is_]) return 0.0 * declib::sum_of(v.at(is_));
        return declib::pair(r[is_], dS[is_]);
    }), Unit::value("s") * Unit::length(3) / Unit::time());
}

} // namespace gemina
