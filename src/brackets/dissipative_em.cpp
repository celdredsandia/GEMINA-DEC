#include "gemina/brackets/dissipative_em.hpp"

#include <cmath>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/functional.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("dissipative-em: PETSc error");
}

Real nonnegative(const Config& block, const std::string& key)
{
    const Real v = block.get<Real>(key, 0.0);
    if (!(v >= 0)) throw ConfigError(block.path() + "." + key, "must be nonnegative");
    return v;
}

/// |diag(star)|: the star of a diagonal scheme applied to ones, made positive.
std::unique_ptr<declib::Form> star_weights(const declib::SpacePtr& space)
{
    auto star = declib::HodgeStar::create(space, declib::HodgeScheme::Diagonal);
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
    declib::OpPtr R_dT, R_E, R_dE, R_dH; // a_s -> a_s ^ (dT, E, dE, c(dH)), holding the frozen forms below
    Vec sign_s = nullptr, sign_D = nullptr, sign_B = nullptr;
    // Graph operators: transposes of the wedges in their left argument, layout identities
    // (dual faces <-> primal edges, dual edges -> primal faces, primal vertices -> dual cells)
    // and the pairing signs as diagonal operators on the state spaces.
    declib::BilinearPtr w01T, w02T;
    declib::OpPtr T2_to_S1, S1_to_T2, T1_to_S2, S0_to_s, sigma_s, sigma_D, sigma_B;
    std::unique_ptr<declib::Form> star1, star2, starE, wall; // starE: |star| of the dual faces, in the edge layout // |star| on edges and faces; 0 on wall edges, 1 elsewhere
    std::unique_ptr<declib::Form> ones1, ones2;

    // Frozen by prepare().
    std::unique_ptr<declib::Form> T, E, dT, dE, Tbar1, Tbar2; // Tbar: T averaged to edges, faces
    std::unique_ptr<declib::Form> dH;                         // c(d H): d of the magnetic intensity, in the edge layout
    std::unique_ptr<declib::Form> kqq, kqj, kjj, kH, kE;      // weights per edge (heat/Ohmic block), face, dual face

    // Scratch.
    std::unique_ptr<declib::Form> fq, fj, fH, fE, e1, e2, f1, v0, v0b;
    std::unique_ptr<declib::Form> h1, t2; // scratch in the layouts of H (T1) and D (T2)
    bool heat = false, ohmic = false, magnetic = false, polarization = false;

    ~Ops()
    {
        if (sign_s) VecDestroy(&sign_s);
        if (sign_D) VecDestroy(&sign_D);
        if (sign_B) VecDestroy(&sign_B);
    }
};

DissipativeEM::DissipativeEM(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys(
        {"type", "coefficients", "heat_conduction", "thermoelectric", "conductivity", "magnetization_relaxation",
         "polarization_relaxation"});
    if (ctx_->dim() != 3)
        throw ConfigError(block.path(), "dissipative-em needs dim 3, the mesh has dim " + std::to_string(ctx_->dim()));
    const auto form = block.get<std::string>("coefficients", "hat");
    if (form == "hat") ottinger_ = false;
    else if (form == "ottinger") ottinger_ = true;
    else throw ConfigError(block.child("coefficients").path(), "unknown coefficients '" + form + "' (known: hat, ottinger)");
    Cqq_ = nonnegative(block, "heat_conduction");
    Cjj_ = nonnegative(block, "conductivity");
    CHH_ = nonnegative(block, "magnetization_relaxation");
    CEE_ = nonnegative(block, "polarization_relaxation");
    Cqj_ = block.get<Real>("thermoelectric", 0.0);
    if (!std::isfinite(Cqj_)) throw ConfigError(block.path() + ".thermoelectric", "must be finite");
    if (Cqj_ * Cqj_ > Cqq_ * Cjj_)
        throw ConfigError(block.path() + ".thermoelectric",
                          "needs thermoelectric^2 <= heat_conduction * conductivity (a positive semidefinite "
                          "coefficient matrix)");
}

DissipativeEM::~DissipativeEM() = default;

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
    vars_ = &vars;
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
    o.d0 = declib::ExteriorDerivative::create(o.S0);
    o.d1 = declib::ExteriorDerivative::create(o.S1);
    o.T1 = vars.dual_space("B");
    o.T2 = vars.space("D");
    o.dt1 = declib::ExteriorDerivative::create(o.T1);
    o.sign_s = declib::TopologicalPairing::signs(*vars.space("s"));
    o.sign_D = declib::TopologicalPairing::signs(*vars.space("D"));
    o.sign_B = declib::TopologicalPairing::signs(*vars.space("B"));
    o.star1 = star_weights(o.S1);
    o.star2 = star_weights(o.S2);
    // Polarization relaxation identifies each dual face with its primal edge (the Yee layout).
    if (o.T2->global_size() != o.S1->global_size() || o.T2->local_size() != o.S1->local_size())
        throw ConfigError(path_, "dissipative-em needs the dual faces and primal edges to share their layout "
                                 "(mesh.grid_mapping: straight-on-primal)");
    {
        auto wE = star_weights(o.T2);
        o.starE = std::make_unique<declib::Form>(o.S1->zeros());
        check(VecCopy(wE->global_vec(), o.starE->global_vec()));
    }

    auto make = [](const declib::SpacePtr& s) { return std::make_unique<declib::Form>(s->zeros()); };
    o.ones1 = make(o.S1);
    o.ones1->fill(1);
    o.ones2 = make(o.S2);
    o.ones2->fill(1);
    o.wall = make(o.S1);
    o.wall->fill(1);
    std::vector<declib::BoundaryRegion> walls;
    for (int a = 0; a < 3; ++a)
        if (!ctx_->periodic()[a]) {
            walls.push_back(declib::BoundaryRegion::face(a, declib::Side::Low));
            walls.push_back(declib::BoundaryRegion::face(a, declib::Side::High));
        }
    if (!walls.empty()) declib::boundary_projection(o.S1, walls)->apply(*o.ones1, *o.wall);

    o.T = make(o.S0);
    o.E = make(o.S1);
    o.dT = make(o.S1);
    o.dE = make(o.S2);
    o.Tbar1 = make(o.S1);
    o.Tbar2 = make(o.S2);
    o.kqq = make(o.S1);
    o.kqj = make(o.S1);
    o.kjj = make(o.S1);
    o.kH = make(o.S2);
    o.kE = make(o.S1);
    o.dH = make(o.S1);
    o.fE = make(o.S1);
    o.h1 = make(o.T1);
    o.t2 = make(o.T2);
    o.fq = make(o.S1);
    o.fj = make(o.S1);
    o.fH = make(o.S2);
    o.e1 = make(o.S1);
    o.e2 = make(o.S1);
    o.f1 = make(o.S2);
    o.v0 = make(o.S0);
    o.v0b = make(o.S0);
    o.R_dT = o.w01->fix_right(*o.dT);
    o.R_E = o.w01->fix_right(*o.E);
    o.R_dE = o.w02->fix_right(*o.dE);
    o.R_dH = o.w01->fix_right(*o.dH);
    o.w01T = declib::transpose_left(o.w01);
    o.w02T = declib::transpose_left(o.w02);
    o.T2_to_S1 = declib::layout_identity(o.T2, o.S1);
    o.S1_to_T2 = declib::layout_identity(o.S1, o.T2);
    o.T1_to_S2 = declib::layout_identity(o.T1, vars.space("B"));
    o.S0_to_s = declib::layout_identity(o.S0, vars.space("s"));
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

void DissipativeEM::prepare(const State&, const Gradient& dH, const State&) const
{
    auto& o = *ops_;
    check(VecCopy(dH[is_].global_vec(), o.T->global_vec()));
    check(VecCopy(dH[iD_].global_vec(), o.E->global_vec()));
    o.d0->apply(*o.T, *o.dT);
    o.d1->apply(*o.E, *o.dE);
    if (o.polarization) {
        o.dt1->apply(dH[iB_], *o.t2);
        check(VecCopy(o.t2->global_vec(), o.dH->global_vec()));
    }
    o.w01->apply(*o.T, *o.ones1, *o.Tbar1);
    o.w02->apply(*o.T, *o.ones2, *o.Tbar2);

    // Edge block [C_qq C_qj; C_qj C_jj] / T times |star|, Ohmic and cross terms off on wall edges.
    {
        PetscInt n = 0;
        check(VecGetLocalSize(o.Tbar1->global_vec(), &n));
        const PetscScalar *Tb = nullptr, *w = nullptr, *m = nullptr;
        PetscScalar *qq = nullptr, *qj = nullptr, *jj = nullptr;
        check(VecGetArrayRead(o.Tbar1->global_vec(), &Tb));
        check(VecGetArrayRead(o.star1->global_vec(), &w));
        check(VecGetArrayRead(o.wall->global_vec(), &m));
        check(VecGetArray(o.kqq->global_vec(), &qq));
        check(VecGetArray(o.kqj->global_vec(), &qj));
        check(VecGetArray(o.kjj->global_vec(), &jj));
        for (PetscInt i = 0; i < n; ++i) {
            const Real T = std::abs(PetscRealPart(Tb[i]));
            const Real s = PetscRealPart(w[i]) / T;
            const Real wall = PetscRealPart(m[i]);
            const Real cqq = ottinger_ ? Cqq_ / (T * T * T) : Cqq_;
            const Real cqj = ottinger_ ? -Cqj_ / (T * T) : Cqj_;
            const Real cjj = ottinger_ ? Cjj_ / T : Cjj_;
            qq[i] = s * cqq;
            qj[i] = s * cqj * wall;
            jj[i] = s * cjj * wall;
        }
        check(VecRestoreArray(o.kjj->global_vec(), &jj));
        check(VecRestoreArray(o.kqj->global_vec(), &qj));
        check(VecRestoreArray(o.kqq->global_vec(), &qq));
        check(VecRestoreArrayRead(o.wall->global_vec(), &m));
        check(VecRestoreArrayRead(o.star1->global_vec(), &w));
        check(VecRestoreArrayRead(o.Tbar1->global_vec(), &Tb));
    }
    if (o.polarization) {
        // Dual faces, in the layout of their primal edges: |star| C_EE / Tbar1, off on wall edges.
        PetscInt n = 0;
        check(VecGetLocalSize(o.Tbar1->global_vec(), &n));
        const PetscScalar *Tb = nullptr, *w = nullptr, *m = nullptr;
        PetscScalar* k = nullptr;
        check(VecGetArrayRead(o.Tbar1->global_vec(), &Tb));
        check(VecGetArrayRead(o.starE->global_vec(), &w));
        check(VecGetArrayRead(o.wall->global_vec(), &m));
        check(VecGetArray(o.kE->global_vec(), &k));
        for (PetscInt i = 0; i < n; ++i) {
            const Real T = std::abs(PetscRealPart(Tb[i]));
            k[i] = PetscRealPart(w[i]) / T * (ottinger_ ? CEE_ / T : CEE_) * PetscRealPart(m[i]);
        }
        check(VecRestoreArray(o.kE->global_vec(), &k));
        check(VecRestoreArrayRead(o.wall->global_vec(), &m));
        check(VecRestoreArrayRead(o.starE->global_vec(), &w));
        check(VecRestoreArrayRead(o.Tbar1->global_vec(), &Tb));
    }
    if (o.magnetic) {
        PetscInt n = 0;
        check(VecGetLocalSize(o.Tbar2->global_vec(), &n));
        const PetscScalar *Tb = nullptr, *w = nullptr;
        PetscScalar* k = nullptr;
        check(VecGetArrayRead(o.Tbar2->global_vec(), &Tb));
        check(VecGetArrayRead(o.star2->global_vec(), &w));
        check(VecGetArray(o.kH->global_vec(), &k));
        for (PetscInt i = 0; i < n; ++i) {
            const Real T = std::abs(PetscRealPart(Tb[i]));
            k[i] = PetscRealPart(w[i]) / T * (ottinger_ ? CHH_ / T : CHH_);
        }
        check(VecRestoreArray(o.kH->global_vec(), &k));
        check(VecRestoreArrayRead(o.star2->global_vec(), &w));
        check(VecRestoreArrayRead(o.Tbar2->global_vec(), &Tb));
    }
}

std::vector<declib::Expr> DissipativeEM::expression(const StateExprs& x, const GradientExprs& dH,
                                                     const GradientExprs& dS, const StateExprs&) const
{
    namespace vw = declib::valuewise;
    using declib::Expr;
    auto& o = *ops_;
    const bool edges = o.heat || o.ohmic;
    if (!dH.at(is_) || !dH.at(iD_) || !dS.at(is_)) return {};
    StateExprs out(x.size());
    if (!edges && !o.magnetic && !o.polarization) return out;
    auto cst = [](const declib::Form& f, const char* name) { return Expr::constant(f.copy(), name); };

    // The frozen data of prepare(): T, E, their derivatives and the averaged temperatures.
    const Expr& T = dH[is_];
    const Expr& E = dH[iD_];
    const Expr Tbar1 = (*o.w01)(T, cst(*o.ones1, "1"));
    const Expr Tbar2 = (*o.w02)(T, cst(*o.ones2, "1"));
    const Expr A1 = vw::abs(Tbar1);
    const Expr s1 = vw::divide(cst(*o.star1, "|star1|"), A1); // |star| / T on the edges
    const Expr wall = cst(*o.wall, "wall");

    // The forces of the gradient a = dS.
    const Expr& as = dS[is_];
    const Expr aD = dS[iD_] ? dS[iD_] : cst(o.S1->zeros(), "0");
    Expr fq, fj, fH, fE, dT, dE, dHc;
    if (o.heat || Cqj_ != 0) {
        dT = (*o.d0)(T);
        fq = (*o.w01)(as, dT) - vw::multiply((*o.d0)(as), Tbar1);
    }
    if (o.ohmic || Cqj_ != 0) fj = (*o.w01)(as, E) - vw::multiply(aD, Tbar1);
    if (o.magnetic) {
        dE = (*o.d1)(E);
        fH = (*o.w02)(as, dE) - vw::multiply((*o.d1)(aD), Tbar2);
    }
    if (o.polarization) {
        if (!dH.at(iB_)) return {};
        dHc = (*o.T2_to_S1)((*o.dt1)(dH[iB_]));
        const Expr aB = dS[iB_] ? dS[iB_] : cst(o.T1->zeros(), "0");
        fE = (*o.w01)(as, dHc) - vw::multiply((*o.T2_to_S1)((*o.dt1)(aB)), Tbar1);
    }

    // r_s (S0 layout), r_D (S1 layout) and the B tendency: L^T W f.
    std::vector<Expr> rs, rD;
    if (edges) {
        // Edge block [C_qq C_qj; C_qj C_jj] / T times |star|, Ohmic and cross terms off on wall edges.
        Expr kqq, kqj, kjj;
        if (ottinger_) {
            const Expr T2e = vw::multiply(A1, A1);
            kqq = vw::multiply(s1, vw::divide(Cqq_, vw::multiply(T2e, A1)));
            kqj = vw::multiply(vw::multiply(s1, vw::divide(-Cqj_, T2e)), wall);
            kjj = vw::multiply(vw::multiply(s1, vw::divide(Cjj_, A1)), wall);
        } else {
            kqq = Cqq_ * s1;
            kqj = vw::multiply(Cqj_ * s1, wall);
            kjj = vw::multiply(Cjj_ * s1, wall);
        }
        std::vector<Expr> yq_terms, yj_terms;
        if (fq) {
            yq_terms.push_back(vw::multiply(kqq, fq));
            yj_terms.push_back(vw::multiply(kqj, fq));
        }
        if (fj) {
            yq_terms.push_back(vw::multiply(kqj, fj));
            yj_terms.push_back(vw::multiply(kjj, fj));
        }
        const Expr yq = yq_terms.size() == 2 ? yq_terms[0] + yq_terms[1] : yq_terms[0];
        const Expr yj = yj_terms.size() == 2 ? yj_terms[0] + yj_terms[1] : yj_terms[0];
        // heat: R_dT^T y_q - d0^T (Tbar1 y_q); Ohmic: R_E^T y_j into s, -Tbar1 y_j into D
        if (!dT) dT = (*o.d0)(T);
        rs.push_back((*o.w01T)(dT, yq));
        rs.push_back(-(*declib::transpose(o.d0))(vw::multiply(yq, Tbar1)));
        rs.push_back((*o.w01T)(E, yj));
        rD.push_back(-vw::multiply(yj, Tbar1));
    }
    if (o.magnetic) {
        // y_H = kH f_H: R_dE^T y_H into s, -d1^T (Tbar2 y_H) into D
        const Expr s2 = vw::divide(cst(*o.star2, "|star2|"), vw::abs(Tbar2));
        const Expr kH = ottinger_ ? vw::multiply(s2, vw::divide(CHH_, vw::abs(Tbar2))) : CHH_ * s2;
        const Expr yH = vw::multiply(kH, fH);
        rs.push_back((*o.w02T)(dE, yH));
        rD.push_back(-(*declib::transpose(o.d1))(vw::multiply(yH, Tbar2)));
    }
    Expr rB;
    if (o.polarization) {
        // y_E = kE f_E: R_dH^T y_E into s, -dt1^T c^T (Tbar1 y_E) into B
        const Expr sE = vw::divide(cst(*o.starE, "|starE|"), A1);
        const Expr kE = vw::multiply(ottinger_ ? vw::multiply(sE, vw::divide(CEE_, A1)) : CEE_ * sE, wall);
        const Expr yE = vw::multiply(kE, fE);
        rs.push_back((*o.w01T)(dHc, yE));
        rB = -(*o.sigma_B)((*o.T1_to_S2)((*declib::transpose(o.dt1))((*o.S1_to_T2)(vw::multiply(yE, Tbar1)))));
    }
    // xdot_v += sigma_v r_v.
    auto sum = [](const std::vector<Expr>& t) {
        Expr r = t[0];
        for (std::size_t k = 1; k < t.size(); ++k) r = r + t[k];
        return r;
    };
    out[is_] = (*o.sigma_s)((*o.S0_to_s)(sum(rs)));
    if (!rD.empty()) out[iD_] = (*o.sigma_D)((*o.S1_to_T2)(sum(rD)));
    if (rB) out[iB_] = rB;
    return out;
}

void DissipativeEM::forces(const Gradient& a) const
{
    auto& o = *ops_;
    const declib::Form& as = a[is_];
    // a_s and a_D live in the dual spaces of s and D, which share the layouts of S0 and S1.
    check(VecCopy(as.global_vec(), o.v0->global_vec()));
    check(VecCopy(a[iD_].global_vec(), o.e2->global_vec()));
    if (o.heat || Cqj_ != 0) {
        // f_q = a_s ^ dT - Tbar1 (d a_s)
        o.R_dT->apply(*o.v0, *o.fq);
        o.d0->apply(*o.v0, *o.e1);
        check(VecPointwiseMult(o.e1->global_vec(), o.e1->global_vec(), o.Tbar1->global_vec()));
        o.fq->axpy(-1, *o.e1);
    }
    if (o.ohmic || Cqj_ != 0) {
        // f_j = a_s ^ E - Tbar1 a_D
        o.R_E->apply(*o.v0, *o.fj);
        check(VecPointwiseMult(o.e1->global_vec(), o.e2->global_vec(), o.Tbar1->global_vec()));
        o.fj->axpy(-1, *o.e1);
    }
    if (o.magnetic) {
        // f_H = a_s ^ dE - Tbar2 (d a_D)
        o.R_dE->apply(*o.v0, *o.fH);
        o.d1->apply(*o.e2, *o.f1);
        check(VecPointwiseMult(o.f1->global_vec(), o.f1->global_vec(), o.Tbar2->global_vec()));
        o.fH->axpy(-1, *o.f1);
    }
    if (o.polarization) {
        // f_E = a_s ^ c(dH) - Tbar1 c(d a_B), on the dual faces in the layout of their primal edges
        o.R_dH->apply(*o.v0, *o.fE);
        check(VecCopy(a[iB_].global_vec(), o.h1->global_vec()));
        o.dt1->apply(*o.h1, *o.t2);
        check(VecPointwiseMult(o.e1->global_vec(), o.t2->global_vec(), o.Tbar1->global_vec()));
        o.fE->axpy(-1, *o.e1);
    }
}

void DissipativeEM::apply(const State&, const Gradient&, const Gradient& dS, State& xdot) const
{
    auto& o = *ops_;
    const bool edges = o.heat || o.ohmic;
    if (!edges && !o.magnetic && !o.polarization) return;
    forces(dS);

    // r_s, r_D: L^T W f, accumulated in the layouts of S0 and S1.
    o.v0->fill(0);
    o.e2->fill(0);
    if (edges) {
        // y_q = kqq f_q + kqj f_j, y_j = kqj f_q + kjj f_j
        declib::Form yq = o.S1->zeros(), yj = o.S1->zeros();
        if (o.heat || Cqj_ != 0) {
            check(VecPointwiseMult(yq.global_vec(), o.kqq->global_vec(), o.fq->global_vec()));
            check(VecPointwiseMult(yj.global_vec(), o.kqj->global_vec(), o.fq->global_vec()));
        }
        if (o.ohmic || Cqj_ != 0) {
            check(VecPointwiseMult(o.e1->global_vec(), o.kqj->global_vec(), o.fj->global_vec()));
            yq.axpy(1, *o.e1);
            check(VecPointwiseMult(o.e1->global_vec(), o.kjj->global_vec(), o.fj->global_vec()));
            yj.axpy(1, *o.e1);
        }
        // heat: R_dT^T y_q - d0^T (Tbar1 y_q)
        o.R_dT->apply_transpose(yq, *o.v0b);
        o.v0->axpy(1, *o.v0b);
        check(VecPointwiseMult(o.e1->global_vec(), yq.global_vec(), o.Tbar1->global_vec()));
        o.d0->apply_transpose(*o.e1, *o.v0b);
        o.v0->axpy(-1, *o.v0b);
        // Ohmic: R_E^T y_j into s, -Tbar1 y_j into D
        o.R_E->apply_transpose(yj, *o.v0b);
        o.v0->axpy(1, *o.v0b);
        check(VecPointwiseMult(o.e1->global_vec(), yj.global_vec(), o.Tbar1->global_vec()));
        o.e2->axpy(-1, *o.e1);
    }
    if (o.magnetic) {
        // y_H = kH f_H: R_dE^T y_H into s, -d1^T (Tbar2 y_H) into D
        declib::Form yH = o.S2->zeros();
        check(VecPointwiseMult(yH.global_vec(), o.kH->global_vec(), o.fH->global_vec()));
        o.R_dE->apply_transpose(yH, *o.v0b);
        o.v0->axpy(1, *o.v0b);
        check(VecPointwiseMult(o.f1->global_vec(), yH.global_vec(), o.Tbar2->global_vec()));
        o.d1->apply_transpose(*o.f1, *o.e1);
        o.e2->axpy(-1, *o.e1);
    }
    if (o.polarization) {
        // y_E = kE f_E: R_dH^T y_E into s, -dt1^T c^T (Tbar1 y_E) into B
        declib::Form yE = o.S1->zeros();
        check(VecPointwiseMult(yE.global_vec(), o.kE->global_vec(), o.fE->global_vec()));
        o.R_dH->apply_transpose(yE, *o.v0b);
        o.v0->axpy(1, *o.v0b);
        check(VecPointwiseMult(o.e1->global_vec(), yE.global_vec(), o.Tbar1->global_vec()));
        check(VecCopy(o.e1->global_vec(), o.t2->global_vec()));
        o.dt1->apply_transpose(*o.t2, *o.h1);
        check(VecPointwiseMult(o.h1->global_vec(), o.h1->global_vec(), o.sign_B));
        check(VecAXPY(xdot[iB_].global_vec(), -1.0, o.h1->global_vec()));
    }
    // xdot_v += sigma_v r_v: <xdot_v, a_v> = sum sigma_v xdot_v a_v = a_v^T r_v.
    check(VecPointwiseMult(o.v0->global_vec(), o.v0->global_vec(), o.sign_s));
    check(VecAXPY(xdot[is_].global_vec(), 1.0, o.v0->global_vec()));
    check(VecPointwiseMult(o.e2->global_vec(), o.e2->global_vec(), o.sign_D));
    check(VecAXPY(xdot[iD_].global_vec(), 1.0, o.e2->global_vec()));
}

void DissipativeEM::statistics(const State& x, StatsRow& row) const
{
    // (S, S) = sum of the weighted squares of the forces of dS.
    auto& o = *ops_;
    Gradient dH = vars_->make_gradient();
    H_->gradient(x, dH);
    prepare(x, dH, x);
    Gradient dS = vars_->make_gradient();
    dS.fill(0);
    check(VecCopy(o.sign_s, dS[is_].global_vec()));
    forces(dS);
    auto wdot = [](const declib::Form& k, const declib::Form& a, const declib::Form& b) {
        declib::Form t = a.copy();
        check(VecPointwiseMult(t.global_vec(), t.global_vec(), k.global_vec()));
        PetscScalar v;
        check(VecDot(t.global_vec(), b.global_vec(), &v));
        return PetscRealPart(v);
    };
    Real P = 0;
    if (o.heat || Cqj_ != 0) P += wdot(*o.kqq, *o.fq, *o.fq);
    if (Cqj_ != 0) P += 2 * wdot(*o.kqj, *o.fq, *o.fj);
    if (o.ohmic) P += wdot(*o.kjj, *o.fj, *o.fj);
    if (o.magnetic) P += wdot(*o.kH, *o.fH, *o.fH);
    if (o.polarization) P += wdot(*o.kE, *o.fE, *o.fE);
    row.add("entropy_production", P);
}

} // namespace gemina
