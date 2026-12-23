#include "gemina/brackets/shallow_water_viscosity.hpp"

#include <algorithm>
#include <optional>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "shallow_water_metric.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("shallow-water-viscosity: PETSc error");
}

declib::Form ones(const declib::SpacePtr& V)
{
    declib::Form f = V->zeros();
    f.fill(1);
    return f;
}

/// @p f as a constant of a graph.
declib::Expr constant(const declib::Form& f, const char* name) { return declib::Expr::constant(f.copy(), name); }

/// The signs of the pairing of @p V with its dual, as a form of @p layout.
declib::Form pairing_signs(const declib::SpacePtr& V, const declib::SpacePtr& layout)
{
    declib::Form f = layout->zeros();
    Vec s = declib::TopologicalPairing::signs(*V);
    check(VecCopy(s, f.global_vec()));
    check(VecDestroy(&s));
    return f;
}

/// One part of the strain on the staggered grid: E = d(u) - beta d(u[H]), with its weight.
struct Part {
    declib::Expr of_u;   // d(u[H])
    declib::Expr stress; // weight times E[S]
};

} // namespace

/// The strain of the velocity 1-form: d of the volume flux U = *v and of U and v with the y component flipped.
struct ShallowWaterViscosity::CurlForm {
    CurlForm(const DecContext& ctx, const VariableSet& vars, Real nu, Real lambda)
        : nu_(nu), lambda_(lambda), edges_(ctx, vars.space("h")), iv_(vars.index("v")),
          S1_(vars.space("v")), T1_(vars.dual_space("v")), dF_(edges_.divergence), dv_(declib::ExteriorDerivative::create(S1_)),
          star_(declib::HodgeStar::create(T1_)), to_straight_(declib::layout_identity(T1_, S1_)),
          signs_(pairing_signs(S1_, S1_)), flip_(T1_->zeros()),
          volume_(declib::trisk_cell_measures(vars.space("h"))), vertex_volume_(dv_->range()->zeros()),
          vertex_weight_(ones(dv_->range()))
    {
        R_ = declib::TriskR::create(vars.space("h"));
        R_->apply(volume_, vertex_volume_);
        // +1 on the edges that carry the x component of the velocity, -1 on the others, from the fluxes of e_x and e_y.
        const auto size_of_flux = [this](int axis) {
            declib::Form f = T1_->from_function(
                [axis](std::span<const Real>, std::span<Scalar> o) {
                    o[0] = axis == 0 ? 1 : 0;
                    o[1] = axis == 1 ? 1 : 0;
                },
                declib::FieldKind::NMinusOneForm);
            check(VecAbs(f.global_vec()));
            return f;
        };
        flip_ = size_of_flux(0);
        const declib::Form y = size_of_flux(1);
        declib::Form sum = flip_.copy();
        sum.axpy(1, y);
        flip_.axpy(-1, y);
        check(VecPointwiseDivide(flip_.global_vec(), flip_.global_vec(), sum.global_vec()));

        const auto periodic = ctx.periodic();
        if ((periodic[0] && periodic[1]) || S1_->cells().complex == declib::Complex::Primal) return;
        // Walls through the vorticity points: no stress there.
        const declib::SpacePtr S2 = dv_->range(), T0 = S2->dual_space();
        to_vertices_ = declib::layout_identity(S2, T0);
        const declib::Form inside = (*declib::boundary_projection(T0, {declib::BoundaryRegion::all()}))(ones(T0));
        declib::layout_identity(T0, S2)->apply(inside, vertex_weight_);
        if (!vars.contains("v_wall")) return;
        iw_ = vars.index("v_wall");
        // The circulation g along the walls enters d v as sign g.
        const declib::SpacePtr B = vars.space("v_wall");
        to_wall_ = declib::layout_identity(T0->boundary_space(), B);
        no_flux_ = declib::boundary_projection(T1_, {declib::BoundaryRegion::all()});
        const declib::Expr g = declib::Expr::argument(B, "g");
        const auto probe = declib::ComposedOperator::create(
            {(*to_wall_)(at_walls(declib::with_boundary_values(declib::Expr::constant(S1_->zeros(), "0"), g)))}, {g},
            "circulation of the walls in dv");
        wall_sign_ = std::make_unique<declib::Form>(B->zeros());
        const declib::Form unit = ones(B);
        probe->apply(std::vector<const declib::Form*>{&unit}, std::vector<declib::Form*>{wall_sign_.get()});
    }

    /// d of @p v at the vorticity points on the walls, as a form on the walls.
    [[nodiscard]] declib::Expr at_walls(const declib::Expr& v) const
    {
        return declib::boundary_values((*to_vertices_)((*dv_)(v)));
    }

    /// Adds the tendencies of v, S and v_wall.
    void tendency(const ShallowWaterCells& cells, const StateExprs& x, const GradientExprs& dH, const GradientExprs& dS,
                  const declib::Expr& T, const declib::Expr& pi, const declib::Expr& beta, std::vector<declib::Expr>& out) const
    {
        const declib::Expr& h = x.at(cells.h);
        const declib::Expr iv = cells.inverse_volumes(), flip = constant(flip_, "+1 (x) or -1 (y)");
        const declib::Expr depth = edges_.mean(vw::multiply(h, iv));
        const auto shearing = [&](const declib::Expr& U) { return (*dv_)((*star_)(vw::multiply(flip, U))); };
        const declib::Expr U = vw::divide(dH.at(iv_), depth);
        declib::Expr G; // the velocity of the gradient dS, zero for an entropy of the densities
        if (dS.at(iv_)) G = vw::divide(dS.at(iv_), depth);
        const auto part = [&](const auto& strain, const declib::Expr& b, const declib::Expr& weight) {
            Part p;
            p.of_u = strain(U);
            declib::Expr E;
            if (b) E = -vw::multiply(b, p.of_u);
            if (G) E = E ? E + strain(G) : strain(G);
            p.stress = vw::multiply(weight, E);
            return p;
        };

        // The divergence and the stretching at the mass points, as integrals over the cells.
        const declib::Expr W = vw::multiply(vw::multiply(h, T), vw::multiply(iv, iv));
        const Part div = part([&](const declib::Expr& u) { return (*dF_)(u); }, beta, (nu_ + lambda_) * W);
        declib::Expr acceleration = (*declib::transpose(dF_))(div.stress), work = vw::multiply(div.stress, div.of_u);
        if (nu_ > 0) {
            const Part stretch = part([&](const declib::Expr& u) { return (*dF_)(vw::multiply(flip, u)); }, beta, nu_ * W);
            // The shear at the vorticity points: weight h_v / (|v| mean(1 / T)).
            const declib::Expr volume = constant(volume_, "|c|"), Rc = constant(vertex_volume_, "R|c|");
            declib::Expr bv;
            if (beta) bv = vw::divide((*R_)(vw::multiply(beta, volume)), Rc);
            const declib::Expr Wv = vw::multiply(constant(vertex_weight_, "0 on walls"),
                                                 vw::divide((*R_)(h), vw::multiply((*R_)(vw::divide(volume, T)), Rc)));
            const Part shear = part(shearing, bv, nu_ * Wv);
            acceleration = acceleration + vw::multiply(flip, (*declib::transpose(dF_))(stretch.stress)) +
                           vw::multiply(flip, (*declib::transpose(star_))((*declib::transpose(dv_))(shear.stress)));
            work = work + vw::multiply(stretch.stress, stretch.of_u) +
                   vw::multiply(volume, (*declib::transpose(R_))(vw::divide(vw::multiply(shear.stress, shear.of_u), Rc)));
        }
        const declib::Expr v_t = vw::multiply(constant(signs_, "pairing signs of v"),
                                              (*to_straight_)(vw::divide(acceleration, depth)));
        out[iv_] = v_t;
        out[cells.S] = -vw::divide(work, pi);
        if (!iw_) return;
        // d v_t = 0 at the vorticity points on the walls, with v_t = 0 on the edges that cross them.
        const auto to_twisted = declib::layout_identity(S1_, T1_);
        const declib::Expr inside = (*to_straight_)((*no_flux_)((*to_twisted)(v_t)));
        const declib::Expr without =
            declib::with_boundary_values(inside, declib::Expr::constant(S1_->boundary_space()->zeros(), "0"));
        out[*iw_] = -vw::multiply(constant(*wall_sign_, "wall signs"), (*to_wall_)(at_walls(without)));
    }

private:
    Real nu_, lambda_;
    CellPairs edges_;
    std::size_t iv_;
    std::optional<std::size_t> iw_;
    declib::SpacePtr S1_, T1_;
    declib::OpPtr dF_, dv_, star_, to_straight_, R_;
    declib::Form signs_, flip_;           // of the pairing of v; of the components of the velocity
    declib::Form volume_, vertex_volume_; // |c| and R|c|
    declib::Form vertex_weight_;          // 0 on the vorticity points on walls
    declib::OpPtr to_vertices_, to_wall_, no_flux_;
    std::unique_ptr<declib::Form> wall_sign_;
};

/// The stress on the faces between cells and the bulk stress in the cells, for the momentum m.
struct ShallowWaterViscosity::LiePoisson {
    LiePoisson(const DecContext& ctx, const VariableSet& vars, Real nu, Real lambda)
        : nu_(nu), lambda_(lambda), im_(vars.index("m")), signs_(pairing_signs(vars.space("m"), vars.dual_space("m")))
    {
        g_.build(ctx, vars.dual_space("m"), vars.space("h"));
        strain_ = std::make_unique<FaceStrain>(g_, FaceStrain::Walls::Slip);
        mean_ = g_.mean;
        to_m_ = declib::layout_identity(g_.M, vars.space("m"));
    }

    void tendency(const ShallowWaterCells& cells, const StateExprs& x, const GradientExprs& dH, const GradientExprs& dS,
                  const declib::Expr& eta_s, const declib::Expr& pi, const declib::Expr& beta, std::vector<declib::Expr>& out) const
    {
        const declib::Expr& h = x.at(cells.h);
        const auto vectors = [this](const declib::Expr& e) { return vw::multiply(e, constant(signs_, "pairing signs of m")); };
        const declib::Expr u = vectors(dH.at(im_));
        declib::Expr w; // the velocity of the gradient dS, zero for an entropy of the densities
        if (dS.at(im_)) w = vectors(dS.at(im_));
        declib::Expr dm, ds;
        if (nu_ > 0) {
            const auto psi_u = (*strain_)(u);
            std::vector<declib::Expr> psi_w, y;
            if (w) psi_w = (*strain_)(w);
            const declib::Expr pif = (*mean_)(pi), depth = (*mean_)(vw::multiply(h, cells.inverse_volumes()));
            const declib::Expr W = 2 * nu_ * vw::multiply(vw::multiply(strain_->volumes(), depth),
                                                          vw::divide(pif, (*mean_)(eta_s)));
            declib::Expr bf, work;
            if (beta) bf = vw::divide((*mean_)(vw::multiply(beta, pi)), pif);
            for (std::size_t k = 0; k < psi_u.size(); ++k) {
                declib::Expr E;
                if (bf) E = -vw::multiply(bf, psi_u[k]);
                if (w) E = E ? E + psi_w[k] : psi_w[k];
                y.push_back(vw::multiply(W, E));
                const declib::Expr t = vw::divide(vw::multiply(y[k], psi_u[k]), pif);
                work = work ? work + t : t;
            }
            dm = strain_->transpose(y);
            ds = -(*declib::transpose(mean_))(work);
        }
        if (lambda_ > 0) {
            const declib::Expr div = strain_->divergence(u);
            declib::Expr E;
            if (beta) E = -vw::multiply(beta, div);
            if (w) E = E ? E + strain_->divergence(w) : strain_->divergence(w);
            const declib::Expr p = lambda_ * vw::multiply(vw::multiply(h, vw::divide(pi, eta_s)), E);
            const declib::Expr m = strain_->divergence_transpose(p), s = -vw::divide(vw::multiply(p, div), pi);
            dm = dm ? dm + m : m;
            ds = ds ? ds + s : s;
        }
        out[im_] = (*to_m_)(dm);
        out[cells.S] = ds;
    }

private:
    Real nu_, lambda_;
    std::size_t im_;
    declib::Form signs_; // of the pairing of m
    FaceGeometry g_;
    std::unique_ptr<FaceStrain> strain_;
    declib::OpPtr mean_, to_m_;
};

ShallowWaterViscosity::ShallowWaterViscosity(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "nu", "lambda"});
    if (ctx_->mapped()) throw ConfigError(path_, "shallow-water-viscosity needs a rectilinear mesh (mesh.geometry: rectilinear)");
    ctx_->check_boundary_types({BoundaryType::SlipWall}, "shallow-water-viscosity");
    nu_ = block.get<Real>("nu", 0.0);
    if (!(nu_ >= 0)) throw ConfigError(path_ + ".nu", "must not be negative");
    lambda_ = block.get<Real>("lambda", 2 * nu_);
    if (!(lambda_ >= 0)) throw ConfigError(path_ + ".lambda", "must not be negative");
    nu_ = ctx_->scaled(nu_, Unit::velocity() * Unit::length());
    lambda_ = ctx_->scaled(lambda_, Unit::velocity() * Unit::length());
    if (nu_ == 0 && lambda_ == 0) throw ConfigError(path_, "shallow-water-viscosity needs a positive nu, lambda or both");
}

ShallowWaterViscosity::~ShallowWaterViscosity() = default;

void ShallowWaterViscosity::bind(const VariableSet& vars, const Hamiltonian& H)
{
    cells_ = std::make_unique<ShallowWaterCells>();
    cells_->bind(vars, H, path_, "shallow-water-viscosity");
    curl_.reset();
    lie_.reset();
    momentum_ = vars.index(vars.contains("v") ? "v" : "m");
    try {
        if (vars.contains("v")) curl_ = std::make_unique<CurlForm>(*ctx_, vars, nu_, lambda_);
        else lie_ = std::make_unique<LiePoisson>(*ctx_, vars, nu_, lambda_);
    } catch (const declib::Error& e) {
        throw ConfigError(path_, e.what());
    }
}

void ShallowWaterViscosity::bind_entropy(const Entropy& S)
{
    S_ = &S;
    const auto v = S.required_variables();
    if (std::find(v.begin(), v.end(), "S") == v.end())
        throw ConfigError(path_, "shallow-water-viscosity needs an entropy that depends on S: moist-shallow-water, or "
                                 "total-entropy with variable: S");
}

void ShallowWaterViscosity::adjust_initial_state(State& x) const
{
    cells_->check_temperature(*ctx_, x, path_, "shallow-water-viscosity");
}

std::vector<declib::Expr> ShallowWaterViscosity::expression(const StateExprs& x, const GradientExprs& dH,
                                                            const GradientExprs& dS, const StateExprs& poisson) const
{
    (void)poisson;
    std::vector<declib::Expr> out(x.size());
    if (!dS.at(cells_->S) && !dS.at(momentum_)) return out;
    const declib::Expr pi = cells_->point_values(dH.at(cells_->S));
    const declib::Expr eta_s = cells_->point_values(cells_->entropy_gradient(*S_, x).at(cells_->S));
    declib::Expr beta;
    if (dS.at(cells_->S)) beta = vw::divide(cells_->point_values(dS.at(cells_->S)), pi);
    if (curl_) curl_->tendency(*cells_, x, dH, dS, vw::divide(pi, eta_s), pi, beta, out);
    else lie_->tendency(*cells_, x, dH, dS, eta_s, pi, beta, out);
    return out;
}

void ShallowWaterViscosity::statistics(const State& x, StatsRow& row) const
{
    row.add("entropy_production_shallow-water-viscosity", cells_->entropy_production(*this, *S_, x), S_->unit() / Unit::time());
}

} // namespace gemina
