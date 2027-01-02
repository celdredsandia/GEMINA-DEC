#include "gemina/brackets/lie_poisson.hpp"

#include "balanced_coriolis.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <petscvec.h>
#include <sstream>
#include <tuple>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/core/logging.hpp"
#include "gemina/discrete/face_mean.hpp"
#include "gemina/functionals/moist_shallow_water.hpp"
#include "gemina/functionals/shallow_water.hpp"
#include "gemina/functionals/thermodynamics.hpp"
#include "gemina/system/functional.hpp"
#include "gemina/system/point_nodes.hpp"
#include "bracket_geometry.hpp"
#include "gibbs_duhem_face.hpp"
#include "open_values.hpp"
#include "open_waves.hpp"
#include "../discrete/boundary_faces.hpp"
#include "gemina/ic/scaled_fields.hpp"
#include "gemina/models/prescribed_advection.hpp"

namespace gemina {

namespace {

// The maps next to walls are small and run several times in a tendency, so they have kernels of their own also where the graphs run
// node by node (-declib_kernels pernode), which would interpret them.
const declib::ComposedOptions with_kernels = [] {
    declib::ComposedOptions o;
    o.evaluation = declib::Evaluation::Compiled;
    return o;
}();

/// Quadrature of the Gibbs-Duhem line integrals: one five-point Gauss panel below this relative jump of
/// (mu, T), bisection above it until the relative change of a panel is below the tolerance.
constexpr Real gd_adaptive_jump = 0.2;
constexpr Real gd_quadrature_tol = 1e-8;
constexpr int gd_max_depth = 20;

/// The width of the smooth upwind switch of shallow water, in units of the largest initial speed of the flow and, for a
/// flow that starts at rest, of the largest wave speed.
constexpr Real switch_width_of_flow = 0.05;
constexpr Real switch_width_of_waves = 0.002;

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("lie-poisson: PETSc error");
}

bool has_smooth_switch(const std::shared_ptr<const declib::ExtrusionScheme>& scheme)
{
    return scheme->options().upwind_switch != declib::UpwindSwitch::Sign;
}

/// The pairing signs of @p V as a form.
std::unique_ptr<declib::Form> pairing_signs(const declib::FormSpace& V)
{
    auto f = std::make_unique<declib::Form>(V.zeros());
    Vec s = declib::TopologicalPairing::signs(V);
    const PetscErrorCode ierr = VecCopy(s, f->global_vec());
    VecDestroy(&s);
    check(ierr);
    return f;
}

Real sum(const declib::Form& f)
{
    PetscScalar s = 0;
    check(VecSum(f.global_vec(), &s));
    return PetscRealPart(s);
}

/**
 * The Gibbs-Duhem face values rho_f and s_f of a face (outputs 0 and 1) from the face means and jumps of mu
 * and T (inputs 0 to 3), of rho (inputs 4 and 5: the starting guesses of the inversions, which pick the
 * branch of a non-monotone isotherm and have no derivative) and the interior-face mask (input 6).
 */
struct GibbsDuhemFaceKernel {
    const FluidHamiltonian* fluid = nullptr;
    detail::GibbsDuhemQuadrature quadrature;

    template <class S>
    void operator()(const S* in, S* out) const
    {
        out[0] = out[1] = S(0);
        if (value(in[6]) == 0) return;
        detail::GibbsDuhemFace<S> face;
        detail::gibbs_duhem_ends(*fluid, in[0], in[1], in[2], in[3], value(in[4]), value(in[5]), face);
        detail::gibbs_duhem_integrals(*fluid, quadrature, face);
        detail::gibbs_duhem_correct(face);
        out[0] = face.rf;
        out[1] = face.sf;
    }
};

/// The upwind-biased blend of `expanding_faces` (LiePoissonBracket's class description).
struct ExpandingFaces {
    bool on = false;
    Real width = 0, switch_width = 0, defect_bound = 0;
};

/**
 * The face values of the bracket's fluxes, without derivatives: rho_f, s_f, the mean of p, the pressure jump of the
 * energy flux ([p], or rho_f [mu] + s_f [T] on a blended face) and the compression indicator chi. The first seven
 * inputs are those of GibbsDuhemFaceKernel. With expanding faces follow |f| [u_n], the flux of the unit field +e
 * through the face, the mean sound speed, the centered |f| u_n, and the fluxes of rho under +e and -e and of s under
 * +e and -e (upwind-biased, from the two sides of the face).
 */
struct FaceFluxKernel {
    const FluidHamiltonian* fluid = nullptr;
    detail::GibbsDuhemQuadrature quadrature;
    ExpandingFaces expanding;

    void operator()(const Real* in, Real* out) const
    {
        for (int k = 0; k < 4; ++k) out[k] = 0;
        out[4] = 1;
        if (in[6] == 0) return;
        detail::GibbsDuhemFace<Real> F;
        detail::gibbs_duhem_ends(*fluid, in[0], in[1], in[2], in[3], in[4], in[5], F);
        const Real dmu = F.dmu, dT = F.dT, pA = F.A.p, pB = F.B.p;
        Real chi = 1, rw = 0, sw = 0;
        if (expanding.on) {
            const Real jun = in[7], unit = in[8], cbar = in[9];
            // A mapped face along (1, ..., 1) has no flux of +e: its one-sided values count as zero.
            const auto per_unit = [unit](Real flux) { return unit != 0 ? flux / unit : 0; };
            const Real un = per_unit(in[10]);
            // The compression indicator chi: 1 where the face is compressed ((u_A - u_B) . nu >= 0, nu pointing
            // from A to B), falling to 0 as the expansion rate reaches width x the mean sound speed.
            const Real expansion = -jun / std::abs(unit);
            if (expansion > 0) {
                const Real scale = expanding.width * cbar;
                chi = scale > 0 ? std::max<Real>(0, 1 - expansion / scale) : 0;
            }
            if (chi < 1) {
                // The upwind-biased values: from the left of the face (the upwind side of +e) with weight
                // theta(u_n), from the right with 1 - theta. s is reconstructed as a mixing ratio of rho, so
                // cells of equal specific entropy give s_w = sigma rho_w.
                const Real delta = expanding.switch_width * cbar;
                const Real theta = delta > 0 ? 0.5 * (1 + std::tanh(un / delta)) : (un >= 0 ? 1.0 : 0.0);
                rw = theta * per_unit(in[11]) - (1 - theta) * per_unit(in[12]);
                sw = theta * per_unit(in[13]) - (1 - theta) * per_unit(in[14]);
                // The momentum defect of the blend is (1 - chi) (rho_w [mu] + s_w [T] - [p]): keep it below
                // defect_bound x the acoustic momentum flux rho c [u_n] of the expansion. At a contact
                // ([p] = 0 with jumps of mu and T) this returns the face to the Gibbs-Duhem values.
                const Real defect = std::abs(rw * dmu + sw * dT - (pA - pB));
                const Real budget = expanding.defect_bound * F.cr * cbar * expansion;
                if (!(budget > 0)) chi = 1;
                else if ((1 - chi) * defect > budget) chi = 1 - budget / defect;
            }
        }
        if (chi > 0) { // a fully expanding face needs no line integral
            detail::gibbs_duhem_integrals(*fluid, quadrature, F);
            detail::gibbs_duhem_correct(F);
        }
        Real rf = F.rf, sf = F.sf, jp = pA - pB;
        if (chi < 1) {
            rf = chi * rf + (1 - chi) * rw;
            sf = chi * sf + (1 - chi) * sw;
            // The energy flux of the bracket holds rho_f [mu] + s_f [T] in place of [p].
            jp = rf * dmu + sf * dT;
        }
        out[0] = rf;
        out[1] = sf;
        out[2] = 0.5 * (pA + pB);
        out[3] = jp;
        out[4] = chi;
    }
};

} // namespace

struct LiePoissonBracket::Quantity : AdvectedQuantity {
    std::shared_ptr<const declib::LieDerivative> L;
    declib::OpPtr T, TT; // w -> L_w a (frozen) and its pairing adjoint
    declib::OpPtr K;     // w -> P i_w a (frozen), the flux of T; of the densities of a step_limiter
    declib::OpPtr first_face, first_faceT; // the closed centered transport of build_first_faces() and its pairing adjoint
    bool measured = false; // its operators read the velocity over the measured width of the upwind switch
    bool smooth = false;   // a smooth upwind switch
};

struct LiePoissonBracket::OpenFace {
    int axis = 0, side = 0;
    std::size_t segment = 0;                       // DecContext::boundary_segments() index
    bool inflow = false;
    mutable bool have_ghost = false;
    std::unique_ptr<declib::Form> mask;            // 1 on the faces of this segment, 0 elsewhere (flux space)
    std::unique_ptr<State> ghost;                  // inflow: the exterior state (in the boundary cells)
    std::unique_ptr<Gradient> ghost_dH;            // and its energy gradient
    std::unique_ptr<State> inside;                 // the same with `open_condition: characteristic` or `open_values: faces`, in the domain
    std::unique_ptr<Gradient> inside_dH;
    std::unique_ptr<detail::OpenWaves> waves;      // `open_condition: characteristic`
    std::vector<detail::OpenValues> values;        // `open_values: faces`: of each density, then of m
    // With face velocities of order 4 the part of the boundary term beside the side, for each density and for m.
    std::vector<std::shared_ptr<const declib::StencilOperator>> density_rest;
    std::shared_ptr<const declib::StencilOperator> momentum_rest;
};

// The constants of boundary_expression(): the maps between cell and face values, the face geometry of the
// open faces (zero elsewhere), and the pairing signs and component maps that build the cell fields.
struct LiePoissonBracket::OpenGraph {
    declib::OpPtr dFT;                               // d^T : densities -> F
    std::unique_ptr<declib::Form> orient, mask;      // incidence; 1 on open faces with an area
    std::unique_ptr<declib::Form> area, inv_vol;     // |f| and 1/|cell| on open faces
    std::vector<std::unique_ptr<declib::Form>> nrm;  // n_b on open faces
    std::unique_ptr<declib::Form> sm;                // pairing signs of m
    std::vector<std::unique_ptr<declib::Form>> sq;   // of each quantity
    declib::OpPtr UtoM;                              // dual of m -> m, value by value
    std::vector<declib::OpPtr> qtoC;                 // dual of each quantity -> its space, value by value
    std::vector<declib::OpPtr> pick, put;            // component k of m <-> a density
    FormNodes graphs;                                // open_boundary()
};

LiePoissonBracket::LiePoissonBracket(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "transport", "per_variable", "momentum_advection", "coriolis", "density",
                       "mixing_ratios", "face_means", "expanding_faces", "point_jacobians", "step_limiter", "wall_cells", "coriolis_force", "open_condition", "open_values"});
    config_ = block;
    const auto fm = block.get<std::string>("face_means", "reconstruction");
    if (fm == "gibbs-duhem") gibbs_duhem_ = true;
    else if (fm != "reconstruction")
        throw ConfigError(block.child("face_means").path(), "must be reconstruction or gibbs-duhem");
    point_jacobians_ = point_jacobians_of(block);
    if (block.has("point_jacobians") && !gibbs_duhem_)
        throw ConfigError(block.child("point_jacobians").path(), "needs face_means: gibbs-duhem");
    if (block.has("expanding_faces") && !block.child("expanding_faces").is_null()) {
        const Config e = block.child("expanding_faces");
        if (!gibbs_duhem_) throw ConfigError(e.path(), "needs face_means: gibbs-duhem");
        e.expect_keys({"transport", "switch_width", "width", "defect_bound"});
        expanding_ = true;
        expanding_transport_ = e.child_or_empty("transport");
        if (!expanding_transport_.is_null()) {
            (void)make_transport_scheme(expanding_transport_); // validate now
            const auto rec = expanding_transport_.get<std::string>("reconstruction", "upwind");
            if (rec.starts_with("centered"))
                throw ConfigError(expanding_transport_.child("reconstruction").path(),
                                  "the face values of expanding faces need an upwind-biased reconstruction "
                                  "(any but the centered ones)");
            if (expanding_transport_.get<std::string>("upwind_switch", "sign") != "sign")
                throw ConfigError(expanding_transport_.child("upwind_switch").path(),
                                  "the bracket applies its own upwind switch here: set expanding_faces.switch_width");
            if (expanding_transport_.get<int>("velocity_order", 2) != 2)
                throw ConfigError(expanding_transport_.child("velocity_order").path(),
                                  "the face values multiply the centered face velocity: must be 2");
        }
        switch_width_ = e.get<Real>("switch_width", 0.05);
        if (!(switch_width_ >= 0)) throw ConfigError(e.child("switch_width").path(), "must not be negative");
        expanding_width_ = e.get<Real>("width", 0.1);
        if (!(expanding_width_ >= 0)) throw ConfigError(e.child("width").path(), "must not be negative");
        defect_bound_ = e.get<Real>("defect_bound", defect_bound_);
        if (!(defect_bound_ >= 0)) throw ConfigError(e.child("defect_bound").path(), "must not be negative");
    }
    const Config ratios = block.child_or_empty("mixing_ratios");
    if (!ratios.is_null() && !ratios.is_map() && !ratios.is_sequence()) {
        const std::string path = ratios.path();
        if (ratios.as<std::string>() != "entropy-conserving")
            throw ConfigError(path, "must be entropy-conserving or a map from variable names to {carrier, lower, upper}");
        if (ctx_->has_open_boundaries()) throw ConfigError(path, "entropy-conserving needs a mesh without open boundaries");
        if (gibbs_duhem_) throw ConfigError(path, "entropy-conserving does not combine with face_means: gibbs-duhem");
        entropy_ratios_ = true;
    }
    transport_ = TransportOptions(block, ctx_, {}, !entropy_ratios_);
    const auto adv = block.get<std::string>("momentum_advection", "adjoint-fiber");
    if (adv == "velocity-gradient") velocity_gradient_ = true;
    else if (adv != "adjoint-fiber")
        throw ConfigError(block.child("momentum_advection").path(), "must be adjoint-fiber or velocity-gradient");

    if (block.has("wall_cells") && !block.child("wall_cells").is_null()) {
        const auto cells = block.get<std::string>("wall_cells");
        if (cells != "corrected" && cells != "compatible")
            throw ConfigError(block.child("wall_cells").path(), "must be corrected or compatible");
        wall_cells_ = cells;
    }
    if (block.has("open_values") && !block.child("open_values").is_null()) {
        const auto values = block.get<std::string>("open_values");
        if (values != "cells" && values != "faces") throw ConfigError(block.child("open_values").path(), "must be cells or faces");
        if (!ctx_->has_open_boundaries())
            throw ConfigError(block.child("open_values").path(), "needs a transmissive or an inflow side in mesh.boundaries");
        open_values_ = values == "faces";
        if (*open_values_ && ctx_->stencil_width() < 2)
            throw ConfigError(block.child("open_values").path(), "faces needs mesh.stencil_width >= 2");
    }
    if (block.has("open_condition") && !block.child("open_condition").is_null()) {
        const auto condition = block.get<std::string>("open_condition");
        if (condition != "central" && condition != "characteristic")
            throw ConfigError(block.child("open_condition").path(), "must be central or characteristic");
        if (!ctx_->has_open_boundaries())
            throw ConfigError(block.child("open_condition").path(), "needs a transmissive or an inflow side in mesh.boundaries");
        characteristic_ = condition == "characteristic";
    }

    const int n = ctx_->dim();
    if (block.has("coriolis") && !block.child("coriolis").is_null()) {
        const Config c = block.child("coriolis");
        if (n == 1) throw ConfigError(c.path(), "the Coriolis force needs dim 2 or 3");
        if (n == 2) {
            coriolis_kind_ = 2;
            if (c.is_map()) f_profile_ = make_coefficient_field(c, *ctx_, Unit::one() / Unit::time());
            else f_value_ = ctx_->scaled(c.as<Real>(), Unit::one() / Unit::time());
        } else {
            if (!c.is_sequence() || c.size() != 3) throw ConfigError(c.path(), "in 3D give the vector 2 Omega as three numbers");
            coriolis_kind_ = 3;
            for (int a = 0; a < 3; ++a) two_omega_[a] = ctx_->scaled(c.at(a).as<Real>(), Unit::one() / Unit::time());
        }
    }
    if (block.has("coriolis_force") && !block.child("coriolis_force").is_null()) {
        const std::string force = block.get<std::string>("coriolis_force"), where = block.child("coriolis_force").path();
        if (force != "pointwise" && force != "balanced") throw ConfigError(where, "must be pointwise or balanced");
        if (coriolis_kind_ == 0) throw ConfigError(where, "needs coriolis");
        coriolis_force_ = force;
        balanced_coriolis_ = force == "balanced";
        if (balanced_coriolis_ && coriolis_kind_ != 2) throw ConfigError(where, "balanced needs dim 2");
        if (balanced_coriolis_ && ctx_->has_open_boundaries()) throw ConfigError(where, "balanced needs a mesh without open boundaries");
    }
    density_name_ = block.get<std::string>("density", "");
    if (const Config l = block.child_or_empty("step_limiter"); !l.is_null()) {
        if (gibbs_duhem_) throw ConfigError(l.path(), "does not combine with face_means: gibbs-duhem");
        limiter_ = std::make_unique<StepLimiter>(l);
    }
}

struct LiePoissonBracket::GibbsDuhem {
    const FluidHamiltonian* fluid = nullptr; // null in shallow water
    std::size_t irho = 0, is = 0;
    int n = 1;
    declib::SpacePtr C, F;
    declib::OpPtr G, GT;    // U -> F: w -> |f| (centered normal face velocity of w), and its transpose
    declib::OpPtr d, dT;    // F -> C and its transpose, the jump
    declib::OpPtr mean;     // C -> F: the face mean of point values
    declib::OpPtr UtoM;     // dual of m -> m, value by value
    std::vector<declib::OpPtr> pick, put;     // fiber component k of m <-> C
    std::map<std::size_t, declib::OpPtr> toC; // dual of rho or s -> C, value by value
    std::unique_ptr<declib::Form> vol;        // |cell| (held by G)
    declib::Expr volume, mask, sc, sm;        // |cell|, 1 on the faces inside the domain, the pairing signs of rho and m
    std::vector<declib::Expr> area;           // per component k: |f| nu_k, the flux of the unit field e_k
    // Expanding faces (`expanding_faces`): the bounded upwind-biased interior products of rho and of s as a
    // mixing ratio of rho with the unit fields +e and -e, which pick their left and right reconstructions, and
    // the flux of +e.
    std::unique_ptr<declib::Form> eplus, eminus;
    std::shared_ptr<const declib::InteriorProduct> ip_rho, ip_s;
    declib::Expr unit_flux;
    std::unique_ptr<declib::Form> chi; // the compression indicator of the last evaluation
    Real expanding_fraction = 0;
    FormNodes graphs;

    /// Keep chi and the mean of 1 - chi over the faces inside the domain.
    void keep(const declib::Form& indicator, Real interior_faces)
    {
        check(VecCopy(indicator.global_vec(), chi->global_vec()));
        const Real expanding = static_cast<Real>(indicator.space().global_size()) - sum(indicator);
        expanding_fraction = interior_faces > 0 ? expanding / interior_faces : 0;
    }
    Real interior_faces = 0;
};

// The densities carried by a face ratio times the mass flux of h: with entropy-conserving ratios (bind_entropy())
// or, inside a step, limited ones.
struct LiePoissonBracket::FaceRatios {
    const MoistShallowWaterEntropy* entropy = nullptr; // null without `mixing_ratios: entropy-conserving`
    std::size_t ih = 0;
    std::vector<const Quantity*> densities;          // those carried this way
    declib::SpacePtr C, F;
    declib::OpPtr K, KT;                             // w -> P i_w h (frozen) and its transpose
    declib::OpPtr d, dT, UtoM, toC;                  // toC: the dual of a density -> C, value by value
    declib::OpPtr mean;                              // C -> F: the face mean of point values
    std::unique_ptr<declib::Form> sc, sm;            // pairing signs of the densities and of m
};

/// The cell values of the face fluxes as expressions, brought to the faces: means and jumps, and the seven inputs of
/// GibbsDuhemFaceKernel.
struct LiePoissonBracket::FaceFields {
    declib::Expr rho, s, B, T;              // means (B the frozen gradient in rho)
    std::vector<declib::Expr> u, m, jump_u; // per component
    std::vector<declib::Expr> kernel;
};

LiePoissonBracket::~LiePoissonBracket() = default;

std::vector<StateVariable> LiePoissonBracket::variables() const
{
    const int n = ctx_->dim();
    StateVariable m;
    m.name = "m";
    m.type = declib::FormType{n, declib::Orientation::Twisted, declib::Bundle::cotangent(n, declib::Orientation::Straight)};
    m.role = Role::Momentum;
    m.dH_name = "u";
    return {m};
}

void LiePoissonBracket::bind(const VariableSet& vars)
{
    vars_ = &vars;
    im_ = vars.index("m");
    M_ = vars.space("m");
    U_ = vars.dual_space("m");
    u_frozen_ = std::make_unique<declib::Form>(U_->zeros());
    m_frozen_ = std::make_unique<declib::Form>(M_->zeros());
    // Shallow water: a smooth upwind switch, whose width initialized() takes from the initial state. The operators read the
    // velocity for the upwind sides alone, so they get it divided by the width and their scheme has width 1: the
    // generated kernels do not depend on the width.
    if (vars.contains("h")) transport_.measure_switch_width();
    u_sides_ = std::make_unique<declib::Form>(U_->zeros());
    inverse_width_ = std::make_unique<declib::Form>(U_->zeros());
    inverse_width_->fill(1);
    measured_m_ = transport_.measured_width("m");
    smooth_m_ = has_smooth_switch(transport_.scheme("m"));

    // On a bounded mesh every boundary face is closed: the transport fluxes
    // are projected onto the faces inside the domain.
    const auto regions = ctx_->boundary_regions();
    const bool bounded = !regions.empty();

    // DecLib++'s Lie derivative L_u on a space, and its derivative in the vector field at the frozen form. The
    // derivative of a smooth upwind switch is left out: the transport and the force then share the face values of the
    // scheme, and the graph is differentiable in the state.
    auto lie = [this](const declib::SpacePtr& space, const std::shared_ptr<const declib::ExtrusionScheme>& scheme,
                      declib::LieOptions options, const declib::Form& frozen, bool measured, const std::string& what) {
        try {
            auto L = declib::LieDerivative::create(velocity_of_sides(measured), space, scheme, options);
            auto T = L->vector_field_jacobian(frozen, declib::SwitchDerivative::Held);
            return std::make_pair(L, T);
        } catch (const declib::Error& e) {
            throw ConfigError(path_, what + ": " + e.what());
        }
    };
    // The closed transport w -> d P i_w a, frozen at (u, a), for a form a of degree n.
    auto closed = [this](const declib::SpacePtr& space,
                                   const std::shared_ptr<const declib::ExtrusionScheme>& scheme,
                                   const declib::Form& frozen, bool measured, const std::string& what,
                                   const declib::MixingRatio& mr = {}) {
        try {
            const auto [inside, K] = closed_flux(space, scheme, frozen, measured, mr);
            const auto& F = K->range();
            const declib::OpPtr d = F->type().bundle.is_trivial()
                                        ? declib::OpPtr(declib::ExteriorDerivative::create(F))
                                        : declib::OpPtr(declib::CovariantExteriorDerivative::create(F));
            return std::make_pair(d * inside, d * K);
        } catch (const declib::Error& e) {
            throw ConfigError(path_, what + ": " + e.what());
        }
    };

    // Advected quantities: every scalar form other than m. Their frozen
    // copies first, so that a density carried by another (a mixing ratio)
    // can hold its carrier's.
    for (std::size_t i = 0; i < vars.size(); ++i) {
        if (i == im_) continue;
        const auto& v = vars[i];
        if (v.role == Role::Diagnostic) continue; // a forcing's accumulator, not advected
        if (v.role == Role::Field || v.role == Role::Momentum || v.type.bundle.kind() != declib::BundleKind::Scalar)
            throw ConfigError(path_, "lie-poisson cannot advect '" + v.name + "' (only scalar forms)");
        Quantity q;
        q.index = i;
        q.name = v.name;
        q.density = v.type.degree == ctx_->dim() && v.type.orientation == declib::Orientation::Twisted;
        auto space = vars.space(v.name);
        q.frozen = std::make_unique<declib::Form>(space->zeros());
        quantities_.push_back(std::move(q));
    }
    if (ctx_->has_open_boundaries()) {
        // Unless given: what is best in shallow water there, and the values of the cells for the other models.
        if (!characteristic_) {
            characteristic_ = vars.contains("h");
            config_.note_default("open_condition", *characteristic_ ? "characteristic" : "central");
        }
        if (!open_values_) {
            open_values_ = vars.contains("h") && ctx_->stencil_width() >= 2;
            config_.note_default("open_values", *open_values_ ? "faces" : "cells");
        }
        build_open_boundaries(vars);
        if (*characteristic_) build_open_waves();
    }
    if (wall_cells_.empty()) {
        wall_cells_ = vars.contains("h") ? "corrected" : "compatible";
        config_.note_default("wall_cells", wall_cells_);
    } else if (gibbs_duhem_ && wall_cells_ == "corrected" && !vars.contains("h")) {
        throw ConfigError(path_ + ".wall_cells", "corrected combines with face_means: gibbs-duhem in shallow water only");
    }
    if (coriolis_kind_ && coriolis_force_.empty()) {
        balanced_coriolis_ = vars.contains("h") && coriolis_kind_ == 2 && !ctx_->has_open_boundaries();
        coriolis_force_ = balanced_coriolis_ ? "balanced" : "pointwise";
        config_.note_default("coriolis_force", coriolis_force_);
    }
    if (bounded) check_velocity_orders();
    if (bounded && wall_cells_ == "corrected") build_wall_cells(vars);

    // Momentum: A w = L_w m with the chosen fiber term, frozen at (u, m).
    declib::LieOptions mopt;
    mopt.fiber = velocity_gradient_ ? declib::LieFiber::Gradient : declib::LieFiber::Adjoint;
    const std::string mwhat = velocity_gradient_ ? "momentum_advection: velocity-gradient" : "momentum advection";
    // With walls the adjoint fiber term is that of the closed transport below. DecLib's own, not applied then, checks the spaces.
    std::tie(Lm_, A_) = lie(M_, bounded && !velocity_gradient_ ? declib::ExtrusionScheme::upwind() : transport_.scheme("m"), mopt, *m_frozen_,
                            measured_m_, mwhat);
    if (bounded) {
        const auto [Kc, K] = closed(M_, transport_.scheme("m"), *m_frozen_, measured_m_, mwhat);
        if (!across_walls_.empty()) {
            // The closed transport apart from the fiber term: it takes the velocity across_walls().
            Kc_ = Kc;
            KcT_ = Kc->pairing_adjoint();
            A_ = velocity_gradient_ ? A_ - K : nullptr;
        } else if (velocity_gradient_) A_ = A_ - K + Kc; // DecLib's fiber term, with the closed transport
        else A_ = Kc - Kc->pairing_adjoint();
    }
    if (A_) AT_ = A_->pairing_adjoint();
    if (velocity_gradient_ && !open_.empty()) build_open_gradient();
    const bool first_faces = bounded && !open_.empty() && velocity_order_ == 4;
    if (first_faces) {
        if (entropy_ratios_)
            throw ConfigError(path_ + ".transport.velocity_order", "order 4 with open boundaries does not combine with mixing_ratios: entropy-conserving");
        if (limiter_) throw ConfigError(path_ + ".step_limiter", "does not take transport.velocity_order: 4 with open boundaries");
        build_first_faces();
        first_face_m_ = closed(M_, declib::ExtrusionScheme::centered(), *m_frozen_, false, mwhat).first;
        first_face_mT_ = first_face_m_->pairing_adjoint();
    }

    std::vector<AdvectedQuantity*> advected;
    for (auto& q : quantities_) advected.push_back(&q);
    transport_.attach_carriers(advected);
    for (auto& q : quantities_) {
        auto space = vars.space(q.name);
        const std::string what = q.description();
        declib::LieOptions lo;
        lo.mixing_ratio = q.mixing;
        q.measured = transport_.measured_width(q.name);
        q.smooth = has_smooth_switch(transport_.scheme(q.name));
        std::tie(q.L, q.T) = lie(space, transport_.scheme(q.name), lo, *q.frozen, q.measured, what);
        if (bounded && q.density) q.T = closed(space, transport_.scheme(q.name), *q.frozen, q.measured, what, q.mixing).first;
        q.TT = q.T->pairing_adjoint();
        if (first_faces) {
            q.first_face = closed(space, declib::ExtrusionScheme::centered(), *q.frozen, false, what).first;
            q.first_faceT = q.first_face->pairing_adjoint();
        }
    }
    if (limiter_) {
        std::vector<std::string> names;
        for (const auto& q : quantities_)
            if (q.density && q.name != "h") names.push_back(q.name);
        limiter_->bind(vars, names);
        build_face_ratios(path_ + ".step_limiter");
        // The unlimited fluxes, for the limiter alone.
        for (auto& q : quantities_) {
            if (!limiter_->find(q.index) || two_point(q)) continue;
            try {
                q.K = closed_flux(ratios_->C, transport_.scheme(q.name), *q.frozen, q.measured, q.mixing).first;
            } catch (const declib::Error& e) {
                throw ConfigError(path_, q.description() + ": " + e.what());
            }
        }
    }

    if (coriolis_kind_) {
        const int n = ctx_->dim();
        std::string rho = density_name_;
        if (rho.empty()) rho = vars.contains("h") ? "h" : "rho";
        if (!vars.contains(rho))
            throw ConfigError(path_ + ".density", "the Coriolis force needs the density variable '" + rho + "'");
        irho_ = vars.index(rho);
        const auto& rt = vars[irho_].type;
        if (!(rt.degree == n && rt.orientation == declib::Orientation::Twisted && rt.bundle.kind() == declib::BundleKind::Scalar))
            throw ConfigError(path_ + ".density", "'" + rho + "' is not a twisted scalar density");
        if (vars.space(rho)->local_size() * static_cast<std::size_t>(n) != M_->local_size())
            throw ConfigError(path_, "the density and the momentum do not share their cells (use twisted-on-primal)");
        // The graph's Coriolis term: the density copied to every momentum component times a rotation of w.
        const auto rspace = vars.space(rho);
        fiber_copy_ = declib::fiber_map(rspace, M_, std::vector<Scalar>(static_cast<std::size_t>(n), 1));
        f_rho_ = std::make_unique<declib::Form>(rspace->zeros());
        if (coriolis_kind_ == 2) {
            coriolis_rotation_ = declib::fiber_map(U_, M_, {0, 1, -1, 0});
        } else {
            const auto& O = two_omega_;
            // -(2 Omega x w), row by row.
            coriolis_rotation_ = declib::fiber_map(U_, M_, {0, O[2], -O[1], -O[2], 0, O[0], O[1], -O[0], 0});
            f_rho_->fill(1);
        }
        if (coriolis_kind_ == 2) {
            // f at the cell centers: a straight 0-form, the dual of the densities.
            auto centers = vars.space(rho)->dual_space();
            const ScalarField* prof = f_profile_.get();
            const Real value = f_value_;
            f_ = std::make_unique<declib::Form>(centers->from_function(
                [prof, value](std::span<const Real> x, std::span<Scalar> out) { out[0] = prof ? (*prof)(x) : value; }));
            check(VecCopy(f_->global_vec(), f_rho_->global_vec()));
        }
        if (balanced_coriolis_) coriolis_faces_ = std::make_unique<detail::BalancedCoriolis>(U_, M_, rspace, *f_rho_, std::array<bool, 2>{ctx_->periodic()[0], ctx_->periodic()[1]},
                                                                                             transport_.block("m").get<int>("velocity_order", 2));
    }
}

std::pair<declib::OpPtr, declib::OpPtr> LiePoissonBracket::closed_flux(const declib::SpacePtr& space,
                                                                       const std::shared_ptr<const declib::ExtrusionScheme>& scheme,
                                                                       const declib::Form& frozen, bool measured,
                                                                       const declib::MixingRatio& ratio) const
{
    const auto flux = [&](const std::shared_ptr<const declib::ExtrusionScheme>& s) {
        const auto i = ratio.carrier ? declib::InteriorProduct::create(U_, space, s, ratio) : declib::InteriorProduct::create(U_, space, s);
        return declib::OpPtr(i->held_jacobian_left(velocity_of_sides(measured), frozen));
    };
    const declib::OpPtr K = flux(scheme);
    const auto regions = ctx_->boundary_regions();
    if (regions.empty()) return {K, K};
    const auto& F = K->range();
    const declib::OpPtr P = declib::boundary_projection(F, regions);
    if (!entry_faces_ || scheme->stencil_width() < 2) return {P * K, K};
    // The mean of two cells in the first face behind an inflow side, see entry_faces_.
    declib::Form first = F->zeros(), others = F->zeros();
    declib::fiber_map(F_, F, std::vector<Scalar>(static_cast<std::size_t>(F->type().bundle.rank()), 1))->apply(*entry_faces_, first);
    others.fill(1).axpy(-1, first);
    const declib::OpPtr mean = flux(declib::ExtrusionScheme::centered(scheme->options().velocity_order));
    return {P * (declib::diagonal(std::move(others)) * K + declib::diagonal(std::move(first)) * mean), K};
}

void LiePoissonBracket::prepare(const State& x, const Gradient& frozen) const
{
    across_walls(across_walls_, frozen[im_], *u_frozen_);
    VecPointwiseMult(u_sides_->global_vec(), inverse_width_->global_vec(), u_frozen_->global_vec());
    VecCopy(x[im_].global_vec(), m_frozen_->global_vec());
    for (const auto& q : quantities_) VecCopy(x[q.index].global_vec(), q.frozen->global_vec());
}

void LiePoissonBracket::across_walls(const std::vector<std::shared_ptr<const declib::StencilOperator>>& maps, const declib::Form& w,
                                     declib::Form& out)
{
    VecCopy(w.global_vec(), out.global_vec());
    for (const auto& map : maps) {
        const declib::Form in = out.copy();
        map->apply({&in}, out);
    }
}

const declib::Form& LiePoissonBracket::velocity_of_sides(bool measured) const { return measured ? *u_sides_ : *u_frozen_; }

std::pair<declib::Form*, declib::Expr> LiePoissonBracket::sides(bool measured, const declib::Expr& u) const
{
    if (!measured) return {u_frozen_.get(), u};
    return {u_sides_.get(), declib::valuewise::multiply(declib::Expr::parameter(*inverse_width_, "1/switch width"), u)};
}

const LiePoissonBracket::Quantity& LiePoissonBracket::quantity(std::size_t var) const
{
    for (const auto& q : quantities_)
        if (q.index == var) return q;
    throw Error("lie-poisson: variable " + std::to_string(var) + " is not advected");
}

bool LiePoissonBracket::two_point(const Quantity& q) const { return entropy_ratios_ && q.density && q.name != "h"; }

void LiePoissonBracket::bind_entropy(const Entropy& S)
{
    if (!entropy_ratios_) return;
    const std::string path = path_ + ".mixing_ratios";
    const auto* entropy = &moist_entropy(&S, path, "entropy-conserving");
    if (!ratios_) build_face_ratios(path);
    ratios_->entropy = entropy;
}

void LiePoissonBracket::build_face_ratios(const std::string& path)
{
    ratios_ = std::make_unique<FaceRatios>();
    auto& t = *ratios_;
    t.ih = vars_->index("h");
    for (const auto& q : quantities_)
        if (two_point(q) || (limiter_ && limiter_->find(q.index))) t.densities.push_back(&q);
    t.C = vars_->space("h");
    const bool measured = quantity(t.ih).measured;
    try {
        t.K = closed_flux(t.C, transport_.scheme("h"), *quantity(t.ih).frozen, measured, {}).first;
        t.F = t.K->range();
        t.KT = declib::transpose(t.K);
        t.d = declib::ExteriorDerivative::create(t.F);
        t.dT = declib::transpose(t.d);
        t.mean = face_mean_operator(t.C, t.F);
    } catch (const declib::Error& e) {
        throw ConfigError(path, e.what());
    }
    t.UtoM = declib::layout_identity(U_, M_);
    t.toC = declib::layout_identity(vars_->dual_space("h"), t.C);
    const auto signs = [](const declib::SpacePtr& space) {
        auto f = std::make_unique<declib::Form>(space->zeros());
        Vec s = declib::TopologicalPairing::signs(*space);
        check(VecCopy(s, f->global_vec()));
        check(VecDestroy(&s));
        return f;
    };
    t.sc = signs(t.C);
    t.sm = signs(M_);
}

declib::Expr LiePoissonBracket::two_point_ratio(const Quantity& q, const StateExprs& x) const
{
    const auto& t = *ratios_;
    if (!t.entropy) throw ConfigError(path_ + ".mixing_ratios", "entropy-conserving needs the entropy moist-shallow-water (model.entropy.type)");
    const declib::Expr s = declib::valuewise::divide(x.at(q.index), x.at(t.ih));
    const auto mean = [&t](const declib::Expr& c) { return (*t.mean)(c); };
    const auto jump = [&t](const declib::Expr& c) { return (*t.dT)(c); };
    if (q.name == "S") return t.entropy->entropy_conserving_buoyancy(s, mean, jump);
    return q.name == "Qv" ? t.entropy->vapour_edge_value(s, mean, jump) : mean(s);
}

void LiePoissonBracket::face_ratio_expression(const StateExprs& x, const GradientExprs& frozen, const GradientExprs& a,
                                              const LimitedRatios* limited, std::vector<declib::Expr>& out) const
{
    namespace vw = declib::valuewise;
    if (!ratios_) throw ConfigError(path_ + ".mixing_ratios", "entropy-conserving needs the entropy moist-shallow-water (model.entropy.type)");
    const auto& t = *ratios_;
    const std::vector<std::pair<declib::Form*, declib::Expr>> at{
        sides(quantity(t.ih).measured, across_walls(limited && !quantity(t.ih).smooth ? limited->side : frozen.at(im_))), {quantity(t.ih).frozen.get(), x.at(t.ih)}};
    const declib::Expr w = across_walls(a.at(im_));
    const declib::Expr mass_flux = w ? declib::frozen_apply(t.K, at, w, "mass flux") : declib::Expr{};
    const declib::Expr sc = declib::Expr::constant(t.sc->copy(), "pairing signs of h");
    std::vector<declib::Expr> force; // sigma_a d^T B_a on the faces
    for (const Quantity* q : t.densities) {
        // The limited ratio of a bounded stage, or the entropy-conserving one.
        const bool bounded = limited && limited->of.count(q->index);
        if (!bounded && !two_point(*q)) continue;
        const declib::Expr sigma = bounded ? limited->of.at(q->index) : two_point_ratio(*q, x);
        if (w) {
            const declib::Expr e = -(*t.d)(vw::multiply(sigma, mass_flux));
            out[q->index] = out[q->index] ? out[q->index] + e : e;
        }
        if (a.at(q->index))
            force.push_back(vw::multiply(sigma, (*t.dT)(vw::multiply((*t.toC)(a.at(q->index)), sc))));
    }
    if (force.empty()) return;
    const declib::Expr e = vw::multiply((*t.UtoM)(across_walls(declib::frozen_apply(t.KT, at, sum_of_terms(force, t.F), "diamond of the densities"))),
                                        declib::Expr::constant(t.sm->copy(), "pairing signs of m"));
    out[im_] = out[im_] ? out[im_] + e : e;
}

std::vector<declib::Expr> LiePoissonBracket::stage_expression(StageGraph& stage, const StateExprs& x, const GradientExprs& g) const
{
    const auto& t = *ratios_;
    const declib::Expr u = across_walls(g.at(im_));
    LimitedRatios limited;
    limited.side = stage.held(g.at(im_), "velocity of the sides");
    const declib::Expr held = across_walls(limited.side);
    declib::Form ones = U_->zeros();
    ones.fill(1);
    const declib::Expr one = declib::Expr::constant(std::move(ones), "1");
    const std::vector<std::pair<declib::Form*, declib::Expr>> at{sides(quantity(t.ih).measured, quantity(t.ih).smooth ? u : held),
                                                                    {quantity(t.ih).frozen.get(), x.at(t.ih)}};
    StepLimiter::Fluxes f{declib::frozen_apply(t.K, at, u, "mass flux"), declib::frozen_apply(t.K, at, one, "mass flux"), {}, {}};
    for (const auto& l : limiter_->densities()) {
        const Quantity& q = quantity(l.index);
        if (two_point(q)) {
            const declib::Expr sigma = two_point_ratio(q, x);
            f.flux.push_back(declib::valuewise::multiply(sigma, f.mass));
            f.units.push_back(declib::valuewise::multiply(sigma, f.unit));
            continue;
        }
        auto c = q.coefficients(x);
        c.insert(c.begin(), sides(q.measured, l.active && !q.smooth ? held : u));
        f.flux.push_back(declib::frozen_apply(q.K, c, u, "flux of " + q.name));
        f.units.push_back(declib::frozen_apply(q.K, c, one, "flux of " + q.name));
    }
    if (open_.empty()) {
        limited.of = limiter_->ratios(stage, f);
        return tendency(x, g, g, &limited);
    }
    (void)open_terms(x, g, &f.open, nullptr);
    std::map<std::size_t, declib::Expr> rates;
    limited.of = limiter_->ratios(stage, f, &rates);
    std::vector<declib::Expr> out = tendency(x, g, g, &limited);
    const std::vector<declib::Expr> through = open_terms(x, g, &f.open, &rates);
    for (std::size_t i = 0; i < out.size(); ++i)
        if (through[i]) out[i] = out[i] ? out[i] + through[i] : through[i];
    return out;
}

void LiePoissonBracket::transport(std::size_t var, const declib::Form& w, declib::Form& out) const
{
    if (two_point(quantity(var))) throw Error("lie-poisson: transport() has no entropy-conserving ratios");
    const auto& q = quantity(var);
    if (across_walls_.empty() || !q.density) return q.T->apply(w, out);
    declib::Form v = U_->zeros();
    across_walls(across_walls_, w, v);
    q.T->apply(v, out);
}

void LiePoissonBracket::diamond(std::size_t var, const declib::Form& B, declib::Form& out) const
{
    if (two_point(quantity(var))) throw Error("lie-poisson: diamond() has no entropy-conserving ratios");
    const auto& q = quantity(var);
    q.TT->apply(B, out);
    if (across_walls_.empty() || !q.density) return;
    const declib::Form force = out.copy();
    across_walls(across_walls_m_, force, out);
}

std::vector<declib::Expr> LiePoissonBracket::expression(const StateExprs& x, const GradientExprs& frozen,
                                                         const GradientExprs& a) const
{
    return tendency(x, frozen, a, nullptr);
}

std::vector<declib::Expr> LiePoissonBracket::tendency(const StateExprs& x, const GradientExprs& frozen, const GradientExprs& a,
                                                      const LimitedRatios* limited) const
{
    namespace vw = declib::valuewise;
    std::vector<declib::Expr> out(x.size());
    auto add = [&out](std::size_t i, const declib::Expr& e) { out[i] = out[i] ? out[i] + e : e; };
    const declib::Expr& w = a.at(im_);
    // The operators read the frozen velocity and the frozen state; the nodes copy them in before every use.
    // A bounded stage holds the sides of the momentum and of the densities with a force, so that its sweeps settle. A smooth
    // switch does not jump and is not held.
    const declib::Expr &flow = frozen.at(im_), &held = limited ? limited->side : flow;
    const declib::Expr v = across_walls(w), flow_v = across_walls(flow), held_v = limited ? across_walls(held) : flow_v;
    const auto u = sides(measured_m_, smooth_m_ ? flow_v : held_v);
    const std::pair<declib::Form*, declib::Expr> m{m_frozen_.get(), x.at(im_)};
    if (w) {
        if (velocity_gradient_) {
            // 1/2 (A - A^+) w: the skew part of the Lie derivative with the velocity-gradient fiber term.
            add(im_, -0.5 * declib::frozen_apply(A_, {u, m}, w, "momentum advection") +
                         0.5 * declib::frozen_apply(AT_, {u, m}, w, "momentum advection adjoint"));
            if (open_gradient_) add(im_, (*open_gradient_)({w, x.at(im_)}));
        } else if (A_) {
            add(im_, -declib::frozen_apply(A_, {u, m}, w, "momentum advection"));
        }
        if (Kc_) {
            const Real weight = velocity_gradient_ ? 0.5 : 1.0;
            add(im_, -weight * declib::frozen_apply(Kc_, {u, m}, v, "momentum transport"));
            add(im_, weight * across_walls(declib::frozen_apply(KcT_, {u, m}, w, "momentum transport adjoint")));
        }
    }
    if (first_face_m_) first_face_expression(x, flow, a, out);
    if (entropy_ratios_ || limited) face_ratio_expression(x, frozen, a, limited, out);
    for (const auto& q : quantities_) {
        if (two_point(q) || (limited && limited->of.count(q.index))) continue;
        auto c = q.coefficients(x);
        const bool holds = (q.name == "h" || q.name == "S") && !q.smooth;
        c.insert(c.begin(), sides(q.measured, holds ? held_v : flow_v));
        if (w) add(q.index, -declib::frozen_apply(q.T, c, q.density ? v : w, "transport of " + q.name));
        if (a.at(q.index)) {
            const declib::Expr force = declib::frozen_apply(q.TT, c, a.at(q.index), "diamond of " + q.name);
            add(im_, q.density ? across_walls(force) : force);
        }
    }
    if (gd_) gibbs_duhem_expression(x, frozen, a, out);
    if (coriolis_faces_ && w) {
        add(im_, across_walls((*coriolis_faces_)(x.at(irho_), v)));
    } else if (coriolis_kind_ && w) {
        const declib::Expr rf =
            vw::multiply(x.at(irho_), declib::Expr::constant(f_rho_->copy(), coriolis_kind_ == 2 ? "f" : "1"));
        add(im_, vw::multiply((*fiber_copy_)(rf), (*coriolis_rotation_)(w)));
    }
    return out;
}

void LiePoissonBracket::gibbs_duhem_expression(const StateExprs& x, const GradientExprs& frozen,
                                               const GradientExprs& a, std::vector<declib::Expr>& out) const
{
    namespace vw = declib::valuewise;
    auto& g = *gd_;
    const int n = g.n;
    auto add = [&out](std::size_t i, const declib::Expr& e) { out[i] = out[i] ? out[i] + e : e; };
    const std::size_t ir = g.irho, is = g.is, im = im_;
    // The face values rho_f - mean(rho), s_f - mean(s) and rho_f u_k - mean(m_k) as a graph of the state and
    // the gradient: the point values of the cells, their face means and jumps, and the Gibbs-Duhem node.
    // In shallow water rho = h, s = S and p = hS/2: the means of h and S satisfy the identity, and the momentum
    // alone gets another face value.
    const FaceFields q = face_fields(x, frozen);
    const auto differences = [&](const declib::Expr& rf, const declib::Expr& sf) {
        std::vector<declib::Expr> delta(2);
        if (g.fluid) delta = {vw::multiply(g.mask, rf - q.rho), vw::multiply(g.mask, sf - q.s)};
        for (std::size_t k = 0; k < q.u.size(); ++k) delta.push_back(vw::multiply(g.mask, vw::multiply(rf, q.u[k]) - q.m[k]));
        return delta;
    };
    std::vector<declib::Expr> delta;
    if (!g.fluid) {
        delta = differences(q.rho, q.s);
    } else if (!expanding_) {
        const auto faces = point_nodes("Gibbs-Duhem face values", q.kernel,
                                       PointLayout{std::vector<int>(q.kernel.size(), 1), {g.F, g.F}, {1, 1}, point_jacobians_},
                                       GibbsDuhemFaceKernel{g.fluid, {gd_adaptive_jump, gd_quadrature_tol, gd_max_depth}});
        delta = differences(faces[0], faces[1]);
    } else {
        // Expanding faces blend in upwind-biased reconstructions with a compression switch: the face values
        // stay frozen coefficients of the state and the frozen gradient.
        const auto faces = face_fluxes(q, x, frozen);
        delta = differences(faces[0], faces[1]);
        delta.push_back(faces[4]);
        delta = frozen_values("Gibbs-Duhem face values", delta, [&g](const std::vector<const declib::Form*>& v) {
            g.keep(*v.back(), g.interior_faces);
        });
    }
    // a_t -= d(delta_a G w), m_k,t -= d(delta_m,k G w), and m_t += S G^T (sum_a delta_a d^T S_c B_a + sum_k
    // delta_m,k d^T S_m,k w_k), with S the pairing signs.
    const declib::Expr& w = a.at(im);
    const declib::Expr &sc = g.sc, &sm = g.sm;
    const declib::Expr Gw = w ? (*g.G)(across_walls(w)) : declib::Expr{};
    std::vector<declib::Expr> Y;
    const std::size_t dens[2] = {ir, is};
    for (int j = 0; j < 2; ++j) {
        const declib::Expr& dj = delta[static_cast<std::size_t>(j)];
        if (!dj) continue;
        if (Gw) add(dens[j], -(*g.d)(vw::multiply(dj, Gw)));
        if (a.at(dens[j])) Y.push_back(vw::multiply(dj, (*g.dT)(vw::multiply((*g.toC.at(dens[j]))(a.at(dens[j])), sc))));
    }
    if (w) {
        const declib::Expr sw = vw::multiply((*g.UtoM)(w), sm);
        for (int k = 0; k < n; ++k) {
            const declib::Expr& dk = delta[2 + static_cast<std::size_t>(k)];
            add(im, -(*g.put[static_cast<std::size_t>(k)])((*g.d)(vw::multiply(dk, Gw))));
            Y.push_back(vw::multiply(dk, (*g.dT)((*g.pick[static_cast<std::size_t>(k)])(sw))));
        }
    }
    if (!Y.empty()) add(im, across_walls(vw::multiply((*g.UtoM)((*g.GT)(sum_of_terms(Y, g.F))), sm)));
}

void LiePoissonBracket::bind_energy(const Hamiltonian& H)
{
    H_ = &H;
    if (!gibbs_duhem_) return;
    const auto* fluid = dynamic_cast<const FluidHamiltonian*>(&H);
    const bool shallow_water = dynamic_cast<const ThermalShallowWaterHamiltonian*>(&H) != nullptr;
    if (!shallow_water && (!fluid || !fluid->has_intensive_state()))
        throw ConfigError(path_ + ".face_means", "gibbs-duhem needs a shallow water Hamiltonian or a fluid one with an invertible "
                                                 "equation of state (compressible-euler)");
    if (shallow_water) {
        for (const char* key : {"expanding_faces", "point_jacobians"})
            if (config_.has(key)) throw ConfigError(path_ + "." + key, "not in shallow water");
        if (velocity_gradient_)
            throw ConfigError(path_ + ".momentum_advection", "face_means: gibbs-duhem needs adjoint-fiber in shallow water");
    }
    gd_ = std::make_unique<GibbsDuhem>();
    auto& g = *gd_;
    g.fluid = fluid;
    conservative_ = fluid && !velocity_gradient_;
    g.n = ctx_->dim();
    const std::string rname = shallow_water ? "h" : fluid->mass_variable(), sname = shallow_water ? "S" : fluid->entropy_variable();
    auto centered = [this](const std::string& name) {
        const Config b = transport_.block(name);
        return b.get<std::string>("reconstruction", "upwind") == "centered";
    };
    for (const auto& name : {rname, sname, std::string("m")})
        if (!centered(name))
            throw ConfigError(path_ + ".face_means", "gibbs-duhem replaces the centered face values: '" + name +
                                                         "' needs transport reconstruction: centered");
    for (const auto& q : quantities_) {
        if (q.name == rname) g.irho = q.index;
        if (q.name == sname) g.is = q.index;
    }
    if (!vars_->contains(rname) || !vars_->contains(sname))
        throw ConfigError(path_ + ".face_means", "gibbs-duhem: the mass or entropy density is not in the model");
    g.C = vars_->space(rname);
    const Config block = transport_.block(rname);
    try {
        const auto ip = declib::InteriorProduct::create(U_, g.C, make_transport_scheme(block));
        g.F = ip->range();
        g.d = declib::ExteriorDerivative::create(g.F);
        g.vol = std::make_unique<declib::Form>(g.C->zeros()); // fix_right() holds it by reference
        g.vol->fill(0).axpy(1, ctx_->cell_volumes());
        g.G = ip->fix_right(*g.vol);
        g.mean = face_mean_operator(g.C, g.F);
    } catch (const declib::Error& e) {
        throw ConfigError(path_ + ".face_means", e.what());
    }
    g.dT = declib::transpose(g.d);
    g.GT = declib::transpose(g.G);
    g.UtoM = declib::layout_identity(U_, M_);
    for (const std::size_t v : {g.irho, g.is}) g.toC[v] = declib::layout_identity(vars_->dual_space((*vars_)[v].name), g.C);
    for (int k = 0; k < g.n; ++k) {
        std::vector<Scalar> e(static_cast<std::size_t>(g.n), 0);
        e[static_cast<std::size_t>(k)] = 1;
        g.pick.push_back(declib::fiber_map(M_, g.C, e));
        g.put.push_back(declib::fiber_map(g.C, M_, e));
    }
    declib::Form mask = g.F->zeros();
    mask.fill(1);
    const auto regions = ctx_->boundary_regions();
    if (!regions.empty()) {
        declib::Form ones = g.F->zeros();
        ones.fill(1);
        declib::boundary_projection(g.F, regions)->apply(ones, mask);
    }
    g.interior_faces = sum(mask);
    const auto sm = pairing_signs(*M_);
    {
        // |f| nu_k on every face: the centered face flux of the unit vector field e_k.
        declib::Form one = g.C->zeros();
        one.fill(1);
        const auto MtoU = declib::layout_identity(M_, U_);
        auto area = detail::evaluated({&one, sm.get()}, [&](const std::vector<declib::Expr>& v) {
            std::vector<declib::Expr> flux;
            for (const auto& put : g.put) flux.push_back((*g.G)((*MtoU)(declib::valuewise::multiply((*put)(v[0]), v[1]))));
            return flux;
        });
        for (auto& a : area) g.area.push_back(declib::Expr::constant(std::move(a), "|f| nu"));
    }
    g.volume = declib::Expr::constant(g.vol->copy(), "|cell|");
    g.mask = declib::Expr::constant(std::move(mask), "interior faces");
    g.sc = declib::Expr::constant(pairing_signs(*g.C)->copy(), "pairing signs of rho");
    g.sm = declib::Expr::constant(sm->copy(), "pairing signs of m");
    if (expanding_) {
        if (velocity_gradient_)
            throw ConfigError(path_ + ".expanding_faces", "needs momentum_advection: adjoint-fiber");
        const Config& t = expanding_transport_;
        try {
            std::shared_ptr<const declib::ExtrusionScheme> scheme;
            if (t.is_null()) {
                declib::ExtrusionOptions opt;
                opt.reconstruction = declib::Reconstruction::WENO5;
                opt.bound = declib::FaceBound::Positive;
                opt.ratio_neighbourhood = declib::RatioNeighbourhood::Axis; // as the default of a transport block
                scheme = declib::ExtrusionScheme::create(opt);
            } else {
                scheme = make_transport_scheme(t);
            }
            declib::MixingRatio mr;
            mr.carrier = quantity(g.irho).frozen.get();
            // +e and -e: the unit fields along every axis, whose upwind sides are the two cells of each face.
            g.eplus = std::make_unique<declib::Form>(U_->zeros());
            check(VecCopy(sm->global_vec(), g.eplus->global_vec()));
            g.eminus = std::make_unique<declib::Form>(U_->zeros());
            g.eminus->axpy(-1, *g.eplus);
            g.ip_rho = declib::InteriorProduct::create(U_, g.C, scheme);
            g.ip_s = declib::InteriorProduct::create(U_, g.C, scheme, mr);
        } catch (const declib::Error& e) {
            throw ConfigError(path_ + ".expanding_faces" + (t.is_null() ? "" : ".transport"), e.what());
        }
        declib::Form unit = g.F->zeros();
        g.G->apply(*g.eplus, unit);
        g.unit_flux = declib::Expr::constant(std::move(unit), "flux of +e");
        g.chi = std::make_unique<declib::Form>(g.F->zeros());
        g.chi->fill(1);
    }
}

const declib::Form* LiePoissonBracket::compression_indicator() const noexcept
{
    return gd_ && expanding_ ? gd_->chi.get() : nullptr;
}

LiePoissonBracket::FaceFields LiePoissonBracket::face_fields(const StateExprs& x, const GradientExprs& frozen) const
{
    namespace vw = declib::valuewise;
    const auto& g = *gd_;
    const auto gradient = [&](std::size_t i) { return or_zero(frozen.at(i), vars_->dual_space((*vars_)[i].name)); };
    // Cell point values: rho, s, m_k and, from the frozen gradient, u_k, B, mu = B + |u|^2 / 2, T.
    const declib::Expr rho = vw::divide(x.at(g.irho), g.volume), s = vw::divide(x.at(g.is), g.volume);
    const declib::Expr B = vw::multiply((*g.toC.at(g.irho))(gradient(g.irho)), g.sc),
                       T = vw::multiply((*g.toC.at(g.is))(gradient(g.is)), g.sc),
                       su = vw::multiply((*g.UtoM)(gradient(im_)), g.sm);
    FaceFields q;
    declib::Expr u2;
    for (const auto& pick : g.pick) {
        const declib::Expr u = (*pick)(su), uu = vw::multiply(u, u);
        u2 = u2 ? u2 + uu : uu;
        q.u.push_back((*g.mean)(u));
        q.jump_u.push_back((*g.dT)(u));
        q.m.push_back((*g.mean)(vw::divide((*pick)(x.at(im_)), g.volume)));
    }
    const declib::Expr mu = B + 0.5 * u2;
    q.rho = (*g.mean)(rho);
    q.s = (*g.mean)(s);
    q.B = (*g.mean)(B);
    q.T = (*g.mean)(T);
    q.kernel = {(*g.mean)(mu), (*g.dT)(mu), q.T, (*g.dT)(T), q.rho, (*g.dT)(rho), g.mask};
    return q;
}

std::vector<declib::Expr> LiePoissonBracket::face_fluxes(const FaceFields& q, const StateExprs& x,
                                                         const GradientExprs& frozen) const
{
    namespace vw = declib::valuewise;
    const auto& g = *gd_;
    std::vector<declib::Expr> in = q.kernel;
    if (expanding_) {
        in.push_back(normal_jump(q));
        in.push_back(g.unit_flux);
        const declib::Expr c2 = g.fluid->thermodynamics_nodes(x, point_jacobians_)[2]; // the squared sound speed
        in.push_back((*g.mean)(vw::sqrt(vw::max(c2, 0.0))));
        in.push_back((*g.G)(or_zero(frozen.at(im_), U_)));
        // The reconstructions of rho and s from the two sides of every face.
        const declib::Expr e[2] = {declib::Expr::constant(g.eplus->copy(), "+e"), declib::Expr::constant(g.eminus->copy(), "-e")};
        for (const auto& side : e) in.push_back((*g.ip_rho)(side, x.at(g.irho)));
        for (const auto& side : e) in.push_back(g.ip_s->with_carrier(side, x.at(g.is), x.at(g.irho)));
    }
    const FaceFluxKernel kernel{g.fluid,
                                {gd_adaptive_jump, gd_quadrature_tol, gd_max_depth},
                                {expanding_, expanding_width_, switch_width_, defect_bound_}};
    return point_nodes("Gibbs-Duhem face fluxes", in,
                       PointLayout{std::vector<int>(in.size(), 1), std::vector<declib::SpacePtr>(5, g.F), std::vector<int>(5, 1)},
                       std::make_shared<const ValueKernelOf<FaceFluxKernel>>(kernel));
}

declib::Expr LiePoissonBracket::normal_jump(const FaceFields& q) const
{
    declib::Expr jump;
    for (std::size_t k = 0; k < q.jump_u.size(); ++k) {
        const declib::Expr t = declib::valuewise::multiply(q.jump_u[k], gd_->area[k]);
        jump = jump ? jump + t : t;
    }
    return jump;
}

bool LiePoissonBracket::conservative_fluxes(const State& x, const Gradient& frozen, std::vector<declib::Form>& flux) const
{
    if (!gd_ || !gd_->fluid) return false;
    if (velocity_gradient_)
        throw Error("lie-poisson: the conservative fluxes need momentum_advection: adjoint-fiber");
    auto& g = *gd_;
    const auto nc = static_cast<std::size_t>(g.n) + 2;
    const declib::MultiForm& y = g.graphs({&x, &frozen}, "conservative fluxes", [&](const std::vector<StateExprs>& v) {
        namespace vw = declib::valuewise;
        const FaceFields q = face_fields(v[0], v[1]);
        const auto f = face_fluxes(q, v[0], v[1]); // zero on boundary faces
        const declib::Expr &rf = f[0], &sf = f[1], &pbar = f[2], &jp = f[3];
        const declib::Expr U = (*g.G)(v[1][im_]), mass = vw::multiply(rf, U);
        std::vector<declib::Expr> out{mass};
        declib::Expr energy = q.B;
        for (std::size_t k = 0; k < q.u.size(); ++k) {
            energy = energy + vw::multiply(q.u[k], q.u[k]);
            out.push_back(vw::multiply(mass, q.u[k]) + vw::multiply(pbar, g.area[k]));
        }
        out.push_back(vw::multiply(mass, energy) + vw::multiply(vw::multiply(sf, q.T), U) -
                      0.25 * vw::multiply(normal_jump(q), jp));
        out.push_back(f[4]);
        return out;
    });
    if (flux.size() != nc) {
        flux.clear();
        for (std::size_t k = 0; k < nc; ++k) flux.push_back(g.F->zeros());
    }
    for (std::size_t k = 0; k < nc; ++k) check(VecCopy(y[k].global_vec(), flux[k].global_vec()));
    if (expanding_) g.keep(y[nc], g.interior_faces);
    return true;
}

void LiePoissonBracket::build_wall_cells(const VariableSet& vars)
{
    const int n = ctx_->dim();
    const auto un = static_cast<std::size_t>(n);
    const auto C = vars.space("h");
    const auto F = declib::InteriorProduct::create(U_, C, declib::ExtrusionScheme::upwind())->range();
    const auto d = declib::ExteriorDerivative::create(F);
    const std::vector<declib::Form> flux = detail::unit_fluxes(*F, n); // |f| nu_b
    // Per axis with walls the unit normal of the wall in the cells beside it, 0 in the others. A cell between two walls
    // of an axis has no face inside the domain across it, and gets 0 too.
    namespace vw = declib::valuewise;
    std::vector<declib::Expr> v;
    declib::Expr square, unit;
    for (std::size_t b = 0; b < un; ++b) {
        v.push_back(declib::Expr::argument(C, "v" + std::to_string(b)));
        square = square ? square + vw::multiply(v[b], v[b]) : vw::multiply(v[b], v[b]);
    }
    const declib::Expr inverse = vw::divide(vw::sqrt(square), vw::plus(square, std::numeric_limits<Real>::min())); // 0 where v is 0
    for (std::size_t b = 0; b < un; ++b) {
        std::vector<Real> component(un, 0);
        component[b] = 1;
        const declib::Expr along = (*declib::fiber_map(C, U_, component))(vw::multiply(v[b], inverse));
        unit = unit ? unit + along : along;
    }
    const auto normalize = declib::ComposedOperator::create({unit}, v, "wall normals");
    std::vector<declib::Form> cells;
    for (int b = 0; b < n; ++b) cells.push_back(C->zeros());
    const auto normal_of = [&](int a, const std::vector<int>& sides, bool open) {
        declib::Form ones = F->zeros(), walls = F->zeros();
        ones.fill(1);
        std::vector<declib::BoundaryRegion> faces;
        for (const int side : sides) faces.push_back(declib::BoundaryRegion::face(a, side == 0 ? declib::Side::Low : declib::Side::High));
        declib::boundary_projection(F, faces)->apply(ones, walls);
        VecAYPX(walls.global_vec(), -1.0, ones.global_vec());
        if (open) walls.fill(0);
        for (const auto& f : open_)
            if (f.axis == a && std::find(sides.begin(), sides.end(), f.side) != sides.end())
                VecAXPY(walls.global_vec(), open ? 1.0 : -1.0, f.mask->global_vec());
        for (std::size_t b = 0; b < un; ++b) {
            declib::Form out = F->zeros();
            VecPointwiseMult(out.global_vec(), walls.global_vec(), flux[b].global_vec());
            d->apply(out, cells[b]);
        }
        auto normal = std::make_shared<declib::Form>(U_->zeros());
        std::vector<const declib::Form*> in;
        for (const auto& c : cells) in.push_back(&c);
        normalize->apply(in, {normal.get()});
        return normal;
    };
    std::vector<std::shared_ptr<const declib::Form>> normals;
    if (velocity_order_ == 4) {
        build_fourth_order_wall_cells(normal_of);
        return;
    }
    for (int a = 0; a < n; ++a)
        if (!ctx_->periodic()[static_cast<std::size_t>(a)]) normals.push_back(normal_of(a, {0, 1}, false));
    const auto map = [&](const declib::SpacePtr& space) {
        return declib::StencilOperator::create(
            {space}, space,
            [n](declib::Stencil& s) {
                for (const unsigned cell : s.range_strata()) {
                    std::vector<declib::StencilValue> w;
                    for (int b = 0; b < n; ++b) w.push_back(s.read(0, cell, {0, 0, 0}, b));
                    auto out = w;
                    for (int k = 0; k < s.num_coefficients(); ++k) {
                        auto across = s.coefficient(k, cell) * w[0];
                        for (int b = 1; b < n; ++b) across += s.coefficient(k, cell, {0, 0, 0}, b) * w[static_cast<std::size_t>(b)];
                        for (int b = 0; b < n; ++b) out[static_cast<std::size_t>(b)] += s.coefficient(k, cell, {0, 0, 0}, b) * across;
                    }
                    for (int b = 0; b < n; ++b) s.assign(cell, out[static_cast<std::size_t>(b)], b);
                }
            },
            "wall cells", normals, with_kernels);
    };
    across_walls_ = {map(U_)};
    across_walls_m_ = {map(M_)};
}

void LiePoissonBracket::build_fourth_order_wall_cells(
    const std::function<std::shared_ptr<const declib::Form>(int axis, const std::vector<int>& sides, bool open)>& normal_of)
{
    // The rows are cells counted from the wall inward. Next to a wall DecLib++ takes the mean of two cells for the velocity through the
    // first face inside, (-1, 9, 9, -1) / 16 for the others, and leaves out the correction (1, -2, 1) / 24 along the faces in the first
    // row. Applied after 1 + across to the velocity across the wall, the first weights have columns that sum to 1 with their centre in the
    // cell; after 1 + along to the velocity along it, the second ones have columns and rows that sum to 1.
    // An open side is no wall for the velocity across it, whose weights build_open_faces() changes; the velocity along it is as at a wall.
    using Matrix = std::array<std::array<Real, 3>, 3>;
    static constexpr Matrix across{{{3.0 / 4, 0, -7.0 / 65}, {157.0 / 212, -17.0 / 265, -1.0 / 65}, {-101.0 / 212, 16.0 / 265, 0}}};
    static constexpr Matrix along{{{-1.0 / 25, 1.0 / 25, 0}, {0, 0, 0}, {0, 0, 0}}};
    const int n = ctx_->dim();
    const auto map = [n](const declib::SpacePtr& space, int axis, bool adjoint, const auto& normals) {
        return declib::StencilOperator::create(
            {space}, space,
            [n, axis, adjoint](declib::Stencil& s) {
                const auto entry = [adjoint](const Matrix& m, int row, int column) {
                    return m[static_cast<std::size_t>(adjoint ? column : row)][static_cast<std::size_t>(adjoint ? row : column)];
                };
                for (const unsigned cell : s.range_strata()) {
                    std::vector<declib::StencilValue> out;
                    for (int b = 0; b < n; ++b) out.push_back(s.read(0, cell, {0, 0, 0}, b));
                    for (int k = 0; k < s.num_coefficients(); ++k) { // the walls of the low and the high side, then the open faces
                        const int side = k % 2;
                        const bool wall = k < 2;
                        for (int row = 0; row < 3; ++row) {
                            const auto at = [&](int steps) { // inward from this cell
                                std::array<int, 3> o{0, 0, 0};
                                o[static_cast<std::size_t>(axis)] = side == 0 ? steps : -steps;
                                return o;
                            };
                            // The unit normal if the wall is `row` cells away from this one, else 0.
                            std::vector<declib::StencilValue> normal;
                            auto here = s.constant(0);
                            for (int b = 0; b < n; ++b) {
                                normal.push_back(s.coefficient(k, cell, at(-row), b));
                                here += normal.back() * normal.back();
                            }
                            for (int column = 0; column < 3; ++column) {
                                const Real a = wall ? entry(across, row, column) : 0, t = entry(along, row, column);
                                if (a == 0 && t == 0) continue;
                                auto component = s.constant(0);
                                for (int b = 0; b < n; ++b) component += normal[static_cast<std::size_t>(b)] * s.read(0, cell, at(column - row), b);
                                for (int b = 0; b < n; ++b) {
                                    auto& o = out[static_cast<std::size_t>(b)];
                                    o += (a - t) * normal[static_cast<std::size_t>(b)] * component;
                                    if (t != 0) o += t * here * s.read(0, cell, at(column - row), b);
                                }
                            }
                        }
                    }
                    for (int b = 0; b < n; ++b) s.assign(cell, out[static_cast<std::size_t>(b)], b);
                }
            },
            "wall cells of order 4", normals, with_kernels);
    };
    for (int a = 0; a < n; ++a) {
        if (ctx_->periodic()[static_cast<std::size_t>(a)]) continue;
        std::vector<std::shared_ptr<const declib::Form>> normals{normal_of(a, {0}, false), normal_of(a, {1}, false)};
        if (std::any_of(open_.begin(), open_.end(), [a](const auto& f) { return f.axis == a; }))
            for (const int side : {0, 1}) normals.push_back(normal_of(a, {side}, true));
        across_walls_.push_back(map(U_, a, false, normals));
        across_walls_m_.insert(across_walls_m_.begin(), map(M_, a, true, normals)); // in the opposite order: on a curved grid they do not commute
    }
}

void LiePoissonBracket::check_velocity_orders()
{
    const auto order = [this](const std::string& name) {
        const Config b = transport_.block(name);
        return b.is_null() ? 2 : b.get<int>("velocity_order", 2);
    };
    velocity_order_ = order("m");
    bool same = true;
    for (const auto& q : quantities_) same = same && order(q.name) == velocity_order_;
    if (velocity_order_ == 2 && same) return;
    const auto fail = [this](const std::string& why) {
        throw ConfigError(path_ + ".transport.velocity_order", "next to walls " + why);
    };
    if (!same) fail("the momentum and every advected quantity need the same order");
    if (velocity_order_ != 4) fail("it must be 2 or 4");
    if (wall_cells_ != "corrected") fail("order 4 needs wall_cells: corrected");
    if (ctx_->dim() == 3) fail("order 4 needs mesh.dim 1 or 2");
    for (int a = 0; a < ctx_->dim(); ++a)
        if (!ctx_->periodic()[static_cast<std::size_t>(a)] && ctx_->cells()[static_cast<std::size_t>(a)] < 6)
            fail("order 4 needs six cells between the walls");
}

declib::Expr LiePoissonBracket::across_walls(const declib::Expr& w) const
{
    if (!w) return w;
    declib::Expr e = w;
    for (const auto& map : w.space() == U_ ? across_walls_ : across_walls_m_) e = (*map)({e});
    return e;
}

void LiePoissonBracket::build_open_boundaries(const VariableSet& vars)
{
    const int n = ctx_->dim();
    std::string first_density;
    for (const auto& q : quantities_) {
        if (!q.density)
            throw ConfigError(path_, "open boundaries (mesh.boundaries transmissive or inflow) need every advected "
                                     "quantity to be a density; '" + q.name + "' is not");
        if (first_density.empty()) first_density = q.name;
    }
    if (first_density.empty()) throw ConfigError(path_, "open boundaries need at least one advected density");
    const auto C = vars.space(first_density);
    if (C->local_size() * static_cast<std::size_t>(n) != M_->local_size())
        throw ConfigError(path_, "open boundaries need the densities and m to share their cells (twisted-on-primal)");
    // Fluxes of the densities: the range of i_w on the density space.
    F_ = declib::InteriorProduct::create(U_, C, declib::ExtrusionScheme::upwind())->range();
    dF_ = declib::ExteriorDerivative::create(F_);
    auto g = std::make_unique<OpenGraph>();
    g->dFT = declib::transpose(dF_);
    g->orient = std::make_unique<declib::Form>(F_->zeros());
    {
        declib::Form ones = C->zeros();
        ones.fill(1);
        dF_->apply_transpose(ones, *g->orient);
    }
    // |f| nu_b on the faces, nu the face orientation.
    const std::vector<declib::Form> oriented = detail::unit_fluxes(*F_, n);
    for (const auto& seg : ctx_->boundary_segments()) {
        if (seg.type != BoundaryType::Transmissive && seg.type != BoundaryType::Inflow) continue;
        const int a = seg.axis, side = seg.side;
        OpenFace f;
        f.axis = a;
        f.side = side;
        f.segment = seg.index;
        f.inflow = seg.type == BoundaryType::Inflow;
        f.mask = std::make_unique<declib::Form>(detail::segment_faces(*ctx_, F_, seg));
        if (f.inflow) {
            f.ghost = std::make_unique<State>(vars.make_state());
            f.ghost_dH = std::make_unique<Gradient>(vars.make_gradient());
            if (*characteristic_ || *open_values_) {
                f.inside = std::make_unique<State>(vars.make_state());
                f.inside_dH = std::make_unique<Gradient>(vars.make_gradient());
            }
        }
        if (*open_values_) {
            for (const auto& q : quantities_) f.values.emplace_back(vars.space(q.name), ctx_->cell_volumes(), a, side == 0);
            f.values.emplace_back(M_, ctx_->cell_volumes(), a, side == 0);
        }
        if (f.inflow && *open_values_) {
            // The faces across which the cells of the whole side differ from the next ones, beside the cells of this segment.
            const auto jump = [&](const declib::Form& faces) {
                declib::Form at = F_->zeros(), cells = C->zeros(), out = F_->zeros();
                VecPointwiseMult(at.global_vec(), faces.global_vec(), g->orient->global_vec());
                dF_->apply(at, cells);
                dF_->apply_transpose(cells, out);
                return out;
            };
            declib::Form side_faces = F_->zeros(), product = F_->zeros();
            for (const auto* s : ctx_->segments(a, side)) side_faces.axpy(1, detail::segment_faces(*ctx_, F_, *s));
            const declib::Form of_side = jump(side_faces), of_segment = jump(*f.mask);
            VecPointwiseMult(product.global_vec(), of_side.global_vec(), of_segment.global_vec());
            if (!entry_faces_) entry_faces_ = std::make_unique<declib::Form>(F_->zeros());
            VecAbs(product.global_vec());
            VecPointwiseMax(entry_faces_->global_vec(), entry_faces_->global_vec(), product.global_vec());
        }
        open_.push_back(std::move(f));
    }
    if (entry_faces_) declib::boundary_projection(F_, ctx_->boundary_regions())->apply(entry_faces_->copy(), *entry_faces_);
    // The constants of boundary_expression(): with |f| nu_b and the incidence o = +-1 of a boundary face with its
    // cell, |f| = sqrt(sum_b (|f| nu_b)^2), the outward normal o nu and the volume of the cell inside.
    {
        std::vector<const declib::Form*> in{g->orient.get()};
        const declib::Form volumes = [&] {
            declib::Form v = C->zeros();
            v.fill(0).axpy(1, ctx_->cell_volumes());
            declib::Form f = F_->zeros();
            dF_->apply_transpose(v, f);
            return f;
        }();
        in.push_back(&volumes);
        for (const auto& f : oriented) in.push_back(&f);
        for (const auto& f : open_) in.push_back(f.mask.get());
        const auto un = static_cast<std::size_t>(n);
        auto geometry = detail::evaluated(in, [&](const std::vector<declib::Expr>& x) {
            using Values = std::vector<declib::StencilValue>;
            // The value where the face is open and has an area, 0 elsewhere.
            const auto on_open = [&](const char* name, std::function<declib::StencilValue(const Values&, const declib::StencilValue& area)> f) {
                return detail::formula(name, x, F_, [un, f = std::move(f)](const Values& v) {
                    namespace sm = declib::stencil_math;
                    auto area2 = v[2] * v[2], open = v[2 + un];
                    for (std::size_t b = 1; b < un; ++b) area2 += v[2 + b] * v[2 + b];
                    for (std::size_t k = 3 + un; k < v.size(); ++k) open += v[k];
                    const auto zero = v[0].stencil()->constant(0);
                    return sm::select(-open * area2, zero, f(v, sm::sqrt(area2)));
                });
            };
            std::vector<declib::Expr> y{
                on_open("open faces", [](const Values& v, const declib::StencilValue&) { return v[0].stencil()->constant(1); }),
                on_open("|f|", [](const Values&, const declib::StencilValue& area) { return area; }),
                on_open("1/|cell|", [](const Values& v, const declib::StencilValue&) { return 1.0 / (v[0] * v[1]); })};
            for (std::size_t b = 0; b < un; ++b)
                y.push_back(on_open("n", [b](const Values& v, const declib::StencilValue& area) { return v[0] * v[2 + b] / area; }));
            return y;
        });
        g->mask = std::make_unique<declib::Form>(std::move(geometry[0]));
        g->area = std::make_unique<declib::Form>(std::move(geometry[1]));
        g->inv_vol = std::make_unique<declib::Form>(std::move(geometry[2]));
        for (std::size_t b = 0; b < un; ++b) g->nrm.push_back(std::make_unique<declib::Form>(std::move(geometry[3 + b])));
    }
    g->sm = pairing_signs(*M_);
    for (const auto& q : quantities_) {
        g->sq.push_back(pairing_signs(*vars.space(q.name)));
        g->qtoC.push_back(declib::layout_identity(vars.dual_space(q.name), vars.space(q.name)));
    }
    g->UtoM = declib::layout_identity(U_, M_);
    for (int k = 0; k < n; ++k) {
        std::vector<Scalar> e(static_cast<std::size_t>(n), 0);
        e[static_cast<std::size_t>(k)] = 1;
        g->pick.push_back(declib::fiber_map(M_, C, e));
        g->put.push_back(declib::fiber_map(C, M_, e));
    }
    open_graph_ = std::move(g);
}

std::shared_ptr<const declib::Form> LiePoissonBracket::normals_beside(const OpenFace& face) const
{
    const int n = ctx_->dim();
    declib::Form f = F_->zeros();
    std::vector<declib::Form> parts;
    for (int b = 0; b < n; ++b) {
        VecPointwiseMult(f.global_vec(), face.mask->global_vec(), open_graph_->orient->global_vec());
        VecPointwiseMult(f.global_vec(), f.global_vec(), open_graph_->nrm[static_cast<std::size_t>(b)]->global_vec());
        declib::Form cells = dF_->range()->zeros();
        dF_->apply(f, cells);
        parts.push_back(std::move(cells));
    }
    std::vector<const declib::Form*> in;
    for (const auto& c : parts) in.push_back(&c);
    auto unit = std::make_shared<declib::Form>(U_->zeros());
    declib::StencilOperator::create(std::vector<declib::SpacePtr>(static_cast<std::size_t>(n), dF_->range()), U_, [n](declib::Stencil& s) {
        for (const unsigned cell : s.range_strata())
            for (int b = 0; b < n; ++b) s.assign(cell, s.read(b, cell), b);
    }, "normals beside open sides")->apply(in, *unit);
    return unit;
}

void LiePoissonBracket::build_open_waves()
{
    std::vector<declib::SpacePtr> densities, derivatives;
    std::size_t mass = quantities_.size();
    for (std::size_t i = 0; i < quantities_.size(); ++i) {
        densities.push_back(vars_->space(quantities_[i].name));
        derivatives.push_back(vars_->dual_space(quantities_[i].name));
        if (quantities_[i].name == (vars_->contains("h") ? "h" : "rho")) mass = i;
    }
    if (mass == quantities_.size()) throw ConfigError(path_ + ".open_condition", "characteristic needs the density h or rho");
    for (auto& face : open_)
        face.waves = std::make_unique<detail::OpenWaves>(M_, densities, derivatives, mass, normals_beside(face), ctx_->cell_volumes(),
                                                         face.axis, face.side == 0, face.inflow);
}

void LiePoissonBracket::build_first_faces()
{
    // Across an open side the difference of w, counted inward, is that of order 4 with one more exterior value 2 w_g - w_0:
    //     (-8 w_g - w_0 + 10 w_1 - w_2) / 16 in the first cell,  (w_g - 10 w_0 + 10 w_2 - w_3) / 16 in the second one,
    // the same for the transport and for the force, and exact for linear w. So the two directions of a wave share one operator, what a
    // side sends back of it vanishes with the cell width, and a force in balance stays so. The bracket has the part that is skew but for
    // the flux of the first cell: (8, 9, -1) / 16 for the velocity through the first face inside, where DecLib++ has the mean of two
    // cells. The change (0, 1, -1) / 16 is the mean over that face of (w_1 - w_2) / 8 in the first cell and 0 in the others.
    // The rest, (w_1 - w_0) / 16 in the first cell and (w_g - w_0) / 16 in the second, belongs to the boundary term.
    const int n = ctx_->dim();
    std::vector<std::shared_ptr<const declib::Form>> normals;
    std::vector<std::pair<int, int>> sides;
    for (const auto& face : open_) {
        normals.push_back(normals_beside(face));
        sides.emplace_back(face.axis, face.side);
    }
    const auto map = [&](const declib::SpacePtr& space, bool adjoint) {
        return declib::StencilOperator::create(
            {space}, space,
            [n, sides, adjoint](declib::Stencil& s) {
                static constexpr std::array<Real, 3> weights{0, 1.0 / 8, -1.0 / 8};
                for (const unsigned cell : s.range_strata()) {
                    std::vector<declib::StencilValue> out(static_cast<std::size_t>(n), s.constant(0));
                    for (int k = 0; k < s.num_coefficients(); ++k)
                        for (const int row : {1, 2}) {
                            const auto [axis, side] = sides[static_cast<std::size_t>(k)];
                            // From the first cell to the one `row` cells inside, or from that one back to the first.
                            std::array<int, 3> to{0, 0, 0}, first{0, 0, 0};
                            to[static_cast<std::size_t>(axis)] = (side == 0) != adjoint ? row : -row;
                            if (adjoint) first = to;
                            auto through = s.constant(0);
                            for (int b = 0; b < n; ++b) through += s.coefficient(k, cell, first, b) * s.read(0, cell, to, b);
                            for (int b = 0; b < n; ++b)
                                out[static_cast<std::size_t>(b)] += weights[static_cast<std::size_t>(row)] * s.coefficient(k, cell, first, b) * through;
                        }
                    for (int b = 0; b < n; ++b) s.assign(cell, out[static_cast<std::size_t>(b)], b);
                }
            },
            "first faces inside open sides", normals, with_kernels);
    };
    first_faces_ = map(U_, false);
    first_faces_m_ = map(M_, true);

    const auto nq = static_cast<int>(quantities_.size());
    const Real weight = velocity_gradient_ ? 0.5 : 1.0; // of the terms with m in the bracket's transport and its adjoint
    std::vector<const declib::Form*> geometry{open_graph_->area.get(), open_graph_->inv_vol.get(), open_graph_->orient.get()};
    for (const auto& f : open_graph_->nrm) geometry.push_back(f.get());
    for (auto& face : open_) {
        // |f| n over the volume of the cell, in the cells beside the open faces.
        std::vector<declib::Form> parts;
        std::vector<const declib::Form*> in;
        for (int b = 0; b < n; ++b) {
            declib::Form f = F_->zeros(), cells = dF_->range()->zeros();
            VecCopy(face.mask->global_vec(), f.global_vec());
            for (const int g : {0, 1, 2, 3 + b}) VecPointwiseMult(f.global_vec(), f.global_vec(), geometry[static_cast<std::size_t>(g)]->global_vec());
            dF_->apply(f, cells);
            parts.push_back(std::move(cells));
        }
        for (const auto& c : parts) in.push_back(&c);
        auto normal = std::make_shared<declib::Form>(U_->zeros());
        declib::StencilOperator::create(std::vector<declib::SpacePtr>(static_cast<std::size_t>(n), dF_->range()), U_, [n](declib::Stencil& s) {
            for (const unsigned cell : s.range_strata())
                for (int b = 0; b < n; ++b) s.assign(cell, s.read(b, cell), b);
        }, "faces of open sides over the cell")->apply(in, *normal);
        // Calls add(first, jump, k) for the first cell and for the second one: `first` leads to the first cell, jump(i, j, b) is
        // the difference (w_1 - w_0) / 16 or (w_g - w_0) / 16 of component b of argument i with the exterior values in argument j.
        const auto rows = [axis = face.axis, side = face.side, inflow = face.inflow || face.waves](declib::Stencil& s, unsigned cell, const auto& add) {
            const auto at = [axis, side](int steps) {
                std::array<int, 3> o{0, 0, 0};
                o[static_cast<std::size_t>(axis)] = side == 0 ? steps : -steps;
                return o;
            };
            add(at(0), [&s, cell, at](int i, int, int b) { return (1.0 / 16) * (s.read(i, cell, at(1), b) - s.read(i, cell, at(0), b)); });
            if (inflow) add(at(-1), [&s, cell, at](int i, int j, int b) { return (1.0 / 16) * (s.read(j, cell, at(-1), b) - s.read(i, cell, at(-1), b)); });
        };
        // (a, u, u_g) -> a (n . jump of u).
        for (const auto& q : quantities_) {
            const auto C = vars_->space(q.name);
            face.density_rest.push_back(declib::StencilOperator::create({C, U_, U_}, C, [n, rows](declib::Stencil& s) {
                for (const unsigned cell : s.range_strata()) {
                    auto out = s.constant(0);
                    rows(s, cell, [&](const std::array<int, 3>& first, const auto& jump) {
                        for (int b = 0; b < n; ++b) out += s.read(0, cell, first) * s.coefficient(0, cell, first, b) * jump(1, 2, b);
                    });
                    s.assign(cell, out);
                }
            }, "cells beside an open side", {normal}, with_kernels));
        }
        // (m, u, u_g, a, B, B_g, ...) -> weight (m (n . jump of u) + n (m . jump of u)) + n sum a (jump of B).
        std::vector<declib::SpacePtr> spaces{M_, U_, U_};
        for (const auto& q : quantities_) {
            spaces.push_back(vars_->space(q.name));
            for (int k = 0; k < 2; ++k) spaces.push_back(vars_->dual_space(q.name));
        }
        face.momentum_rest = declib::StencilOperator::create(spaces, M_, [n, nq, weight, rows](declib::Stencil& s) {
            for (const unsigned cell : s.range_strata()) {
                std::vector<declib::StencilValue> out(static_cast<std::size_t>(n), s.constant(0));
                rows(s, cell, [&](const std::array<int, 3>& first, const auto& jump) {
                    auto through = s.constant(0), force = s.constant(0);
                    for (int b = 0; b < n; ++b) {
                        through += s.coefficient(0, cell, first, b) * jump(1, 2, b);
                        force += weight * s.read(0, cell, first, b) * jump(1, 2, b);
                    }
                    for (int q = 0; q < nq; ++q) force += s.read(3 + 3 * q, cell, first) * jump(4 + 3 * q, 5 + 3 * q, 0);
                    for (int b = 0; b < n; ++b)
                        out[static_cast<std::size_t>(b)] += weight * s.read(0, cell, first, b) * through + s.coefficient(0, cell, first, b) * force;
                });
                for (int b = 0; b < n; ++b) s.assign(cell, out[static_cast<std::size_t>(b)], b);
            }
        }, "momentum beside an open side", {normal}, with_kernels);
    }
}

void LiePoissonBracket::first_face_expression(const StateExprs& x, const declib::Expr& flow, const GradientExprs& a, std::vector<declib::Expr>& out) const
{
    auto add = [&out](std::size_t i, const declib::Expr& e) { out[i] = out[i] ? out[i] + e : e; };
    const declib::Expr& w = a.at(im_);
    const auto u = sides(false, across_walls(flow)); // the centered fluxes have no upwind side, but the operators name a velocity
    const std::pair<declib::Form*, declib::Expr> m{m_frozen_.get(), x.at(im_)};
    const declib::Expr dv = w ? (*first_faces_)({across_walls(w)}) : declib::Expr();
    declib::Expr force;
    const auto push = [&force](const declib::Expr& e) { force = force ? force + e : e; };
    if (w) {
        const Real weight = velocity_gradient_ ? 0.5 : 1.0;
        add(im_, -weight * declib::frozen_apply(first_face_m_, {u, m}, dv, "momentum through the first faces"));
        push(weight * declib::frozen_apply(first_face_mT_, {u, m}, w, "momentum through the first faces, adjoint"));
    }
    for (const auto& q : quantities_) {
        const std::pair<declib::Form*, declib::Expr> density{q.frozen.get(), x.at(q.index)};
        if (w) add(q.index, -declib::frozen_apply(q.first_face, {u, density}, dv, q.name + " through the first faces"));
        if (a.at(q.index)) push(declib::frozen_apply(q.first_faceT, {u, density}, a.at(q.index), "diamond of " + q.name + " at the first faces"));
    }
    if (force) add(im_, across_walls((*first_faces_m_)({force})));
}

void LiePoissonBracket::build_open_gradient()
{
    // G' - G = sum over the open sides of c (x) (1, -3/2, 1/2) on the cells counted inward from the side: DecLib++'s one-sided
    // difference (3/2, -2, 1/2) becomes the half difference (1/2, -1/2). c, the outward derivative of the cell count on the
    // reference grid as a covector, is read off DecLib++'s gradient of the indicator of the cells beside the side, 3/2 c there.
    if (ctx_->stencil_width() < 2)
        throw ConfigError(path_ + ".momentum_advection", "velocity-gradient with open boundaries needs mesh.stencil_width >= 2");
    const int n = ctx_->dim();
    const auto un = static_cast<std::size_t>(n);
    const auto C = dF_->range();
    const auto gradient = declib::VelocityGradient::create(U_, M_);
    std::vector<Scalar> first(un, 0);
    first[0] = 1;
    const auto put = declib::fiber_map(C, U_, first);
    const auto pick = declib::StencilOperator::create({gradient->range(), C}, M_, [n](declib::Stencil& s) {
        for (const unsigned cell : s.range_strata())
            for (int b = 0; b < n; ++b) s.assign(cell, (2.0 / 3) * s.read(1, cell) * s.read(0, cell, {0, 0, 0}, b), b);
    }, "gradient of the cell count");
    // 1 in the cells beside the faces where `faces` is 1, 0 in the others.
    const auto cells_beside = [&](const declib::Form& faces) {
        declib::Form f = F_->zeros(), cells = C->zeros();
        VecPointwiseMult(f.global_vec(), faces.global_vec(), open_graph_->orient->global_vec());
        dF_->apply(f, cells);
        return cells;
    };
    std::vector<std::shared_ptr<const declib::Form>> counts;
    std::vector<std::pair<int, int>> sides;
    for (const auto& face : open_) {
        // The whole side, so that the indicator is constant along it; then the cells of this segment.
        declib::Form ones = F_->zeros(), side = F_->zeros(), beside = U_->zeros(), grad = gradient->range()->zeros();
        ones.fill(1);
        declib::boundary_projection(F_, {declib::BoundaryRegion::face(face.axis, face.side == 0 ? declib::Side::Low : declib::Side::High)})
            ->apply(ones, side);
        VecAYPX(side.global_vec(), -1.0, ones.global_vec());
        put->apply(cells_beside(side), beside);
        gradient->apply(beside, grad);
        const declib::Form mine = cells_beside(*face.mask);
        auto c = std::make_shared<declib::Form>(M_->zeros());
        pick->apply({&grad, &mine}, *c);
        counts.push_back(std::move(c));
        sides.emplace_back(face.axis, face.side);
    }
    // -1/2 (C - C^+) w for C w = c sum_k m_k (w_0 - 3/2 w_1 + 1/2 w_2)_k with the change of sign of the outward difference.
    open_gradient_ = declib::StencilOperator::create(
        {U_, M_}, M_,
        [n, sides](declib::Stencil& s) {
            static constexpr std::array<Real, 3> weights{1.0, -1.5, 0.5};
            for (const unsigned cell : s.range_strata()) {
                std::vector<declib::StencilValue> out(static_cast<std::size_t>(n), s.constant(0));
                for (int k = 0; k < s.num_coefficients(); ++k) {
                    const auto [axis, side] = sides[static_cast<std::size_t>(k)];
                    const auto inward = [axis = axis, side = side](int steps) {
                        std::array<int, 3> o{0, 0, 0};
                        o[static_cast<std::size_t>(axis)] = side == 0 ? steps : -steps;
                        return o;
                    };
                    auto work = s.constant(0);
                    for (int b = 0; b < n; ++b)
                        for (int row = 0; row < 3; ++row)
                            work += weights[static_cast<std::size_t>(row)] * s.read(1, cell, {0, 0, 0}, b) * s.read(0, cell, inward(row), b);
                    for (int b = 0; b < n; ++b) out[static_cast<std::size_t>(b)] += 0.5 * s.coefficient(k, cell, {0, 0, 0}, b) * work;
                    for (int row = 0; row < 3; ++row) { // the side is `row` cells away from this one
                        auto across = s.constant(0);
                        for (int b = 0; b < n; ++b) across += s.coefficient(k, cell, inward(-row), b) * s.read(0, cell, inward(-row), b);
                        for (int b = 0; b < n; ++b)
                            out[static_cast<std::size_t>(b)] -= 0.5 * weights[static_cast<std::size_t>(row)] * across * s.read(1, cell, inward(-row), b);
                    }
                }
                for (int b = 0; b < n; ++b) s.assign(cell, out[static_cast<std::size_t>(b)], b);
            }
        },
        "velocity gradient beside open sides", counts, with_kernels);
}

std::vector<declib::Expr> LiePoissonBracket::boundary_expression(const StateExprs& x, const GradientExprs& frozen) const
{
    if (open_.empty()) return {};
    return open_terms(x, frozen, nullptr, nullptr);
}

namespace {

/// The constant 1 in @p V.
declib::Expr constant_one(const declib::SpacePtr& V)
{
    declib::Form f = V->zeros();
    f.fill(1);
    return declib::Expr::constant(std::move(f), "1");
}

} // namespace

std::vector<declib::Expr> LiePoissonBracket::open_terms(const StateExprs& x, const GradientExprs& frozen, OpenFaceFluxes* fluxes,
                                                        const std::map<std::size_t, declib::Expr>* rates) const
{
    namespace vw = declib::valuewise;
    const auto& g = *open_graph_;
    const int n = ctx_->dim();
    const std::size_t nq = quantities_.size();
    auto cst = [](const declib::Form& f, const char* name) { return declib::Expr::constant(f.copy(), name); };
    const declib::Expr orient = cst(*g.orient, "boundary incidence"), area = cst(*g.area, "|f|"),
                       inv_vol = cst(*g.inv_vol, "1/|cell|"), mask = cst(*g.mask, "open faces");
    std::vector<declib::Expr> nrm;
    for (const auto& f : g.nrm) nrm.push_back(cst(*f, "n"));
    // Cell values brought to the boundary faces: phi_f = o_f (d^T phi)_f. Layout: densities [nq], m [n],
    // u [n], B [nq].
    auto faces_of = [&](const std::vector<declib::Expr>& q, const declib::Expr& m, const declib::Expr& u,
                        const std::vector<declib::Expr>& B) {
        std::vector<declib::Expr> cells;
        for (std::size_t i = 0; i < nq; ++i) cells.push_back(q[i]);
        for (int k = 0; k < n; ++k) cells.push_back((*g.pick[static_cast<std::size_t>(k)])(m));
        const declib::Expr su = vw::multiply((*g.UtoM)(u), cst(*g.sm, "pairing signs of m"));
        for (int k = 0; k < n; ++k) cells.push_back((*g.pick[static_cast<std::size_t>(k)])(su));
        for (std::size_t i = 0; i < nq; ++i)
            cells.push_back(vw::multiply((*g.qtoC[i])(B[i]), cst(*g.sq[i], "pairing signs")));
        std::vector<declib::Expr> out;
        for (const auto& c : cells) out.push_back(vw::multiply((*g.dFT)(c), orient));
        return out;
    };
    std::vector<declib::Expr> q, B;
    for (const auto& qq : quantities_) {
        q.push_back(x.at(qq.index));
        B.push_back(or_zero(frozen.at(qq.index), vars_->dual_space(qq.name)));
    }
    const detail::OpenWaves::Flow inside{or_zero(frozen.at(im_), U_), x.at(im_), q, B};
    const auto flow_of = [&](const State& g, const Gradient& dg, const std::string& name) {
        detail::OpenWaves::Flow y{declib::Expr::parameter(dg[im_], name + " u"), declib::Expr::parameter(g[im_], name + " m"), {}, {}};
        for (const auto& qq : quantities_) {
            y.a.push_back(declib::Expr::parameter(g[qq.index], name + " " + qq.name));
            y.B.push_back(declib::Expr::parameter(dg[qq.index], name + " gradient of " + qq.name));
        }
        return y;
    };
    // The exterior cells of each side: those inside on transmissive faces, the inflow state's on inflow faces.
    declib::Expr c;
    if (*characteristic_) {
        c = H_ ? H_->sound_speed(x) : declib::Expr();
        if (!c) throw ConfigError(path_ + ".open_condition", "characteristic needs a Hamiltonian with pressure waves (shallow water, compressible-euler)");
    }
    std::vector<detail::OpenWaves::Flow> beyond;
    for (const auto& face : open_) {
        beyond.push_back(face.inflow ? flow_of(*face.ghost, *face.ghost_dH, "inflow") : inside);
        if (!face.waves) continue;
        const auto [du, dB] = (*face.waves)(inside, face.inflow ? flow_of(*face.inside, *face.inside_dH, "inflow inside") : inside, c);
        auto& g = beyond.back();
        g.u = g.u + du;
        g.B[face.waves->density()] = g.B[face.waves->density()] + dB;
    }
    const std::vector<declib::Expr> fi = faces_of(q, inside.m, inside.u, B);
    std::vector<declib::Expr> fe = fi;
    for (std::size_t i = 0; i < open_.size(); ++i) {
        const auto& face = open_[i];
        if (!face.inflow && !face.waves) continue;
        const auto fg = faces_of(beyond[i].a, beyond[i].m, beyond[i].u, beyond[i].B);
        const declib::Expr fm = cst(*face.mask, "inflow faces");
        for (std::size_t k = 0; k < fe.size(); ++k) fe[k] = fe[k] + vw::multiply(fm, fg[k] - fi[k]);
    }
    declib::Expr uci, uge;
    for (int b = 0; b < n; ++b) {
        const declib::Expr ti = vw::multiply(nrm[static_cast<std::size_t>(b)], fi[nq + n + b]);
        const declib::Expr te = vw::multiply(nrm[static_cast<std::size_t>(b)], fe[nq + n + b]);
        uci = uci ? uci + ti : ti;
        uge = uge ? uge + te : te;
    }
    const declib::Expr uf = 0.5 * (uci + uge);
    // The upwind side (1: the interior on outflow faces). A valuewise step, piecewise constant in u.
    const declib::Expr theta = vw::multiply(mask, vw::step(uf));
    const declib::Expr other = mask - theta;
    // The values of the densities and of m in the face, from either side.
    std::vector<declib::Expr> from_inside = fi, from_outside = fe;
    for (std::size_t i = 0; i < open_.size() && *open_values_; ++i) {
        const auto& face = open_[i];
        const declib::Expr fm = cst(*face.mask, "faces of an open side");
        const auto take = [&](std::vector<declib::Expr>& f, const std::vector<declib::Expr>& old, const auto& value) {
            std::vector<declib::Expr> a;
            for (std::size_t k = 0; k < nq; ++k) a.push_back(value(k));
            const auto v = faces_of(a, value(nq), inside.u, B);
            for (std::size_t k = 0; k < nq + static_cast<std::size_t>(n); ++k) f[k] = f[k] + vw::multiply(fm, v[k] - old[k]);
        };
        take(from_inside, fi, [&](std::size_t k) { return face.values[k].leaves(k < nq ? q[k] : inside.m); });
        if (!face.inflow) continue;
        const auto in = flow_of(*face.inside, *face.inside_dH, "inflow inside");
        take(from_outside, fe, [&](std::size_t k) {
            return k < nq ? face.values[k].enters(beyond[i].a[k], in.a[k]) : face.values[k].enters(beyond[i].m, in.m);
        });
        if (!limiter_) continue;
        // With a step_limiter the ratio of what enters stays between those of the two exterior cells that its value comes from.
        const auto near = faces_of(in.a, in.m, in.u, in.B);
        const auto h = static_cast<std::size_t>(
            std::find_if(quantities_.begin(), quantities_.end(), [&](const Quantity& a) { return a.index == limiter_->mass(); }) - quantities_.begin());
        const auto ratio = [&](const std::vector<declib::Expr>& f, std::size_t k) { return vw::divide(f[k], f[h] + (constant_one(F_) - fm)); };
        for (std::size_t k = 0; k < nq; ++k) {
            if (!limiter_->find(quantities_[k].index)) continue;
            const declib::Expr a = ratio(fe, k), b = ratio(near, k), c = vw::max(vw::min(ratio(from_outside, k), vw::max(a, b)), vw::min(a, b));
            from_outside[k] = from_outside[k] + vw::multiply(fm, vw::multiply(c, from_outside[h]) - from_outside[k]);
        }
    }
    auto upwind = [&](std::size_t k) {
        return vw::multiply(vw::multiply(theta, from_inside[k]) + vw::multiply(other, from_outside[k]), inv_vol);
    };
    const declib::Expr flux = vw::multiply(area, uf);
    const auto to_cells = [&](const declib::Expr& f) { return (*dF_)(vw::multiply(f, orient)); };
    declib::Expr entering, leaving; // on the faces where the exterior state enters, and on the other open ones
    std::size_t mass = 0;
    if (fluxes) {
        declib::Expr sides;
        for (const auto& face : open_)
            if (face.inflow) sides = sides ? sides + cst(*face.mask, "inflow faces") : cst(*face.mask, "inflow faces");
        entering = sides ? vw::multiply(sides, other) : 0.0 * mask;
        leaving = mask - entering;
        while (quantities_[mass].index != limiter_->mass()) ++mass;
    }
    if (fluxes && !rates) {
        const auto part = [&](std::size_t k, const declib::Expr& where) { return to_cells(vw::multiply(vw::multiply(where, upwind(k)), flux)); };
        fluxes->leaves = part(mass, leaving), fluxes->enters = -part(mass, entering);
        for (std::size_t k = 0; k < nq; ++k) {
            if (k == mass) continue;
            fluxes->carried[quantities_[k].index] = -part(k, entering);
            fluxes->left[quantities_[k].index] = part(k, leaving);
        }
        return {};
    }
    // What the limiter takes from or adds to what leaves, as a ratio to the mass that passes the faces of the cell where it does.
    declib::Expr passing, per_mass;
    if (rates) {
        const declib::Expr h_up = vw::multiply(leaving, upwind(mass));
        passing = to_cells(vw::abs(vw::multiply(h_up, flux)));
        per_mass = vw::multiply(h_up, vw::sign(uf));
    }
    const auto limited_change = [&](std::size_t index) {
        const declib::Expr more = fluxes->carried.at(index) - rates->at(index) - fluxes->left.at(index);
        const declib::Expr ratio = vw::divide(more, passing + vw::step(-passing));
        return vw::multiply(per_mass, vw::multiply((*g.dFT)(ratio), orient));
    };
    std::vector<declib::Expr> dep(nq + static_cast<std::size_t>(n));
    declib::Expr diamond, fib;
    for (std::size_t i = 0; i < nq; ++i) {
        declib::Expr a_up = upwind(i);
        if (rates && rates->count(quantities_[i].index)) a_up = a_up + limited_change(quantities_[i].index);
        dep[i] = -vw::multiply(a_up, flux);
        const declib::Expr t = vw::multiply(a_up, fi[nq + 2 * n + i] - fe[nq + 2 * n + i]);
        diamond = diamond ? diamond + t : t;
    }
    for (int k = 0; k < n; ++k) {
        const declib::Expr m_up = upwind(nq + k);
        dep[nq + k] = -vw::multiply(m_up, flux);
        const declib::Expr t = vw::multiply(m_up, fi[nq + n + k] - fe[nq + n + k]);
        fib = fib ? fib + t : t;
    }
    const declib::Expr pressure = 0.5 * (diamond + fib);
    for (int k = 0; k < n; ++k)
        dep[nq + k] = dep[nq + k] + vw::multiply(vw::multiply(nrm[static_cast<std::size_t>(k)], area), pressure);
    // Deposit: d(o v) puts v_f on the cell of each boundary face.
    std::vector<declib::Expr> out(x.size());
    for (std::size_t i = 0; i < nq; ++i) out[quantities_[i].index] = (*dF_)(vw::multiply(dep[i], orient));
    declib::Expr mdot;
    for (int k = 0; k < n; ++k) {
        const declib::Expr t = (*g.put[static_cast<std::size_t>(k)])((*dF_)(vw::multiply(dep[nq + k], orient)));
        mdot = mdot ? mdot + t : t;
    }
    out[im_] = mdot;
    if (rates) { // the numbers of the limiter, without round-off
        out[quantities_[mass].index] = fluxes->enters - fluxes->leaves;
        for (const auto& [index, rate] : *rates) out[index] = rate;
    }
    for (std::size_t k = 0; k < open_.size(); ++k) { // face velocities of order 4: see build_first_faces()
        const auto& face = open_[k];
        if (!face.momentum_rest) continue;
        const declib::Expr &u = inside.u, &ug = beyond[k].u;
        std::vector<declib::Expr> args{x.at(im_), u, ug};
        for (std::size_t i = 0; i < nq; ++i) {
            const auto index = quantities_[i].index;
            out[index] = out[index] + (*face.density_rest[i])({x.at(index), u, ug});
            args.push_back(x.at(index));
            args.push_back(B[i]);
            args.push_back(beyond[k].B[i]);
        }
        out[im_] = out[im_] + (*face.momentum_rest)(args);
    }
    return out;
}

void LiePoissonBracket::set_inflow_states(std::size_t segment, const State& inner, const Gradient& d_inner, const State& outer,
                                          const Gradient& d_outer) const
{
    set_inflow_state(segment, outer, d_outer);
    for (const auto& f : open_)
        if (f.segment == segment && f.inside) {
            f.inside->fill(0).axpy(1, inner);
            f.inside_dH->fill(0).axpy(1, d_inner);
        }
}

void LiePoissonBracket::set_inflow_state(std::size_t segment, const State& g, const Gradient& dg) const
{
    for (const auto& f : open_)
        if (f.segment == segment && f.inflow) {
            f.ghost->fill(0).axpy(1, g);
            f.ghost_dH->fill(0).axpy(1, dg);
            f.have_ghost = true;
        }
}

bool LiePoissonBracket::open_boundary(const State& x, const Gradient& dH, State& xdot) const
{
    if (open_.empty()) return false;
    for (const auto& face : open_)
        if (face.inflow && !face.have_ghost)
            throw Error("lie-poisson: no inflow state for " + ctx_->boundary_segments().at(face.segment).path);
    xdot.axpy(1, open_graph_->graphs({&x, &dH}, "open boundaries", [this](const std::vector<StateExprs>& v) {
        auto y = boundary_expression(v[0], v[1]);
        for (std::size_t i = 0; i < y.size(); ++i) y[i] = or_zero(y[i], vars_->space((*vars_)[i].name));
        return y;
    }));
    return true;
}

void LiePoissonBracket::statistics(const State& x, StatsRow& row) const
{
    for (const auto& q : quantities_)
        if (q.density) row.add("mass_" + q.name, sum(x[q.index]), Unit::value(q.name) * Unit::length(ctx_->dim()));
    if (gd_ && expanding_) row.add("expanding_faces", gd_->expanding_fraction, Unit::one());
    if (limiter_) limiter_->statistics(x, row);
    namespace vw = declib::valuewise;
    if (vars_->contains("h") && vars_->contains("S"))
        row.add("buoyancy_variance", stats_(x, "buoyancy variance", [ih = vars_->index("h"), iS = vars_->index("S")](const StateExprs& y) {
                    return declib::sum_of(vw::divide(vw::multiply(y.at(iS), y.at(iS)), y.at(ih)));
                }), Unit::value("S") * Unit::value("S") / Unit::value("h") * Unit::length(ctx_->dim()));
    if (!has_vorticity()) return;
    const Unit circulation = Unit::velocity() * Unit::length(), vorticity_unit = Unit::velocity() / Unit::length();
    const Unit potential = vorticity_unit / Unit::value("h");
    row.add("total_vorticity", stats_(x, "total vorticity", [this](const StateExprs& y) {
                const VorticityExprs w = vorticity(y);
                return declib::sum_of(vw::multiply(w.absolute, w.area));
            }), circulation);
    row.add("potential_enstrophy", stats_(x, "potential enstrophy", [this](const StateExprs& y) {
                const VorticityExprs w = vorticity(y);
                return 0.5 * declib::sum_of(vw::multiply(vw::multiply(w.potential, w.potential), w.mass));
            }), potential * circulation);
    row.add("min_potential_vorticity", stats_(x, "min q", [this](const StateExprs& y) { return declib::min_of(vorticity(y).potential); }), potential);
    row.add("max_potential_vorticity", stats_(x, "max q", [this](const StateExprs& y) { return declib::max_of(vorticity(y).potential); }), potential);
    const declib::Form &m = x[im_], &h = x[vars_->index("h")];
    PetscReal m_sum = 0, h_sum = 0;
    check(VecNorm(m.global_vec(), NORM_1, &m_sum));
    check(VecNorm(h.global_vec(), NORM_1, &h_sum));
    const Real size = m_sum / h_sum / GridNoise::cell_width(h.space_ptr());
    if (!noise_) noise_.emplace(ctx_->space({0, declib::Orientation::Twisted, declib::Bundle::scalar()}), 2);
    row.add("noise_vorticity", noise_->share(stats_, x, "vorticity", [this](const StateExprs& y) { return vorticity(y).relative; }, size), Unit::one());
}

bool LiePoissonBracket::has_vorticity() const { return ctx_->dim() == 2 && vars_->contains("h"); }

LiePoissonBracket::VorticityExprs LiePoissonBracket::vorticity(const StateExprs& y) const
{
    namespace vw = declib::valuewise;
    const std::size_t ih = vars_->index("h");
    const declib::SpacePtr H = vars_->space("h");
    const declib::SpacePtr V = ctx_->space({0, declib::Orientation::Twisted, declib::Bundle::scalar()});
    // u = m / h at the cells, and its gradient at the vertices, d_b u^a at component 2 a + b.
    const auto copy = declib::fiber_map(H, M_, {1, 1});
    const declib::Expr u = (*declib::fiber_map(M_, U_, {1, 0, 0, 1}))(vw::divide(y.at(im_), (*copy)(y.at(ih))));
    const auto grad = declib::VelocityGradient::create(U_, V);
    VorticityExprs w;
    w.relative = (*declib::fiber_map(grad->range(), V, {0, -1, 1, 0}))((*grad)(u));
    // The depth at a vertex: the mass that R brings to its dual cell over the area that it brings there.
    const auto R = declib::TriskR::create(H, ctx_->mapped() ? declib::TriskWeights::Combinatorial : declib::TriskWeights::Metric);
    const auto to_vertices = declib::layout_identity(R->range(), V);
    w.area = declib::Expr::constant((*to_vertices)((*R)(declib::trisk_cell_measures(H))), "R |c|");
    w.mass = (*to_vertices)((*R)(y.at(ih)));
    w.absolute = w.relative;
    if (coriolis_kind_ == 2) {
        const ScalarField* prof = f_profile_.get();
        const Real value = f_value_;
        w.absolute = w.absolute + declib::Expr::constant(V->from_function([prof, value](std::span<const Real> p, std::span<Scalar> out) {
                                                             out[0] = prof ? (*prof)(p) : value;
                                                         }), "f");
    }
    w.potential = vw::divide(vw::multiply(w.absolute, w.area), w.mass);
    return w;
}

std::vector<DiagnosticField> LiePoissonBracket::diagnostic_fields(const State& x) const
{
    if (!has_vorticity()) return {};
    if (!vorticity_graph_) {
        StateExprs y;
        for (std::size_t i = 0; i < x.size(); ++i) y.push_back(declib::Expr::argument(x[i].space_ptr(), "x" + std::to_string(i)));
        const VorticityExprs w = vorticity(y);
        vorticity_graph_ = declib::ComposedOperator::create({w.potential, w.relative}, y, "lie-poisson vorticity");
    }
    std::vector<const declib::Form*> in;
    for (std::size_t i = 0; i < x.size(); ++i) in.push_back(&x[i]);
    declib::Form q = ctx_->space({0, declib::Orientation::Twisted, declib::Bundle::scalar()})->zeros(), zeta = q.copy();
    vorticity_graph_->apply(in, {&q, &zeta});
    const Unit vorticity = Unit::velocity() / Unit::length();
    std::vector<DiagnosticField> fields;
    fields.push_back({"potential_vorticity", std::move(q), vorticity / Unit::value("h")});
    fields.push_back({"relative_vorticity", std::move(zeta), vorticity});
    return fields;
}

void LiePoissonBracket::initialized(const State& x)
{
    if (limiter_) limiter_->initialized(x);
    bool measured = measured_m_;
    for (const auto& q : quantities_) measured = measured || q.measured;
    if (!measured) return;
    // The largest |u| and wave speed sqrt(S / |c|) of the cells. A cell without water has no velocity.
    namespace vw = declib::valuewise;
    const std::size_t ih = vars_->index("h"), is = vars_->index("S");
    const declib::SpacePtr H = vars_->space("h");
    const auto n = static_cast<std::size_t>(ctx_->dim());
    const declib::Expr m = declib::Expr::argument(M_, "m"), h = declib::Expr::argument(x[ih].space_ptr(), "h"),
                       S = declib::Expr::argument(x[is].space_ptr(), "S"), depth = vw::max(h, 0.0),
                       inverse = vw::divide(depth, vw::plus(vw::multiply(depth, depth), std::numeric_limits<Real>::min())),
                       wave = vw::divide(S, declib::Expr::constant(ctx_->cell_volumes().copy(), "|c|"));
    declib::Expr flow;
    for (std::size_t k = 0; k < n; ++k) {
        std::vector<Real> component(n, 0);
        component[k] = 1;
        const declib::Expr u = vw::multiply((*declib::fiber_map(M_, H, component))(m), inverse), square = vw::multiply(u, u);
        flow = flow ? flow + square : square;
    }
    const auto squares = declib::ComposedOperator::create({flow, wave}, {m, h, S}, "speeds of the initial state");
    declib::Form flow2 = H->zeros(), wave2 = H->zeros();
    const std::vector<const declib::Form*> state{&x[im_], &x[ih], &x[is]};
    squares->apply(state, {&flow2, &wave2});
    Real speed[2] = {0, 0};
    check(VecNorm(flow2.global_vec(), NORM_INFINITY, &speed[0]));
    check(VecNorm(wave2.global_vec(), NORM_INFINITY, &speed[1]));
    for (Real& v : speed) v = std::sqrt(v);
    // In scaled variables S / |c| is not the square of a velocity in units of the scaled one.
    speed[1] *= std::sqrt(ctx_->size(Unit::value("S"))) / ctx_->size(Unit::velocity());
    const Real width = std::max(switch_width_of_flow * speed[0], switch_width_of_waves * speed[1]);
    if (!(width > 0) || !std::isfinite(width)) return;
    inverse_width_->fill(1 / width);
    std::ostringstream msg;
    msg << "lie-poisson: width of the upwind switch " << width * ctx_->size(Unit::velocity()) << " (from the initial state)";
    log(ctx_->comm(), LogLevel::Info, msg.str());
}

} // namespace gemina
