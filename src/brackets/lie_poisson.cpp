#include "gemina/brackets/lie_poisson.hpp"

#include <cmath>
#include <deque>
#include <map>
#include <petscvec.h>
#include <tuple>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/face_mean.hpp"
#include "gemina/functionals/moist_shallow_water.hpp"
#include "gemina/functionals/thermodynamics.hpp"
#include "gemina/system/functional.hpp"
#include "gemina/system/point_nodes.hpp"
#include "gibbs_duhem_face.hpp"
#include "gemina/ic/scalar_field.hpp"
#include "gemina/models/prescribed_advection.hpp"

namespace gemina {

namespace {

/// Quadrature of the Gibbs-Duhem line integrals: one five-point Gauss panel below this relative jump of
/// (mu, T), bisection above it until the relative change of a panel is below the tolerance.
constexpr Real gd_adaptive_jump = 0.2;
constexpr Real gd_quadrature_tol = 1e-8;
constexpr int gd_max_depth = 20;

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("lie-poisson: PETSc error");
}

/// Read-only local values of a form.
struct ReadArray {
    const declib::Form& f;
    const PetscScalar* a = nullptr;
    explicit ReadArray(const declib::Form& form) : f(form) { check(VecGetArrayRead(f.global_vec(), &a)); }
    ~ReadArray() { VecRestoreArrayRead(f.global_vec(), &a); }
};

/// Writable local values of a form.
struct WriteArray {
    declib::Form& f;
    PetscScalar* a = nullptr;
    explicit WriteArray(declib::Form& form) : f(form) { check(VecGetArray(f.global_vec(), &a)); }
    ~WriteArray() { VecRestoreArray(f.global_vec(), &a); }
};

PetscInt local_size(const declib::Form& f)
{
    PetscInt n;
    check(VecGetLocalSize(f.global_vec(), &n));
    return n;
}

/// The face mean of point values (FaceMean) as a linear operator C -> F.
/**
 * The Gibbs-Duhem face values rho_f and s_f of a face (outputs 0 and 1) from the face means and jumps of mu
 * and T (inputs 0 to 3), of rho (inputs 4 and 5: the starting guesses of the inversions, which pick the
 * branch of a non-monotone isotherm and have no derivative) and the interior-face mask (input 6).
 */
struct GibbsDuhemFaceKernel {
    const FluidHamiltonian* fluid = nullptr;
    detail::GibbsDuhemQuadrature quadrature;

    template <class S>
    void operator()(PetscInt, const S* in, S* out) const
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

} // namespace

struct LiePoissonBracket::Quantity : AdvectedQuantity {
    std::shared_ptr<const declib::LieDerivative> L;
    declib::OpPtr T, TT; // w -> L_w a (frozen) and its pairing adjoint
    declib::OpPtr K;     // w -> P i_w a (frozen), the flux of T; of the densities of a step_limiter
};

struct LiePoissonBracket::OpenScratch {
    std::vector<declib::Form> cin, fin, cg, fg, dep;
    std::unique_ptr<declib::Form> cell;
};

struct LiePoissonBracket::OpenFace {
    int axis = 0, side = 0;
    std::size_t segment = 0;                       // DecContext::boundary_segments() index
    bool inflow = false;
    mutable bool have_ghost = false;
    std::unique_ptr<declib::Form> mask;            // 1 on the faces of this segment, 0 elsewhere (flux space)
    std::unique_ptr<State> ghost;                  // inflow: the exterior state (in the boundary cells)
    std::unique_ptr<Gradient> ghost_dH;            // and its energy gradient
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
};

LiePoissonBracket::LiePoissonBracket(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "transport", "per_variable", "momentum_advection", "coriolis", "density",
                       "mixing_ratios", "face_means", "expanding_faces", "point_jacobians", "step_limiter"});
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
            if (rec == "centered")
                throw ConfigError(expanding_transport_.child("reconstruction").path(),
                                  "the face values of expanding faces need an upwind-biased reconstruction "
                                  "(upwind, weno3 or weno5)");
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
    transport_ = TransportOptions(block, {}, !entropy_ratios_);
    const auto adv = block.get<std::string>("momentum_advection", "adjoint-fiber");
    if (adv == "velocity-gradient") velocity_gradient_ = true;
    else if (adv != "adjoint-fiber")
        throw ConfigError(block.child("momentum_advection").path(), "must be adjoint-fiber or velocity-gradient");

    const int n = ctx_->dim();
    if (block.has("coriolis") && !block.child("coriolis").is_null()) {
        const Config c = block.child("coriolis");
        if (n == 1) throw ConfigError(c.path(), "the Coriolis force needs dim 2 or 3");
        if (n == 2) {
            coriolis_kind_ = 2;
            if (c.is_map()) f_profile_ = make_scalar_field(c, *ctx_);
            else f_value_ = c.as<Real>();
        } else {
            if (!c.is_sequence() || c.size() != 3) throw ConfigError(c.path(), "in 3D give the vector 2 Omega as three numbers");
            coriolis_kind_ = 3;
            for (int a = 0; a < 3; ++a) two_omega_[a] = c.at(a).as<Real>();
        }
    }
    density_name_ = block.get<std::string>("density", "");
    if (const Config l = block.child_or_empty("step_limiter"); !l.is_null()) {
        if (ctx_->has_open_boundaries()) throw ConfigError(l.path(), "needs a mesh without open boundaries");
        if (gibbs_duhem_) throw ConfigError(l.path(), "does not combine with face_means: gibbs-duhem");
        limiter_ = std::make_unique<StepLimiter>(l);
    }
}

struct LiePoissonBracket::GibbsDuhem {
    const FluidHamiltonian* fluid = nullptr;
    std::size_t irho = 0, is = 0;
    int n = 1;
    std::vector<Real> volume; // |cell| per local cell
    PetscInt cells = 0, faces = 0;
    declib::SpacePtr C, F;
    declib::OpPtr G;   // U -> F: w -> |f| (centered normal face velocity of w)
    declib::OpPtr avg; // C -> F: |f| x the face mean of a density
    declib::OpPtr d;   // F -> C
    std::unique_ptr<declib::Form> vol, ones, avg_den, mask, drho, ds, Gw, Y, f1, c1, c2;
    std::unique_ptr<FaceMean> fm;
    std::vector<std::unique_ptr<declib::Form>> dm; // per component
    std::vector<std::unique_ptr<declib::Form>> area; // per component k: |f| nu_k, the flux of the unit field e_k
    Vec sign_c = nullptr, sign_m = nullptr;
    // Face values of the last prepare(), for conservative_fluxes(): the Gibbs-Duhem rho_f and s_f (zero on
    // boundary faces), the means of p, B, T and u_k, and the jumps of p and u_k.
    std::vector<Real> rf, sf, pbar, jp, Bbar, Tbar;
    std::vector<std::vector<Real>> ubar, ju;
    // Expanding faces (`expanding_faces`): the bounded upwind-biased interior products of rho and of s as a
    // mixing ratio of rho, the unit fields +e and -e that pick their left and right reconstructions, and the
    // compression indicator chi of the last prepare().
    std::shared_ptr<const declib::InteriorProduct> ip_rho, ip_s;
    std::unique_ptr<declib::Form> eplus, eminus, earea, f2;
    std::vector<Real> chi;
    Real expanding_fraction = 0;
    // The expression of the correction block: the pairing signs as forms, the transposes of d and G, the maps
    // that pick and put fiber component k of m, and the state and gradient that the face-value node fills.
    std::unique_ptr<declib::Form> sc, sm;
    declib::OpPtr dT, GT, UtoM;
    std::vector<declib::OpPtr> pick, put;
    std::map<std::size_t, declib::OpPtr> toC; // dual of rho or s -> C, value by value
    std::unique_ptr<State> xs;
    std::unique_ptr<Gradient> fs;
    std::vector<std::unique_ptr<declib::Form>> node_out; // the face-value node's own copies of drho, ds, dm_k

    ~GibbsDuhem()
    {
        if (sign_c) VecDestroy(&sign_c);
        if (sign_m) VecDestroy(&sign_m);
    }
    /// Face means of point values @p cell into @p face.
    void mean(const declib::Form& cell, declib::Form& face) const { fm->mean(cell, face); }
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
    std::unique_ptr<FaceMean> mean;
    std::unique_ptr<declib::Form> sc, sm;            // pairing signs of the densities and of m
};

LiePoissonBracket::~LiePoissonBracket()
{
    if (sign_m_) VecDestroy(&sign_m_);
    for (auto& v : sign_q_)
        if (v) VecDestroy(&v);
}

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

    // On a bounded mesh every boundary face is closed: the transport fluxes
    // are projected onto the faces inside the domain.
    const auto regions = ctx_->boundary_regions();
    const bool bounded = !regions.empty();

    // DecLib++'s Lie derivative L_u on a space, and its derivative in the vector field at the frozen form.
    auto lie = [this](const declib::SpacePtr& space, const std::shared_ptr<const declib::ExtrusionScheme>& scheme,
                      declib::LieOptions options, const declib::Form& frozen, const std::string& what) {
        try {
            auto L = declib::LieDerivative::create(*u_frozen_, space, scheme, options);
            auto T = L->vector_field_jacobian(frozen);
            return std::make_pair(L, T);
        } catch (const declib::Error& e) {
            throw ConfigError(path_, what + ": " + e.what());
        }
    };
    // The closed transport w -> d P i_w a, frozen at (u, a), for a form a of degree n.
    auto closed = [this, &regions](const declib::SpacePtr& space,
                                   const std::shared_ptr<const declib::ExtrusionScheme>& scheme,
                                   const declib::Form& frozen, const std::string& what,
                                   const declib::MixingRatio& mr = {}) {
        try {
            const auto ik = mr.carrier ? declib::InteriorProduct::create(U_, space, scheme, mr)
                                       : declib::InteriorProduct::create(U_, space, scheme);
            const auto K = ik->approximate_jacobian_left(*u_frozen_, frozen);
            const auto P = declib::boundary_projection(ik->range(), regions);
            const auto& F = ik->range();
            const declib::OpPtr d = F->type().bundle.is_trivial()
                                        ? declib::OpPtr(declib::ExteriorDerivative::create(F))
                                        : declib::OpPtr(declib::CovariantExteriorDerivative::create(F));
            return std::make_pair(d * P * K, d * K);
        } catch (const declib::Error& e) {
            throw ConfigError(path_, what + ": " + e.what());
        }
    };

    // Momentum: A w = L_w m with the chosen fiber term, frozen at (u, m).
    declib::LieOptions mopt;
    mopt.fiber = velocity_gradient_ ? declib::LieFiber::Gradient : declib::LieFiber::Adjoint;
    const std::string mwhat = velocity_gradient_ ? "momentum_advection: velocity-gradient" : "momentum advection";
    std::tie(Lm_, A_) = lie(M_, transport_.scheme("m"), mopt, *m_frozen_, mwhat);
    if (bounded) {
        const auto [Kc, K] = closed(M_, transport_.scheme("m"), *m_frozen_, mwhat);
        if (velocity_gradient_) A_ = A_ - K + Kc; // DecLib's fiber term, with the closed transport
        else A_ = Kc - Kc->pairing_adjoint();
    }
    AT_ = A_->pairing_adjoint();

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
    std::vector<AdvectedQuantity*> advected;
    for (auto& q : quantities_) advected.push_back(&q);
    transport_.attach_carriers(advected);
    for (auto& q : quantities_) {
        auto space = vars.space(q.name);
        const std::string what = q.description();
        declib::LieOptions lo;
        lo.mixing_ratio = q.mixing;
        std::tie(q.L, q.T) = lie(space, transport_.scheme(q.name), lo, *q.frozen, what);
        if (bounded && q.density) q.T = closed(space, transport_.scheme(q.name), *q.frozen, what, q.mixing).first;
        q.TT = q.T->pairing_adjoint();
    }
    if (ctx_->has_open_boundaries()) build_open_boundaries(vars);
    if (limiter_) {
        std::vector<std::string> names;
        for (const auto& q : quantities_)
            if (q.density && q.name != "h") names.push_back(q.name);
        limiter_->bind(vars, names, U_);
        build_face_ratios(path_ + ".step_limiter");
        // The unlimited fluxes, for the limiter alone.
        for (auto& q : quantities_) {
            if (!limiter_->find(q.index) || two_point(q)) continue;
            try {
                const auto flux = q.mixing.carrier ? declib::InteriorProduct::create(U_, ratios_->C, transport_.scheme(q.name), q.mixing)
                                                   : declib::InteriorProduct::create(U_, ratios_->C, transport_.scheme(q.name));
                q.K = flux->approximate_jacobian_left(*u_frozen_, *q.frozen);
                if (bounded) q.K = declib::boundary_projection(ratios_->F, regions) * q.K;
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
        if (local_size(vars.space(rho)->zeros()) * n != static_cast<PetscInt>(M_->local_size()))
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
    }
}

void LiePoissonBracket::prepare(const State& x, const Gradient& frozen) const
{
    VecCopy(frozen[im_].global_vec(), u_frozen_->global_vec());
    VecCopy(x[im_].global_vec(), m_frozen_->global_vec());
    for (const auto& q : quantities_) VecCopy(x[q.index].global_vec(), q.frozen->global_vec());
    if (gd_) prepare_gibbs_duhem(x, frozen);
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
    const Config block = transport_.block("h");
    try {
        const auto flux = declib::InteriorProduct::create(U_, t.C, make_transport_scheme(block));
        t.F = flux->range();
        t.K = flux->approximate_jacobian_left(*u_frozen_, *quantity(t.ih).frozen);
        const auto regions = ctx_->boundary_regions();
        if (!regions.empty()) t.K = declib::boundary_projection(t.F, regions) * t.K;
        t.KT = declib::transpose(t.K);
        t.d = declib::ExteriorDerivative::create(t.F);
        t.dT = declib::transpose(t.d);
        declib::ExtrusionOptions centered;
        centered.reconstruction = declib::Reconstruction::Centered;
        t.mean = std::make_unique<FaceMean>(*ctx_, U_, t.C, t.F, declib::ExtrusionScheme::create(centered));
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
    const auto mean = [&t](const declib::Expr& c) { return (*face_mean_operator(*t.mean, t.C, t.F))(c); };
    const auto jump = [&t](const declib::Expr& c) { return (*t.dT)(c); };
    if (q.name == "S") return t.entropy->entropy_conserving_buoyancy(s, mean, jump);
    return q.name == "Qv" ? t.entropy->vapour_edge_value(s, mean, jump) : mean(s);
}

void LiePoissonBracket::face_ratio_expression(const StateExprs& x, const GradientExprs& frozen, const GradientExprs& a,
                                              std::vector<declib::Expr>& out) const
{
    namespace vw = declib::valuewise;
    if (!ratios_) throw ConfigError(path_ + ".mixing_ratios", "entropy-conserving needs the entropy moist-shallow-water (model.entropy.type)");
    const auto& t = *ratios_;
    const std::vector<std::pair<declib::Form*, declib::Expr>> at{
        {u_frozen_.get(), limiter_ ? limiter_->side(frozen.at(im_)) : frozen.at(im_)}, {quantity(t.ih).frozen.get(), x.at(t.ih)}};
    const declib::Expr& w = a.at(im_);
    const declib::Expr mass_flux = w ? declib::frozen_apply(t.K, at, w, "mass flux") : declib::Expr{};
    const declib::Expr sc = declib::Expr::constant(t.sc->copy(), "pairing signs of h");
    std::vector<declib::Expr> force; // sigma_a d^T B_a on the faces
    for (const Quantity* q : t.densities) {
        // The entropy-conserving ratio, and in its place inside a step the limited one.
        declib::Expr sigma = two_point(*q) ? two_point_ratio(*q, x) : declib::Expr{};
        if (const auto* l = limiter_ ? limiter_->find(q->index) : nullptr) {
            const declib::Expr limited = limiter_->ratio(*l);
            sigma = sigma ? vw::multiply(limiter_->free(t.F), sigma) + limited : limited;
        }
        if (w) {
            const declib::Expr e = -(*t.d)(vw::multiply(sigma, mass_flux));
            out[q->index] = out[q->index] ? out[q->index] + e : e;
        }
        if (a.at(q->index))
            force.push_back(vw::multiply(sigma, (*t.dT)(vw::multiply((*t.toC)(a.at(q->index)), sc))));
    }
    if (force.empty()) return;
    const declib::Expr e = vw::multiply((*t.UtoM)(declib::frozen_apply(t.KT, at, sum_of_terms(force, t.F), "diamond of the densities")),
                                        declib::Expr::constant(t.sm->copy(), "pairing signs of m"));
    out[im_] = out[im_] ? out[im_] + e : e;
}

void LiePoissonBracket::step_sweep(int sweep, Real dt, const State& x0) const { limiter_->step_sweep(sweep, dt, x0); }

void LiePoissonBracket::build_limiter_graph(const State& Y) const
{
    const auto& t = *ratios_;
    StateExprs x;
    for (std::size_t i = 0; i < Y.size(); ++i) x.push_back(declib::Expr::argument(Y[i].space_ptr(), "x" + std::to_string(i)));
    const declib::Expr u = declib::Expr::argument(U_, "u"), side = limiter_->side(u);
    declib::Form ones = U_->zeros();
    ones.fill(1);
    const declib::Expr one = declib::Expr::constant(std::move(ones), "1");
    const std::vector<std::pair<declib::Form*, declib::Expr>> at{{u_frozen_.get(), side}, {quantity(t.ih).frozen.get(), x.at(t.ih)}};
    const declib::Expr mass = declib::frozen_apply(t.K, at, u, "mass flux"), unit = declib::frozen_apply(t.K, at, one, "mass flux");
    std::vector<declib::Expr> of_flux{mass}, of_unit{unit};
    for (const auto& l : limiter_->densities()) {
        const Quantity& q = quantity(l.index);
        if (two_point(q)) {
            const declib::Expr sigma = two_point_ratio(q, x);
            of_flux.push_back(declib::valuewise::multiply(sigma, mass));
            of_unit.push_back(declib::valuewise::multiply(sigma, unit));
            continue;
        }
        auto c = q.coefficients(x);
        c.insert(c.begin(), {u_frozen_.get(), l.active ? side : u});
        of_flux.push_back(declib::frozen_apply(q.K, c, u, "flux of " + q.name));
        of_unit.push_back(declib::frozen_apply(q.K, c, one, "flux of " + q.name));
    }
    std::vector<declib::Expr> leaves = x, out = of_flux;
    leaves.push_back(u);
    out.insert(out.end(), of_unit.begin(), of_unit.end());
    limiter_graph_ = declib::ComposedOperator::create(out, leaves, "fluxes for the step limiter");
    limiter_fluxes_.clear();
    for (std::size_t k = 0; k < out.size(); ++k) limiter_fluxes_.push_back(t.F->zeros());
}

void LiePoissonBracket::limit_step(const State& Y, const Gradient& g) const
{
    if (!limiter_graph_) build_limiter_graph(Y);
    limiter_->follow(g[im_]);
    limiter_->limit(*limiter_graph_, Y, g[im_], limiter_fluxes_);
}

void LiePoissonBracket::withhold(State& budget) const { limiter_->withhold(budget); }

void LiePoissonBracket::transport(std::size_t var, const declib::Form& w, declib::Form& out) const
{
    if (two_point(quantity(var))) throw Error("lie-poisson: transport() has no entropy-conserving ratios");
    quantity(var).T->apply(w, out);
}

void LiePoissonBracket::diamond(std::size_t var, const declib::Form& B, declib::Form& out) const
{
    if (two_point(quantity(var))) throw Error("lie-poisson: diamond() has no entropy-conserving ratios");
    quantity(var).TT->apply(B, out);
}

std::vector<declib::Expr> LiePoissonBracket::expression(const StateExprs& x, const GradientExprs& frozen,
                                                         const GradientExprs& a) const
{
    namespace vw = declib::valuewise;
    std::vector<declib::Expr> out(x.size());
    auto add = [&out](std::size_t i, const declib::Expr& e) { out[i] = out[i] ? out[i] + e : e; };
    const declib::Expr& w = a.at(im_);
    // The operators read the frozen velocity and the frozen state; the nodes copy them in before every use.
    // Inside a step the limiter holds the sides of the momentum and of the densities with a force.
    const std::pair<declib::Form*, declib::Expr> flow{u_frozen_.get(), frozen.at(im_)};
    const std::pair<declib::Form*, declib::Expr> u{u_frozen_.get(), limiter_ ? limiter_->side(flow.second) : flow.second};
    const std::pair<declib::Form*, declib::Expr> m{m_frozen_.get(), x.at(im_)};
    if (w) {
        if (velocity_gradient_) {
            // 1/2 (A - A^+) w: the skew part of the Lie derivative with the velocity-gradient fiber term.
            add(im_, -0.5 * declib::frozen_apply(A_, {u, m}, w, "momentum advection") +
                         0.5 * declib::frozen_apply(AT_, {u, m}, w, "momentum advection adjoint"));
        } else {
            add(im_, -declib::frozen_apply(A_, {u, m}, w, "momentum advection"));
        }
    }
    if (entropy_ratios_ || limiter_) face_ratio_expression(x, frozen, a, out);
    for (const auto& q : quantities_) {
        if (two_point(q)) continue;
        auto c = q.coefficients(x);
        const auto* limited = limiter_ ? limiter_->find(q.index) : nullptr;
        c.insert(c.begin(), !limiter_ || q.name == "h" || q.name == "S" ? u : flow);
        const auto own = [&](const declib::Expr& e) { return limited ? vw::multiply(limiter_->free(e.space()), e) : e; };
        if (w) add(q.index, -own(declib::frozen_apply(q.T, c, w, "transport of " + q.name)));
        if (a.at(q.index)) add(im_, own(declib::frozen_apply(q.TT, c, a.at(q.index), "diamond of " + q.name)));
    }
    if (gd_) gibbs_duhem_expression(x, frozen, a, out);
    if (coriolis_kind_ && w) {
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
    std::vector<declib::Expr> delta;
    if (!expanding_) {
        // The face values rho_f - mean(rho), s_f - mean(s) and rho_f u_k - mean(m_k) as a graph of the state and
        // the gradient: the point values of the cells, their face means and jumps, and the Gibbs-Duhem node.
        const declib::Expr Br = or_zero(frozen.at(ir), vars_->dual_space((*vars_)[ir].name)),
                           Bs = or_zero(frozen.at(is), vars_->dual_space((*vars_)[is].name)),
                           Bm = or_zero(frozen.at(im), vars_->dual_space((*vars_)[im].name));
        const declib::Expr sc = declib::Expr::constant(g.sc->copy(), "pairing signs of rho");
        const declib::Expr sm = declib::Expr::constant(g.sm->copy(), "pairing signs of m");
        const declib::Expr vol = declib::Expr::constant(g.vol->copy(), "|cell|");
        const declib::Expr mask = declib::Expr::constant(g.mask->copy(), "interior faces");
        const auto mean = face_mean_operator(*g.fm, g.C, g.F);
        const declib::Expr su = vw::multiply((*g.UtoM)(Bm), sm);
        std::vector<declib::Expr> u, mc;
        declib::Expr u2;
        for (int k = 0; k < n; ++k) {
            u.push_back((*g.pick[static_cast<std::size_t>(k)])(su));
            mc.push_back(vw::divide((*g.pick[static_cast<std::size_t>(k)])(x.at(im)), vol));
            const declib::Expr uk2 = vw::multiply(u.back(), u.back());
            u2 = u2 ? u2 + uk2 : uk2;
        }
        const declib::Expr mu = vw::multiply((*g.toC.at(ir))(Br), sc) + 0.5 * u2;
        const declib::Expr T = vw::multiply((*g.toC.at(is))(Bs), sc);
        const declib::Expr rho = vw::divide(x.at(ir), vol), s = vw::divide(x.at(is), vol);
        const std::vector<declib::Expr> in{(*mean)(mu),  (*g.dT)(mu),  (*mean)(T), (*g.dT)(T),
                                           (*mean)(rho), (*g.dT)(rho), mask};
        const auto faces = point_nodes(
            "Gibbs-Duhem face values", in, PointLayout{std::vector<int>(in.size(), 1), {g.F, g.F}, {1, 1}, point_jacobians_},
            GibbsDuhemFaceKernel{g.fluid, {gd_adaptive_jump, gd_quadrature_tol, gd_max_depth}});
        const declib::Expr &rf = faces[0], &sf = faces[1];
        delta.push_back(vw::multiply(mask, rf - (*mean)(rho)));
        delta.push_back(vw::multiply(mask, sf - (*mean)(s)));
        for (int k = 0; k < n; ++k)
            delta.push_back(vw::multiply(mask, vw::multiply(rf, (*mean)(u[static_cast<std::size_t>(k)])) -
                                                   (*mean)(mc[static_cast<std::size_t>(k)])));
    } else {
        // Expanding faces blend in upwind-biased reconstructions with a compression switch: the face values
        // stay frozen coefficients of the state and the frozen gradient (prepare_gibbs_duhem()).
        const std::vector<declib::Expr> inputs{x.at(ir), x.at(is), x.at(im), or_zero(frozen.at(ir), vars_->dual_space((*vars_)[ir].name)),
                                               or_zero(frozen.at(is), vars_->dual_space((*vars_)[is].name)),
                                               or_zero(frozen.at(im), vars_->dual_space((*vars_)[im].name))};
        // The node keeps its own copies: conservative_fluxes() prepares the same forms at other points.
        std::vector<declib::Form*> faces;
        for (auto& f : g.node_out) faces.push_back(f.get());
        delta = frozen_nodes(
            "Gibbs-Duhem face values", inputs, faces,
            [this, ir, is, im](const std::vector<const declib::Form*>& in, const std::vector<declib::Form*>& out) {
                auto& g = *gd_;
                State& xs = *g.xs;
                Gradient& fs = *g.fs;
                VecCopy(in[0]->global_vec(), xs[ir].global_vec());
                VecCopy(in[1]->global_vec(), xs[is].global_vec());
                VecCopy(in[2]->global_vec(), xs[im].global_vec());
                VecCopy(in[3]->global_vec(), fs[ir].global_vec());
                VecCopy(in[4]->global_vec(), fs[is].global_vec());
                VecCopy(in[5]->global_vec(), fs[im].global_vec());
                // The upwind-biased reconstructions read the frozen velocity and densities.
                VecCopy(in[5]->global_vec(), u_frozen_->global_vec());
                VecCopy(in[0]->global_vec(), quantity(ir).frozen->global_vec());
                VecCopy(in[1]->global_vec(), quantity(is).frozen->global_vec());
                prepare_gibbs_duhem(xs, fs);
                VecCopy(g.drho->global_vec(), out[0]->global_vec());
                VecCopy(g.ds->global_vec(), out[1]->global_vec());
                for (std::size_t k = 0; k < g.dm.size(); ++k) VecCopy(g.dm[k]->global_vec(), out[2 + k]->global_vec());
            });
    }
    // a_t -= d(delta_a G w), m_k,t -= d(delta_m,k G w), and m_t += S G^T (sum_a delta_a d^T S_c B_a + sum_k
    // delta_m,k d^T S_m,k w_k), with S the pairing signs.
    const declib::Expr& w = a.at(im);
    const declib::Expr sc = declib::Expr::constant(g.sc->copy(), "pairing signs of rho");
    const declib::Expr sm = declib::Expr::constant(g.sm->copy(), "pairing signs of m");
    const declib::Expr Gw = w ? (*g.G)(w) : declib::Expr{};
    std::vector<declib::Expr> Y;
    const std::size_t dens[2] = {ir, is};
    for (int j = 0; j < 2; ++j) {
        const declib::Expr& dj = delta[static_cast<std::size_t>(j)];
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
    if (!Y.empty()) add(im, vw::multiply((*g.UtoM)((*g.GT)(sum_of_terms(Y, g.F))), sm));
}

void LiePoissonBracket::bind_energy(const Hamiltonian& H)
{
    if (!gibbs_duhem_) return;
    const auto* fluid = dynamic_cast<const FluidHamiltonian*>(&H);
    if (!fluid || !fluid->has_intensive_state())
        throw ConfigError(path_ + ".face_means", "gibbs-duhem needs a fluid Hamiltonian with an invertible equation of "
                                                 "state (compressible-euler)");
    gd_ = std::make_unique<GibbsDuhem>();
    auto& g = *gd_;
    g.fluid = fluid;
    g.n = ctx_->dim();
    const std::string rname = fluid->mass_variable(), sname = fluid->entropy_variable();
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
        // fix_right() and fix_left() hold their forms by reference: keep them.
        g.vol = std::make_unique<declib::Form>(g.C->zeros());
        g.vol->fill(0).axpy(1, ctx_->cell_volumes());
        {
            ReadArray v(*g.vol);
            g.volume.assign(static_cast<std::size_t>(local_size(*g.vol)), 0);
            for (std::size_t c = 0; c < g.volume.size(); ++c) g.volume[c] = PetscRealPart(v.a[c]);
        }
        g.G = ip->fix_right(*g.vol);
        g.ones = std::make_unique<declib::Form>(U_->zeros());
        g.ones->fill(1);
        g.avg = ip->fix_left(*g.ones);
        g.avg_den = std::make_unique<declib::Form>(g.F->zeros());
        g.avg->apply(*g.vol, *g.avg_den);
        g.fm = std::make_unique<FaceMean>(*ctx_, U_, g.C, g.F, make_transport_scheme(block));
    } catch (const declib::Error& e) {
        throw ConfigError(path_ + ".face_means", e.what());
    }
    g.cells = local_size(g.C->zeros());
    g.mask = std::make_unique<declib::Form>(g.F->zeros());
    g.mask->fill(1);
    const auto regions = ctx_->boundary_regions();
    if (!regions.empty()) {
        declib::Form ones = g.F->zeros();
        ones.fill(1);
        declib::boundary_projection(g.F, regions)->apply(ones, *g.mask);
    }
    g.faces = local_size(*g.mask);
    for (auto* f : {&g.drho, &g.ds, &g.Gw, &g.Y, &g.f1}) *f = std::make_unique<declib::Form>(g.F->zeros());
    for (auto* f : {&g.c1, &g.c2}) *f = std::make_unique<declib::Form>(g.C->zeros());
    for (int a = 0; a < g.n; ++a) g.dm.push_back(std::make_unique<declib::Form>(g.F->zeros()));
    g.sign_c = declib::TopologicalPairing::signs(*g.C);
    g.sign_m = declib::TopologicalPairing::signs(*M_);
    // |f| nu_k on every face: the centered face flux of the unit vector field e_k.
    for (int k = 0; k < g.n; ++k) {
        declib::Form e = U_->zeros();
        {
            WriteArray w(e);
            const PetscScalar* sm;
            VecGetArrayRead(g.sign_m, &sm);
            for (PetscInt c = 0; c < g.cells; ++c) w.a[c * g.n + k] = sm[c * g.n + k];
            VecRestoreArrayRead(g.sign_m, &sm);
        }
        g.area.push_back(std::make_unique<declib::Form>(g.F->zeros()));
        g.G->apply(e, *g.area.back());
    }
    g.sc = std::make_unique<declib::Form>(g.C->zeros());
    VecCopy(g.sign_c, g.sc->global_vec());
    g.sm = std::make_unique<declib::Form>(M_->zeros());
    VecCopy(g.sign_m, g.sm->global_vec());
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
    for (int k = 0; k < g.n + 2; ++k) g.node_out.push_back(std::make_unique<declib::Form>(g.F->zeros()));
    g.xs = std::make_unique<State>(vars_->make_state());
    g.fs = std::make_unique<Gradient>(vars_->make_gradient());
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
                scheme = declib::ExtrusionScheme::create(opt);
            } else {
                scheme = make_transport_scheme(t);
            }
            declib::MixingRatio mr;
            mr.carrier = quantity(g.irho).frozen.get();
            g.ip_rho = declib::InteriorProduct::create(U_, g.C, scheme);
            g.ip_s = declib::InteriorProduct::create(U_, g.C, scheme, mr);
        } catch (const declib::Error& e) {
            throw ConfigError(path_ + ".expanding_faces" + (t.is_null() ? "" : ".transport"), e.what());
        }
        // +e and -e: the unit fields along every axis, whose upwind sides are the two cells of each face.
        g.eplus = std::make_unique<declib::Form>(U_->zeros());
        VecCopy(g.sign_m, g.eplus->global_vec());
        g.eminus = std::make_unique<declib::Form>(U_->zeros());
        g.eminus->axpy(-1, *g.eplus);
        g.earea = std::make_unique<declib::Form>(g.F->zeros());
        g.G->apply(*g.eplus, *g.earea);
        g.f2 = std::make_unique<declib::Form>(g.F->zeros());
    }
}

const std::vector<Real>* LiePoissonBracket::compression_indicator() const noexcept
{
    return gd_ && expanding_ ? &gd_->chi : nullptr;
}

void LiePoissonBracket::prepare_gibbs_duhem(const State& x, const Gradient& frozen) const
{
    auto& g = *gd_;
    const int n = g.n;
    const PetscInt N = g.cells;
    // Cell point values: rho, s, m_k and, from the frozen gradient, u_k, mu = B_rho + |u|^2 / 2, T.
    std::vector<Real> rho(N), s(N), mu(N), T(N), u(N * n), m(N * n);
    {
        ReadArray xr(x[g.irho]), xs(x[g.is]), xm(x[im_]), gr(frozen[g.irho]), gs(frozen[g.is]), gm(frozen[im_]);
        const PetscScalar *sc, *sm;
        VecGetArrayRead(g.sign_c, &sc);
        VecGetArrayRead(g.sign_m, &sm);
        for (PetscInt c = 0; c < N; ++c) {
            const Real V = g.volume[static_cast<std::size_t>(c)];
            rho[c] = PetscRealPart(xr.a[c]) / V;
            s[c] = PetscRealPart(xs.a[c]) / V;
            Real u2 = 0;
            for (int a = 0; a < n; ++a) {
                const PetscInt i = c * n + a;
                u[i] = PetscRealPart(sm[i] * gm.a[i]);
                m[i] = PetscRealPart(xm.a[i]) / V;
                u2 += u[i] * u[i];
            }
            mu[c] = PetscRealPart(sc[c] * gr.a[c]) + 0.5 * u2;
            T[c] = PetscRealPart(sc[c] * gs.a[c]);
        }
        VecRestoreArrayRead(g.sign_c, &sc);
        VecRestoreArrayRead(g.sign_m, &sm);
    }
    // Face means and jumps.
    auto to_faces = [&](const std::vector<Real>& v, int stride, int comp, std::vector<Real>& mean, std::vector<Real>* jump) {
        {
            WriteArray c1(*g.c1);
            for (PetscInt c = 0; c < N; ++c) c1.a[c] = v[c * stride + comp];
        }
        g.mean(*g.c1, *g.f1);
        {
            ReadArray f(*g.f1);
            mean.assign(f.a, f.a + g.faces);
            for (auto& q : mean) q = PetscRealPart(q);
        }
        if (jump) {
            g.d->apply_transpose(*g.c1, *g.f1);
            ReadArray f(*g.f1);
            jump->resize(g.faces);
            for (PetscInt k = 0; k < g.faces; ++k) (*jump)[k] = PetscRealPart(f.a[k]);
        }
    };
    std::vector<Real> mr, jr, ms, mmu, jmu, mT, jT;
    to_faces(rho, 1, 0, mr, &jr);
    to_faces(s, 1, 0, ms, nullptr);
    to_faces(mu, 1, 0, mmu, &jmu);
    to_faces(T, 1, 0, mT, &jT);
    std::vector<std::vector<Real>> mu_k(n), mm_k(n);
    g.ju.resize(static_cast<std::size_t>(n));
    for (int a = 0; a < n; ++a) {
        to_faces(u, n, a, mu_k[a], &g.ju[a]);
        to_faces(m, n, a, mm_k[a], nullptr);
    }
    {
        // mean(B) with B = mu - |u|^2 / 2 the frozen gradient in rho.
        std::vector<Real> B(N);
        for (PetscInt c = 0; c < N; ++c) {
            Real u2 = 0;
            for (int a = 0; a < n; ++a) u2 += u[c * n + a] * u[c * n + a];
            B[c] = mu[c] - 0.5 * u2;
        }
        to_faces(B, 1, 0, g.Bbar, nullptr);
    }
    g.Tbar = mT;
    g.ubar = mu_k;
    const auto nf = static_cast<std::size_t>(g.faces);
    g.rf.assign(nf, 0);
    g.sf.assign(nf, 0);
    g.pbar.assign(nf, 0);
    g.jp.assign(nf, 0);
    // Expanding faces: the reconstructions of rho and s from the two sides of every face (the bounded
    // interior products of the unit fields +e and -e over their face areas), the mean sound speed and the
    // centered normal velocity along +e.
    std::vector<Real> rside[2], sside[2], cbar, un, farea;
    if (expanding_) {
        auto side = [&g](const declib::InteriorProduct& ip, const declib::Form& e, const declib::Form& a, Real sign,
                         std::vector<Real>& out) {
            ip.apply(e, a, *g.f2);
            ReadArray f(*g.f2), ea(*g.earea);
            out.assign(static_cast<std::size_t>(g.faces), 0);
            for (PetscInt k = 0; k < g.faces; ++k)
                if (PetscRealPart(ea.a[k]) != 0) out[k] = sign * PetscRealPart(f.a[k]) / PetscRealPart(ea.a[k]);
        };
        const auto& qr = quantity(g.irho);
        const auto& qs = quantity(g.is);
        side(*g.ip_rho, *g.eplus, *qr.frozen, 1, rside[0]);
        side(*g.ip_rho, *g.eminus, *qr.frozen, -1, rside[1]);
        side(*g.ip_s, *g.eplus, *qs.frozen, 1, sside[0]);
        side(*g.ip_s, *g.eminus, *qs.frozen, -1, sside[1]);
        CellThermodynamics th;
        g.fluid->thermodynamics(x, th);
        std::vector<Real> c(N);
        for (PetscInt i = 0; i < N; ++i) c[i] = std::sqrt(std::max<Real>(th.sound_speed2[i], 0));
        to_faces(c, 1, 0, cbar, nullptr);
        g.G->apply(*u_frozen_, *g.f2);
        ReadArray Gu(*g.f2), ea(*g.earea);
        un.assign(static_cast<std::size_t>(g.faces), 0);
        farea.assign(static_cast<std::size_t>(g.faces), 0);
        for (PetscInt k = 0; k < g.faces; ++k) {
            farea[k] = std::abs(PetscRealPart(ea.a[k]));
            if (farea[k] > 0) un[k] = PetscRealPart(Gu.a[k]) / PetscRealPart(ea.a[k]);
        }
        g.chi.assign(static_cast<std::size_t>(g.faces), 1);
    }
    std::deque<ReadArray> area;
    if (expanding_)
        for (int k = 0; k < n; ++k) area.emplace_back(*g.area[k]);
    Real expanding_sum = 0, interior_faces = 0;
    // The Gibbs-Duhem face values (symmetrized Itoh-Abe) and their differences from the centered ones.
    ReadArray mk(*g.mask);
    WriteArray dr(*g.drho), dsf(*g.ds);
    std::vector<WriteArray> dmk;
    dmk.reserve(static_cast<std::size_t>(n));
    for (int a = 0; a < n; ++a) dmk.emplace_back(*g.dm[a]);
    const detail::GibbsDuhemQuadrature quadrature{gd_adaptive_jump, gd_quadrature_tol, gd_max_depth};
    for (PetscInt f = 0; f < g.faces; ++f) {
        dr.a[f] = dsf.a[f] = 0;
        for (int a = 0; a < n; ++a) dmk[a].a[f] = 0;
        if (PetscRealPart(mk.a[f]) == 0) continue;
        detail::GibbsDuhemFace<Real> F;
        detail::gibbs_duhem_ends(*g.fluid, mmu[f], jmu[f], mT[f], jT[f], mr[f], jr[f], F);
        const Real dmu = F.dmu, dT = F.dT, cr = F.cr, pA = F.A.p, pB = F.B.p;
        // The compression indicator chi: 1 where the face is compressed ((u_A - u_B) . nu >= 0, nu pointing
        // from A to B), falling to 0 as the expansion rate reaches width x the mean sound speed.
        Real chi = 1, rw = 0, sw = 0;
        if (expanding_) {
            Real jun = 0;
            for (int a = 0; a < n; ++a) jun += g.ju[a][f] * PetscRealPart(area[a].a[f]);
            const Real expansion = -jun / farea[f];
            if (expansion > 0) {
                const Real scale = expanding_width_ * cbar[f];
                chi = scale > 0 ? std::max<Real>(0, 1 - expansion / scale) : 0;
            }
            if (chi < 1) {
                // The upwind-biased values: from the left of the face (the upwind side of +e) with weight
                // theta(u_n), from the right with 1 - theta. s is reconstructed as a mixing ratio of rho, so
                // cells of equal specific entropy give s_w = sigma rho_w.
                const Real delta = switch_width_ * cbar[f];
                const Real theta = delta > 0 ? 0.5 * (1 + std::tanh(un[f] / delta)) : (un[f] >= 0 ? 1.0 : 0.0);
                rw = theta * rside[0][f] + (1 - theta) * rside[1][f];
                sw = theta * sside[0][f] + (1 - theta) * sside[1][f];
                // The momentum defect of the blend is (1 - chi) (rho_w [mu] + s_w [T] - [p]): keep it below
                // defect_bound x the acoustic momentum flux rho c [u_n] of the expansion. At a contact
                // ([p] = 0 with jumps of mu and T) this returns the face to the Gibbs-Duhem values.
                const Real defect = std::abs(rw * dmu + sw * dT - (pA - pB));
                const Real budget = defect_bound_ * cr * cbar[f] * expansion;
                if (!(budget > 0)) chi = 1;
                else if ((1 - chi) * defect > budget) chi = 1 - budget / defect;
            }
            g.chi[f] = chi;
            expanding_sum += 1 - chi;
            interior_faces += 1;
        }
        if (chi > 0) {
            detail::gibbs_duhem_integrals(*g.fluid, quadrature, F);
            detail::gibbs_duhem_correct(F);
        }
        Real rf = F.rf, sf = F.sf; // zero when fully expanding: no line integral
        Real jp = pA - pB;
        if (chi < 1) {
            rf = chi * rf + (1 - chi) * rw;
            sf = chi * sf + (1 - chi) * sw;
            // The energy flux of the bracket holds rho_f [mu] + s_f [T] in place of [p].
            jp = rf * dmu + sf * dT;
        }
        dr.a[f] = rf - mr[f];
        dsf.a[f] = sf - ms[f];
        for (int a = 0; a < n; ++a) dmk[a].a[f] = rf * mu_k[a][f] - mm_k[a][f];
        g.rf[f] = rf;
        g.sf[f] = sf;
        g.pbar[f] = 0.5 * (pA + pB);
        g.jp[f] = jp;
    }
    if (expanding_) {
        Real loc[2] = {expanding_sum, interior_faces}, glob[2];
        MPI_Allreduce(loc, glob, 2, MPIU_REAL, MPIU_SUM, PetscObjectComm(reinterpret_cast<PetscObject>(g.mask->global_vec())));
        g.expanding_fraction = glob[1] > 0 ? glob[0] / glob[1] : 0;
    }
}

bool LiePoissonBracket::conservative_fluxes(const State& x, const Gradient& frozen, std::vector<declib::Form>& flux) const
{
    if (!gd_) return false;
    if (velocity_gradient_)
        throw Error("lie-poisson: the conservative fluxes need momentum_advection: adjoint-fiber");
    prepare(x, frozen);
    auto& g = *gd_;
    const int n = g.n;
    const auto nc = static_cast<std::size_t>(n) + 2;
    if (flux.size() != nc) {
        flux.clear();
        for (std::size_t k = 0; k < nc; ++k) flux.push_back(g.F->zeros());
    }
    g.G->apply(*u_frozen_, *g.Gw);
    ReadArray Gu(*g.Gw), mk(*g.mask);
    std::deque<ReadArray> area;
    for (int k = 0; k < n; ++k) area.emplace_back(*g.area[k]);
    std::deque<WriteArray> out;
    for (auto& f : flux) out.emplace_back(f);
    for (PetscInt f = 0; f < g.faces; ++f) {
        for (std::size_t k = 0; k < nc; ++k) out[k].a[f] = 0;
        if (PetscRealPart(mk.a[f]) == 0) continue;
        const Real U = PetscRealPart(Gu.a[f]), rf = g.rf[f];
        Real ub2 = 0, jun = 0;
        for (int k = 0; k < n; ++k) {
            const Real a = PetscRealPart(area[k].a[f]);
            ub2 += g.ubar[k][f] * g.ubar[k][f];
            jun += g.ju[k][f] * a;
            out[1 + k].a[f] = rf * g.ubar[k][f] * U + g.pbar[f] * a;
        }
        out[0].a[f] = rf * U;
        out[nc - 1].a[f] = (rf * (g.Bbar[f] + ub2) + g.sf[f] * g.Tbar[f]) * U - 0.25 * jun * g.jp[f];
    }
    return true;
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
    if (static_cast<std::size_t>(local_size(C->zeros())) * static_cast<std::size_t>(n) != M_->local_size())
        throw ConfigError(path_, "open boundaries need the densities and m to share their cells (twisted-on-primal)");
    // Fluxes of the densities: the range of i_w on the density space.
    F_ = declib::InteriorProduct::create(U_, C, declib::ExtrusionScheme::upwind())->range();
    dF_ = declib::ExteriorDerivative::create(F_);
    {
        declib::Form ones = C->zeros();
        ones.fill(1);
        orient_ = std::make_unique<declib::Form>(F_->zeros());
        dF_->apply_transpose(ones, *orient_);
    }
    for (int b = 0; b < n; ++b) {
        // |f| nu_b on the faces (nu the face orientation), times the incidence: |f| n_b outward.
        auto e = F_->from_function(
            [b](std::span<const Real>, std::span<Scalar> v) {
                for (std::size_t k = 0; k < v.size(); ++k) v[k] = (static_cast<int>(k) == b) ? 1 : 0;
            },
            declib::FieldKind::NMinusOneForm);
        VecPointwiseMult(e.global_vec(), e.global_vec(), orient_->global_vec());
        area_.push_back(std::make_unique<declib::Form>(std::move(e)));
    }
    face_volume_ = std::make_unique<declib::Form>(F_->zeros());
    {
        declib::Form vol = C->zeros();
        vol.fill(0).axpy(1, ctx_->cell_volumes());
        dF_->apply_transpose(vol, *face_volume_);
        VecPointwiseMult(face_volume_->global_vec(), face_volume_->global_vec(), orient_->global_vec());
    }
    for (const auto& seg : ctx_->boundary_segments()) {
        if (seg.type != BoundaryType::Transmissive && seg.type != BoundaryType::Inflow) continue;
        const int a = seg.axis, side = seg.side;
        OpenFace f;
        f.axis = a;
        f.side = side;
        f.segment = seg.index;
        f.inflow = seg.type == BoundaryType::Inflow;
        const auto P = declib::boundary_projection(
            F_, {declib::BoundaryRegion::face(a, side == 0 ? declib::Side::Low : declib::Side::High)});
        declib::Form ones = F_->zeros();
        ones.fill(1);
        f.mask = std::make_unique<declib::Form>(F_->zeros());
        P->apply(ones, *f.mask);
        VecAYPX(f.mask->global_vec(), -1.0, ones.global_vec()); // 1 - P 1: the faces of this side
        // A face belongs to the first segment of its side whose box holds the face centre: the
        // fraction of each face's area inside, rounded. With A_b the flux of e_b through the face and
        // I_b the flux of e_b times the indicator, the fraction is sum_b I_b A_b / sum_b A_b^2 (exact
        // for a plane face; on a rectilinear face only b = a contributes).
        const auto side_segments = ctx_->segments(a, side);
        if (side_segments.size() > 1 || seg.bounded) {
            const PetscInt nfl = local_size(*f.mask);
            std::vector<Real> num(static_cast<std::size_t>(nfl), 0), den(static_cast<std::size_t>(nfl), 0);
            for (int b = 0; b < n; ++b) {
                auto inside = F_->from_function(
                    [&](std::span<const Real> x, std::span<Scalar> v) {
                        const BoundarySegment* first = nullptr;
                        for (const auto* s : side_segments)
                            if (s->contains(x)) {
                                first = s;
                                break;
                            }
                        for (std::size_t k = 0; k < v.size(); ++k)
                            v[k] = (static_cast<int>(k) == b && first == &seg) ? 1 : 0;
                    },
                    declib::FieldKind::NMinusOneForm);
                ReadArray in(inside), wh(*area_[b]), o(*orient_);
                for (PetscInt i = 0; i < nfl; ++i) {
                    // area_ carries the incidence o = +-1 on boundary faces: undo it.
                    const Real w = PetscRealPart(wh.a[i] * o.a[i]);
                    num[i] += PetscRealPart(in.a[i]) * w;
                    den[i] += w * w;
                }
            }
            WriteArray m(*f.mask);
            for (PetscInt i = 0; i < nfl; ++i) {
                if (PetscRealPart(m.a[i]) == 0) continue;
                m.a[i] = (den[i] != 0 && num[i] / den[i] >= 0.5) ? m.a[i] : PetscScalar(0);
            }
        }
        if (f.inflow) {
            f.ghost = std::make_unique<State>(vars.make_state());
            f.ghost_dH = std::make_unique<Gradient>(vars.make_gradient());
        }
        open_.push_back(std::move(f));
    }
    open_scratch_ = std::make_unique<OpenScratch>();
    sign_m_ = declib::TopologicalPairing::signs(*M_);
    for (const auto& q : quantities_) sign_q_.push_back(declib::TopologicalPairing::signs(*vars.space(q.name)));

    // The constants of boundary_expression().
    auto g = std::make_unique<OpenGraph>();
    g->dFT = declib::transpose(dF_);
    g->orient = std::make_unique<declib::Form>(orient_->copy());
    g->mask = std::make_unique<declib::Form>(F_->zeros());
    g->area = std::make_unique<declib::Form>(F_->zeros());
    g->inv_vol = std::make_unique<declib::Form>(F_->zeros());
    for (int b = 0; b < n; ++b) g->nrm.push_back(std::make_unique<declib::Form>(F_->zeros()));
    {
        const PetscInt nf = local_size(*orient_);
        std::vector<Real> open(static_cast<std::size_t>(nf), 0);
        for (const auto& f : open_) {
            ReadArray m(*f.mask);
            for (PetscInt i = 0; i < nf; ++i)
                if (PetscRealPart(m.a[i]) != 0) open[static_cast<std::size_t>(i)] = 1;
        }
        ReadArray vol(*face_volume_);
        std::deque<ReadArray> ar;
        for (int b = 0; b < n; ++b) ar.emplace_back(*area_[b]);
        WriteArray mk(*g->mask), A(*g->area), iv(*g->inv_vol);
        std::deque<WriteArray> nb;
        for (auto& f : g->nrm) nb.emplace_back(*f);
        for (PetscInt i = 0; i < nf; ++i) {
            Real area2 = 0;
            for (int b = 0; b < n; ++b) area2 += PetscRealPart(ar[b].a[i]) * PetscRealPart(ar[b].a[i]);
            if (!open[static_cast<std::size_t>(i)] || area2 == 0) continue;
            const PetscScalar area = std::sqrt(area2);
            mk.a[i] = 1;
            A.a[i] = area;
            iv.a[i] = 1.0 / vol.a[i];
            for (int b = 0; b < n; ++b) nb[b].a[i] = ar[b].a[i] / area;
        }
    }
    g->sm = std::make_unique<declib::Form>(M_->zeros());
    VecCopy(sign_m_, g->sm->global_vec());
    for (std::size_t i = 0; i < quantities_.size(); ++i) {
        const auto& V = vars.space(quantities_[i].name);
        g->sq.push_back(std::make_unique<declib::Form>(V->zeros()));
        VecCopy(sign_q_[i], g->sq.back()->global_vec());
        g->qtoC.push_back(declib::layout_identity(vars.dual_space(quantities_[i].name), V));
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

std::vector<declib::Expr> LiePoissonBracket::boundary_expression(const StateExprs& x, const GradientExprs& frozen) const
{
    if (open_.empty()) return {};
    namespace vw = declib::valuewise;
    const auto& g = *open_graph_;
    const int n = ctx_->dim();
    const std::size_t nq = quantities_.size();
    const Real fiber_weight = velocity_gradient_ ? 0.5 : 1.0;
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
    const std::vector<declib::Expr> fi = faces_of(q, x.at(im_), or_zero(frozen.at(im_), U_), B);
    // Exterior values: the interior ones on transmissive faces, the inflow state's on inflow faces.
    std::vector<declib::Expr> fe = fi;
    for (const auto& face : open_) {
        if (!face.inflow) continue;
        std::vector<declib::Expr> gq, gB;
        for (const auto& qq : quantities_) {
            gq.push_back(declib::Expr::parameter((*face.ghost)[qq.index], "inflow " + qq.name));
            gB.push_back(declib::Expr::parameter((*face.ghost_dH)[qq.index], "inflow gradient of " + qq.name));
        }
        const auto fg = faces_of(gq, declib::Expr::parameter((*face.ghost)[im_], "inflow m"),
                                 declib::Expr::parameter((*face.ghost_dH)[im_], "inflow u"), gB);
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
    auto upwind = [&](std::size_t k) {
        return vw::multiply(vw::multiply(theta, fi[k]) + vw::multiply(other, fe[k]), inv_vol);
    };
    const declib::Expr flux = vw::multiply(area, uf);
    std::vector<declib::Expr> dep(nq + static_cast<std::size_t>(n));
    declib::Expr diamond, fib;
    for (std::size_t i = 0; i < nq; ++i) {
        const declib::Expr a_up = upwind(i);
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
    const declib::Expr pressure = 0.5 * (diamond + fiber_weight * fib);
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
    return out;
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
    const int n = ctx_->dim();
    const std::size_t nq = quantities_.size();
    const Real fiber_weight = velocity_gradient_ ? 0.5 : 1.0;
    const PetscInt nf = local_size(*orient_);

    // Cell values brought to the boundary faces: phi_f = o_f (d^T phi)_f on a boundary face.
    // Per side: interior values (from x, dH) and exterior values (ghost, or the same for transmissive).
    // Layout of the cell arrays: densities [nq], m [n], u [n], B [nq].
    const std::size_t nv = 2 * nq + 2 * static_cast<std::size_t>(n);
    auto cell_fields = [&](const State& X, const Gradient& G, std::vector<declib::Form>& out) {
        const auto& C = X[quantities_[0].index].space_ptr();
        if (out.size() != nv) {
            out.clear();
            for (std::size_t k = 0; k < nv; ++k) out.push_back(C->zeros());
        }
        const PetscInt cells = local_size(out[0]);
        std::deque<WriteArray> w;
        for (auto& f : out) w.emplace_back(f);
        ReadArray m(X[im_]), u(G[im_]);
        const PetscScalar* sm = nullptr;
        VecGetArrayRead(sign_m_, &sm);
        for (PetscInt c = 0; c < cells; ++c)
            for (int k = 0; k < n; ++k) {
                w[nq + k].a[c] = m.a[c * n + k];
                w[nq + n + k].a[c] = sm[c * n + k] * u.a[c * n + k];
            }
        VecRestoreArrayRead(sign_m_, &sm);
        for (std::size_t i = 0; i < nq; ++i) {
            ReadArray a(X[quantities_[i].index]), B(G[quantities_[i].index]);
            const PetscScalar* sq = nullptr;
            VecGetArrayRead(sign_q_[i], &sq);
            for (PetscInt c = 0; c < cells; ++c) {
                w[i].a[c] = a.a[c];
                w[nq + 2 * n + i].a[c] = sq[c] * B.a[c];
            }
            VecRestoreArrayRead(sign_q_[i], &sq);
        }
    };
    auto to_faces = [&](const std::vector<declib::Form>& cells, std::vector<declib::Form>& faces) {
        if (faces.size() != cells.size()) {
            faces.clear();
            for (std::size_t k = 0; k < cells.size(); ++k) faces.push_back(F_->zeros());
        }
        for (std::size_t k = 0; k < cells.size(); ++k) {
            dF_->apply_transpose(cells[k], faces[k]);
            VecPointwiseMult(faces[k].global_vec(), faces[k].global_vec(), orient_->global_vec());
        }
    };

    auto& sc = *open_scratch_;
    auto& cin = sc.cin;
    auto& fin = sc.fin;
    auto& cg = sc.cg;
    auto& fg = sc.fg;
    auto& dep = sc.dep;
    cell_fields(x, dH, cin);
    to_faces(cin, fin);

    // Face tendencies, deposited on the boundary cells by d(o * value).
    if (dep.empty())
        for (std::size_t k = 0; k < nq + static_cast<std::size_t>(n); ++k) dep.push_back(F_->zeros());
    for (auto& f : dep) f.fill(0);
    for (const auto& face : open_) {
        const std::vector<declib::Form>* fext = &fin;
        if (face.inflow) {
            if (!face.have_ghost)
                throw Error("lie-poisson: no inflow state for " + ctx_->boundary_segments().at(face.segment).path);
            cell_fields(*face.ghost, *face.ghost_dH, cg);
            to_faces(cg, fg);
            fext = &fg;
        }
        ReadArray mask(*face.mask);
        std::deque<ReadArray> ri, re, ar;
        for (const auto& f : fin) ri.emplace_back(f);
        for (const auto& f : *fext) re.emplace_back(f);
        ReadArray vol(*face_volume_);
        for (int b = 0; b < n; ++b) ar.emplace_back(*area_[b]);
        std::deque<WriteArray> wd;
        for (auto& f : dep) wd.emplace_back(f);
        for (PetscInt f = 0; f < nf; ++f) {
            if (PetscRealPart(mask.a[f]) == 0) continue;
            Real area2 = 0;
            for (int b = 0; b < n; ++b) area2 += PetscRealPart(ar[b].a[f]) * PetscRealPart(ar[b].a[f]);
            if (area2 == 0) continue;
            const PetscScalar area = std::sqrt(area2), V = vol.a[f];
            PetscScalar nrm[3] = {0, 0, 0};
            for (int b = 0; b < n; ++b) nrm[b] = ar[b].a[f] / area;
            PetscScalar uci = 0, uge = 0;
            for (int b = 0; b < n; ++b) {
                uci += nrm[b] * ri[nq + n + b].a[f];
                uge += nrm[b] * re[nq + n + b].a[f];
            }
            const PetscScalar uf = 0.5 * (uci + uge);
            const bool out = PetscRealPart(uf) >= 0;
            const auto& up = out ? ri : re;
            PetscScalar diamond = 0;
            for (std::size_t i = 0; i < nq; ++i) {
                const PetscScalar a_up = up[i].a[f] / V;
                wd[i].a[f] -= area * a_up * uf;
                diamond += a_up * (ri[nq + 2 * n + i].a[f] - re[nq + 2 * n + i].a[f]);
            }
            PetscScalar fib = 0;
            for (int k = 0; k < n; ++k) {
                const PetscScalar m_up = up[nq + k].a[f] / V;
                wd[nq + k].a[f] -= area * m_up * uf;
                fib += m_up * (ri[nq + n + k].a[f] - re[nq + n + k].a[f]);
            }
            for (int k = 0; k < n; ++k)
                wd[nq + k].a[f] += nrm[k] * area * 0.5 * (diamond + fiber_weight * fib);
        }
    }
    // Deposit: d(o * v) puts v_f on the cell of each boundary face.
    if (!sc.cell) sc.cell = std::make_unique<declib::Form>(dF_->range()->zeros());
    declib::Form& cell = *sc.cell;
    for (std::size_t k = 0; k < dep.size(); ++k) {
        VecPointwiseMult(dep[k].global_vec(), dep[k].global_vec(), orient_->global_vec());
        dF_->apply(dep[k], cell);
        if (k < nq) {
            xdot[quantities_[k].index].axpy(1, cell);
        } else {
            const int comp = static_cast<int>(k - nq);
            ReadArray c(cell);
            WriteArray md(xdot[im_]);
            const PetscInt cells = local_size(cell);
            for (PetscInt i = 0; i < cells; ++i) md.a[i * n + comp] += c.a[i];
        }
    }
    return true;
}

void LiePoissonBracket::statistics(const State& x, StatsRow& row) const
{
    for (const auto& q : quantities_) {
        if (!q.density) continue;
        PetscScalar s;
        VecSum(x[q.index].global_vec(), &s);
        row.add("mass_" + q.name, PetscRealPart(s));
    }
    if (gd_ && expanding_) row.add("expanding_faces", gd_->expanding_fraction);
    if (limiter_) limiter_->statistics(x, row);
}

void LiePoissonBracket::initialized(const State& x)
{
    if (limiter_) limiter_->initialized(x);
}

} // namespace gemina
