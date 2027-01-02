#include "gemina/brackets/curl_form.hpp"

#include <algorithm>
#include <cmath>
#include <petscvec.h>

#include "curl_form_open.hpp"
#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/hodge_options.hpp"
#include "gemina/functionals/moist_shallow_water.hpp"
#include "gemina/ic/scaled_fields.hpp"
#include "gemina/models/prescribed_advection.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("curl-form: PETSc error");
}

std::unique_ptr<declib::Form> ones(const declib::SpacePtr& space)
{
    auto f = std::make_unique<declib::Form>(space->zeros());
    f->fill(1);
    return f;
}

bool is_density(const StateVariable& v)
{
    return v.type == declib::FormType{2, declib::Orientation::Twisted, declib::Bundle::scalar()};
}

} // namespace

CurlFormBracket::CurlFormBracket(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "coriolis", "vorticity", "transport", "per_variable", "mixing_ratios", "step_limiter"});
    if (ctx_->dim() != 2)
        throw ConfigError(path_, "curl-form needs mesh.dim 2, the mesh has dim " + std::to_string(ctx_->dim()));
    ctx_->check_boundary_types({BoundaryType::SlipWall, BoundaryType::Transmissive, BoundaryType::Inflow}, "curl-form");
    if (block.has("coriolis") && !block.child("coriolis").is_null()) {
        const Config c = block.child("coriolis");
        if (c.is_map()) f_profile_ = make_coefficient_field(c, *ctx_, Unit::one() / Unit::time());
        else f_value_ = ctx_->scaled(c.as<Real>(), Unit::one() / Unit::time());
    }
    read_vorticity(block.child_or_empty("vorticity"));
    read_transport(block);
    if (const Config l = block.child_or_empty("step_limiter"); !l.is_null()) limiter_ = std::make_unique<StepLimiter>(l);
    if (!ctx_->has_open_boundaries()) return;
    const auto refuse = [&](bool used, const std::string& key) {
        if (used) throw ConfigError(path_ + "." + key, "needs a mesh without open boundaries");
    };
    const declib::FormType velocity{1, declib::Orientation::Straight, declib::Bundle::scalar()};
    if (vorticity_scheme_ && ctx_->space(velocity)->cells().complex == declib::Complex::Primal)
        throw ConfigError(path_ + ".vorticity.scheme", "interior-product needs mesh.grid_mapping twisted-on-primal next to open boundaries");
    refuse(hold_wall_velocity_, "vorticity.wall_circulation");
    const Config z = block.child_or_empty("vorticity");
    if (vorticity_.wall_rule == declib::QWallRule::BoundaryData) {
        refuse(!z.is_null() && z.has("wall_rule"), "vorticity.wall_rule");
        // The walls are not loops. Where one meets an open face, flow along it leaves through the corner, which
        // needs the potential vorticity there.
        vorticity_.wall_rule = declib::QWallRule::Plain;
    }
    vorticity_.open = CurlFormOpenBoundary::regions(*ctx_);
}

CurlFormBracket::~CurlFormBracket() = default;

void CurlFormBracket::read_vorticity(const Config& z)
{
    if (z.is_null()) return;
    const auto scheme = z.get<std::string>("scheme", "trisk");
    if (scheme != "trisk" && scheme != "interior-product")
        throw ConfigError(z.child("scheme").path(), "must be trisk or interior-product");
    const auto w = z.get<std::string>("wall_circulation", "advance");
    if (w == "hold") hold_wall_velocity_ = true;
    else if (w != "advance") throw ConfigError(z.child("wall_circulation").path(), "must be advance or hold");
    // The order of centred edge values, 0 for another name.
    const auto centered_order = [](const std::string& name) { return name == "centered" ? 2 : name == "centered4" ? 4 : name == "centered6" ? 6 : 0; };
    const auto coriolis = z.get<std::string>("coriolis_edge", "centered");
    if (coriolis == "combined") combined_ = true;
    else if ((coriolis_order_ = centered_order(coriolis)) == 0)
        throw ConfigError(z.child("coriolis_edge").path(), "must be centered, centered4, centered6 or combined");
    if (scheme == "interior-product") {
        vorticity_scheme_ = make_transport_scheme(z, {"scheme", "wall_circulation", "coriolis_edge"}, ctx_->size(Unit::velocity()));
        return;
    }

    z.expect_keys({"scheme", "weights", "edge", "coriolis_edge", "apvm_c", "weno_epsilon", "weno_upwind", "wall_rule", "half_cells",
                   "wall_circulation"});
    const auto weights = z.get<std::string>("weights", "metric");
    if (weights == "combinatorial") vorticity_.weights = declib::TriskWeights::Combinatorial;
    else if (weights != "metric") throw ConfigError(z.child("weights").path(), "must be metric or combinatorial");
    const auto edge = z.get<std::string>("edge", "centered");
    if (edge == "apvm") vorticity_.edge = declib::QEdgeReconstruction::Apvm;
    else if (edge == "weno3" || edge == "weno5") {
        vorticity_.edge = declib::QEdgeReconstruction::Weno;
        vorticity_.weno_order = edge == "weno3" ? 3 : 5;
    } else if (const int order = centered_order(edge); order > 0)
        vorticity_.centered_order = order;
    else
        throw ConfigError(z.child("edge").path(), "must be centered, centered4, centered6, apvm, weno3 or weno5");
    if (z.has("apvm_c")) {
        if (vorticity_.edge != declib::QEdgeReconstruction::Apvm) throw ConfigError(z.child("apvm_c").path(), "needs edge: apvm");
        vorticity_.apvm_c = z.get<Real>("apvm_c");
        if (!(vorticity_.apvm_c >= 0)) throw ConfigError(z.child("apvm_c").path(), "must not be negative");
    }
    for (const char* key : {"weno_epsilon", "weno_upwind"})
        if (z.has(key) && vorticity_.edge != declib::QEdgeReconstruction::Weno)
            throw ConfigError(z.child(key).path(), "needs edge: weno3 or weno5");
    const auto upwind = z.get<std::string>("weno_upwind", "smooth");
    if (upwind == "smooth") vorticity_.weno_upwind = declib::QWenoUpwind::Smooth;
    else if (upwind != "sign") throw ConfigError(z.child("weno_upwind").path(), "must be smooth or sign");
    if (z.has("weno_epsilon")) {
        vorticity_.weno_epsilon = z.get<Real>("weno_epsilon");
        if (!(vorticity_.weno_epsilon > 0)) throw ConfigError(z.child("weno_epsilon").path(), "must be positive");
    }
    const auto r = z.get<std::string>("wall_rule", "boundary-data");
    if (r == "loop-mean") vorticity_.wall_rule = declib::QWallRule::LoopMean;
    else if (r == "plain") vorticity_.wall_rule = declib::QWallRule::Plain;
    else if (r != "boundary-data")
        throw ConfigError(z.child("wall_rule").path(), "must be boundary-data, loop-mean or plain");
    const auto half = z.get<std::string>("half_cells", "corrected");
    if (half == "compatible") correct_half_cells_ = false;
    else if (half != "corrected") throw ConfigError(z.child("half_cells").path(), "must be corrected or compatible");
}

namespace {

/// The reconstruction of a ratio a / h that "ratio-upwind", "ratio-weno3" or "ratio-weno5" names, or none.
std::optional<declib::FaceValueOptions> face_ratio(const std::string& name)
{
    declib::FaceValueOptions o;
    if (name == "ratio-upwind") return o;
    if (name != "ratio-weno3" && name != "ratio-weno5") return std::nullopt;
    o.reconstruction = declib::FaceReconstruction::Weno;
    o.weno_order = name == "ratio-weno3" ? 3 : 5;
    return o;
}

} // namespace

void CurlFormBracket::read_transport(const Config& block)
{
    const Config t = block.child_or_empty("transport");
    const auto scheme = t.is_null() ? std::string("trisk") : t.get<std::string>("scheme", "trisk");
    if (scheme != "trisk" && scheme != "lie") throw ConfigError(t.child("scheme").path(), "must be trisk or lie");
    if (scheme == "lie") {
        const auto periodic = ctx_->periodic();
        const declib::FormType density{2, declib::Orientation::Twisted, declib::Bundle::scalar()};
        if (!(periodic[0] && periodic[1]) && ctx_->space(density)->cells().complex == declib::Complex::Dual)
            throw ConfigError(t.child("scheme").path(),
                              "lie needs mesh.grid_mapping twisted-on-primal next to walls (straight-on-primal cuts the cells "
                              "of the densities there)");
        lie_ = true;
        lie_options_ = TransportOptions(block, ctx_, {"scheme", "buoyancy"});
        if (t.has("buoyancy")) {
            buoyancy_ratio_ = face_ratio(t.get<std::string>("buoyancy"));
            if (!buoyancy_ratio_)
                throw ConfigError(t.child("buoyancy").path(), "must be ratio-upwind, ratio-weno3 or ratio-weno5 with scheme: lie");
            for (const char* key : {"per_variable", "mixing_ratios"})
                if (const Config c = block.child_or_empty(key); !c.is_null() && c.has("S"))
                    throw ConfigError(c.child("S").path(), "S already has a reconstruction, transport.buoyancy");
        }
        return;
    }
    for (const char* key : {"per_variable", "mixing_ratios"})
        if (block.has(key) && !block.child(key).is_null())
            throw ConfigError(block.child(key).path(), "needs transport.scheme: lie");
    if (t.is_null()) return;

    t.expect_keys({"scheme", "depth", "buoyancy", "tracers", "weno_epsilon"});
    // Sets the reconstruction; false for a value that names none.
    const auto reconstruction = [](const std::string& name, declib::MassFluxRatioOptions& o) {
        if (name == "upwind") o.reconstruction = declib::DepthReconstruction::Upwind;
        else if (name == "weno3" || name == "weno5") {
            o.reconstruction = declib::DepthReconstruction::Weno;
            o.weno_order = name == "weno3" ? 3 : 5;
        } else
            return false;
        return true;
    };
    const auto d = t.get<std::string>("depth", "centered");
    if (d != "centered" && !reconstruction(d, depth_)) throw ConfigError(t.child("depth").path(), "must be centered, upwind, weno3 or weno5");
    const auto b = t.get<std::string>("buoyancy", "ratio-of-means");
    if (b == "mean-of-ratios") edge_values_ = EdgeValues::MeanOfRatios;
    else if (b == "entropy-conserving") edge_values_ = EdgeValues::EntropyConserving;
    else if (b != "ratio-of-means" && !reconstruction(b, buoyancy_)) {
        buoyancy_ratio_ = face_ratio(b);
        if (!buoyancy_ratio_)
            throw ConfigError(t.child("buoyancy").path(),
                              "must be ratio-of-means, mean-of-ratios, entropy-conserving, upwind, weno3, weno5, ratio-upwind, "
                              "ratio-weno3 or ratio-weno5");
    }
    const auto c = t.get<std::string>("tracers", "centered");
    if (c != "centered") {
        tracers_ = face_ratio("ratio-" + c);
        if (!tracers_) throw ConfigError(t.child("tracers").path(), "must be centered, upwind, weno3 or weno5");
    }
    read_weno_epsilon(t);
}

void CurlFormBracket::read_weno_epsilon(const Config& t)
{
    if (!t.has("weno_epsilon")) return;
    const auto weno = [](const std::optional<declib::FaceValueOptions>& o) {
        return o && o->reconstruction == declib::FaceReconstruction::Weno;
    };
    if (depth_.reconstruction != declib::DepthReconstruction::Weno && buoyancy_.reconstruction != declib::DepthReconstruction::Weno &&
        !weno(buoyancy_ratio_) && !weno(tracers_))
        throw ConfigError(t.child("weno_epsilon").path(), "needs weno3 or weno5 for depth, buoyancy or tracers");
    depth_.weno_epsilon = buoyancy_.weno_epsilon = t.get<Real>("weno_epsilon");
    if (!(depth_.weno_epsilon > 0)) throw ConfigError(t.child("weno_epsilon").path(), "must be positive");
    if (buoyancy_ratio_) buoyancy_ratio_->weno_epsilon = depth_.weno_epsilon;
    if (tracers_) tracers_->weno_epsilon = depth_.weno_epsilon;
}

std::vector<StateVariable> CurlFormBracket::variables() const
{
    StateVariable v;
    v.name = "v";
    v.type = declib::FormType{1, declib::Orientation::Straight, declib::Bundle::scalar()};
    v.role = Role::Momentum;
    v.dH_name = "F";
    const auto periodic = ctx_->periodic();
    if ((periodic[0] && periodic[1]) || hold_wall_velocity_ ||
        ctx_->space(v.type)->cells().complex == declib::Complex::Primal)
        return {v};
    StateVariable w = v;
    w.name = "v_wall";
    w.dH_name.clear();
    w.boundary = true;
    return {v, w};
}

void CurlFormBracket::bind(const VariableSet& vars)
{
    iv_ = vars.index("v");
    if (!vars.contains("h")) throw ConfigError(path_, "curl-form needs the depth 'h' (a shallow water Hamiltonian)");
    ih_ = vars.index("h");
    if (!is_density(vars[ih_])) throw ConfigError(path_, "curl-form needs 'h' to be a density (a twisted 2-form)");
    densities_.clear();
    const auto add = [this](std::size_t index, const std::string& name) {
        Density q;
        q.index = index;
        q.name = name;
        q.density = true;
        densities_.push_back(std::move(q));
    };
    add(ih_, "h");
    for (std::size_t i = 0; i < vars.size(); ++i) {
        if (i == iv_ || i == ih_ || (vars[i].name == "v_wall" && vars[i].boundary)) continue;
        if (!is_density(vars[i]))
            throw ConfigError(path_, "curl-form advects densities (twisted 2-forms) only; '" + vars[i].name + "' is not one");
        add(i, vars[i].name);
    }

    const declib::SpacePtr S1 = vars.space("v"), T1 = vars.dual_space("v"), T2 = vars.space("h"), S0 = vars.dual_space("h");
    dv_ = declib::ExteriorDerivative::create(S1);
    dF_ = declib::ExteriorDerivative::create(T1);
    dB_ = declib::ExteriorDerivative::create(S0);
    R_ = declib::TriskR::create(T2, vorticity_.weights);
    const declib::SpacePtr S2 = dv_->range(), T0 = S2->dual_space();
    to_vertices_ = declib::layout_identity(S2, T0);
    to_centers_ = declib::layout_identity(T2, S0);
    to_twisted_ = declib::layout_identity(S1, T1);
    star_vorticity_ = point_value_star(S2, ctx_->orthogonal());
    if (!ctx_->orthogonal()) {
        // For the velocity along the edges, which chooses upwind sides and the shift of apvm: a sparse second-order star.
        declib::HodgeOptions o(declib::HodgeScheme::MetricAveraged);
        o.sparse_from.fill(S1->cells().complex);
        vorticity_.star = declib::HodgeStar::create(S1, o);
    }
    bind_reconstructions(vars);
    if (limiter_) {
        std::vector<std::string> names;
        for (const Density& q : densities_)
            if (q.index != ih_) names.push_back(q.name);
        limiter_->bind(vars, names);
        if (!to_straight_) to_straight_ = declib::layout_identity(T1, S1);
    }

    const ScalarField* prof = f_profile_.get();
    const Real value = f_value_;
    f_ = std::make_unique<declib::Form>(S2->from_function(
        [prof, value](std::span<const Real> x, std::span<Scalar> out) { out[0] = prof ? (*prof)(x) : value; }));

    inv_vol_ = ones(T2);
    const declib::Form volume = declib::trisk_cell_measures(T2);
    check(VecPointwiseDivide(inv_vol_->global_vec(), inv_vol_->global_vec(), volume.global_vec()));

    // The mean over the two cells of an edge is the transpose of Phi applied to a unit 1-form, up to a sign
    // per edge (the pairing's), which the same map applied to the unit density gives.
    const auto phi = declib::TriskPhi::create(S1);
    mean_twisted_ = declib::transpose_right(phi);
    mean_straight_ = declib::transpose_left(phi);
    one_straight_ = ones(S1);
    one_twisted_ = ones(T1);
    const auto one_density = ones(T2);
    sign_twisted_ = std::make_unique<declib::Form>((*mean_twisted_)(*one_straight_, *one_density));
    sign_straight_ = std::make_unique<declib::Form>((*mean_straight_)(*one_twisted_, *one_density));
    bind_walls(vars);
    if (!ctx_->has_open_boundaries()) return;
    CurlFormOpenBoundary::Bracket b;
    b.v = iv_, b.h = ih_, b.S = vars.index("S"), b.v_wall = iw_;
    for (const Density& q : densities_)
        if (q.index != ih_) b.densities.push_back({q.index, [this, &q](const StateExprs& x) { return edge_ratio(q, x).first; }});
    b.wall_values = wall_values_;
    b.no_flux = no_flux_;
    b.potential_vorticity = [this](const StateExprs& x) { return potential_vorticity(x); };
    b.coriolis_part = [this](const StateExprs& x) { return potential_vorticity(x, Vorticity::Coriolis); };
    b.vorticity_term = [this](const StateExprs& x, const declib::Expr& Fg, const CurlFormVorticityData& q, const declib::Expr& F,
                              const auto& through) { return vorticity_term(x, vorticity_scheme_ ? (*velocity_)(Fg, x.at(ih_)) : declib::Expr{}, F, q, through); };
    try {
        open_ = std::make_unique<CurlFormOpenBoundary>(ctx_, vars, std::move(b), path_);
    } catch (const declib::Error& e) {
        throw ConfigError("mesh.boundaries", e.what());
    }
}

void CurlFormBracket::bind_reconstructions(const VariableSet& vars)
{
    const declib::SpacePtr S1 = vars.space("v"), T1 = vars.dual_space("v"), T2 = vars.space("h"), S2 = dv_->range();
    const auto attempt = [this](const std::string& key, const auto& create) {
        try {
            create();
        } catch (const declib::Error& e) {
            throw ConfigError(path_ + "." + key, e.what());
        }
    };
    if (lie_ || vorticity_scheme_) {
        velocity_ = declib::DensityWeightedVelocity::create(T1, T2);
        X_frozen_ = std::make_unique<declib::Form>(T1->zeros());
        to_straight_ = declib::layout_identity(T1, S1);
    }
    // One operator where both parts have the same edge values, else one for each.
    const bool same = !vorticity_scheme_ && vorticity_.edge == declib::QEdgeReconstruction::Centered && vorticity_.centered_order == coriolis_order_;
    if ((f_profile_ || f_value_ != 0) && !combined_ && !same) {
        declib::TriskQOptions o = vorticity_;
        o.edge = declib::QEdgeReconstruction::Centered;
        o.centered_order = coriolis_order_;
        attempt("vorticity.coriolis_edge", [&] { coriolis_.Q = declib::TriskQ::node(T1, o); });
        advected_.kind = Vorticity::Relative;
    }
    if (vorticity_scheme_) {
        attempt("vorticity", [&] {
            eta_frozen_ = std::make_unique<declib::Form>(S2->zeros());
            const auto product = declib::InteriorProduct::create(T1, S2, vorticity_scheme_);
            vorticity_flux_ = product->held_jacobian_left(*X_frozen_, *eta_frozen_);
            vorticity_flux_adjoint_ = vorticity_flux_->pairing_adjoint();
        });
    } else {
        attempt("vorticity.edge", [&] { advected_.Q = declib::TriskQ::node(T1, vorticity_); });
        if (vorticity_.edge == declib::QEdgeReconstruction::Weno) {
            advected_.scale = ones(S2->dual_space());
            advected_.unit = ones(S1);
            if (ctx_->has_open_boundaries() && S1->cells().complex == declib::Complex::Primal)
                advected_.wall_scale = ones(S2->dual_space()->boundary_space());
        }
    }
    const auto reconstruct_ratio = [&](Density& q, const declib::NaryPtr& value) {
        q.edge_value = value;
        q.scale = ones(T2);
        q.unit = ones(T1);
    };
    if (buoyancy_ratio_ || tracers_)
        if (!to_straight_) to_straight_ = declib::layout_identity(T1, S1);
    if (buoyancy_ratio_)
        attempt("transport.buoyancy", [&] {
            for (auto& q : densities_)
                if (q.name == "S") reconstruct_ratio(q, declib::FaceValue::create(T2, *buoyancy_ratio_));
        });
    if (lie_) {
        std::vector<AdvectedQuantity*> advected;
        for (auto& q : densities_) {
            if (q.edge_value) continue;
            q.frozen = std::make_unique<declib::Form>(T2->zeros());
            advected.push_back(&q);
        }
        lie_options_.attach_carriers(advected);
        for (auto& q : densities_) {
            if (q.edge_value) continue;
            try {
                const auto scheme = lie_options_.scheme(q.name);
                const auto product = q.mixing.carrier ? declib::InteriorProduct::create(T1, T2, scheme, q.mixing)
                                                      : declib::InteriorProduct::create(T1, T2, scheme);
                q.flux = product->held_jacobian_left(*X_frozen_, *q.frozen);
                q.gradient = q.flux->pairing_adjoint();
            } catch (const declib::Error& e) {
                throw ConfigError(path_ + ".transport", q.description() + ": " + e.what());
            }
        }
        return;
    }
    const auto ratio = [&](const declib::MassFluxRatioOptions& o, const char* key, Upwinding& u) {
        if (o.reconstruction == declib::DepthReconstruction::Centered) return;
        attempt(std::string("transport.") + key, [&] {
            u.flux = declib::MassFluxRatio::node(T1, o, declib::MassFluxRatioPart::Flux);
            u.gradient = declib::MassFluxRatio::node(T1, o, declib::MassFluxRatioPart::Gradient);
        });
        u.scale = ones(T2);
    };
    ratio(depth_, "depth", depth_upwinding_);
    ratio(buoyancy_, "buoyancy", buoyancy_upwinding_);
    if (!tracers_) return;
    attempt("transport.tracers", [&] {
        const declib::NaryPtr value = declib::FaceValue::create(T2, *tracers_);
        for (auto& q : densities_)
            if (q.index != ih_ && q.name != "S") reconstruct_ratio(q, value);
    });
}

void CurlFormBracket::bind_walls(const VariableSet& vars)
{
    const auto periodic = ctx_->periodic();
    if (periodic[0] && periodic[1]) return;
    const declib::SpacePtr S1 = vars.space("v"), S2 = dv_->range();
    wall_pairing_ = declib::BoundaryTopologicalPairing::create(S1);
    if (S1->cells().complex == declib::Complex::Dual) {
        // Walls through the edges of v: the no-flux condition is essential, and the wall values of the
        // gradients and the velocity along the wall are the closure's.
        const auto closure = declib::TriskWallClosure::create(S1);
        wall_values_ = closure->wall_bernoulli_node();
        no_flux_ = declib::boundary_projection(vars.dual_space("v"), {declib::BoundaryRegion::all()});
        wall_d_ = declib::BoundaryExteriorDerivative::create(dB_->domain());
        wall_mean_ = declib::BoundaryMean::create(dB_->domain());
        zero_ = std::make_unique<declib::Form>(S1->zeros());
        if (vorticity_scheme_) {
            face_weight_ = std::make_unique<declib::Form>((*no_flux_)(*one_twisted_));
            face_weight_->scale(-1).axpy(2, *one_twisted_);
        }
        if (vars.contains("v_wall")) iw_ = vars.index("v_wall");
    } else if (correct_half_cells_) {
        try {
            half_cells_ = declib::TriskHalfCellFlux::correction(vars.dual_space("v"));
        } catch (const declib::Error& e) {
            throw ConfigError(path_ + ".vorticity.half_cells", e.what());
        }
        half_cells_adjoint_ = half_cells_->pairing_adjoint();
    }

    if (ctx_->has_open_boundaries()) return; // the walls are not closed
    // The loops: one around a box, one per wall of a channel.
    struct Face {
        int axis, side;
    };
    std::vector<std::vector<Face>> loops;
    if (!periodic[0] && !periodic[1]) loops = {{{0, 0}, {0, 1}, {1, 0}, {1, 1}}};
    else if (!periodic[0]) loops = {{{0, 0}}, {{0, 1}}};
    else loops = {{{1, 0}}, {{1, 1}}};
    for (const auto& faces : loops) {
        WallLoop loop;
        loop.cells = std::make_unique<declib::Form>(S2->zeros());
        for (const Face& f : faces) {
            if (no_flux_) break; // the cells are for VorticityPart::wall
            // d of the 1-form that is 1 on the edges of the face and 0 elsewhere: +-1 on the cells beside it.
            const auto region = declib::BoundaryRegion::face(f.axis, f.side == 0 ? declib::Side::Low : declib::Side::High);
            declib::Form edges = one_straight_->copy();
            edges.axpy(-1, (*declib::boundary_projection(S1, {region}))(*one_straight_));
            declib::Form cells = (*dv_)(edges);
            check(VecAbs(cells.global_vec()));
            loop.cells->axpy(1, cells);
        }
        const int a = faces.front().axis, side = faces.front().side;
        const bool box = faces.size() > 1;
        loop.indicator = std::make_unique<declib::Form>(wall_pairing_->right()->from_function(
            [box, side, high = on_high_wall(a)](std::span<const Real> p, std::span<Scalar> out) {
                out[0] = box || high(p) == (side == 1) ? 1 : 0;
            }));
        if (!box) {
            loop.suffix = "_" + DecContext::face_name(a, side);
            std::replace(loop.suffix.begin(), loop.suffix.end(), '-', '_');
        }
        loops_.push_back(std::move(loop));
    }
    for (VorticityPart* part : {&advected_, &coriolis_})
        if (part->Q && vorticity_.wall_rule == declib::QWallRule::BoundaryData && !no_flux_)
            part->wall = std::make_shared<declib::Form>(to_vertices_->range()->boundary_space()->zeros());
}

void CurlFormBracket::initialized(const State& x)
{
    // The reconstructions with an absolute epsilon see values of order 1.
    const auto sum = [](const declib::Form& f) {
        PetscScalar s;
        check(VecSum(f.global_vec(), &s));
        return PetscRealPart(s);
    };
    const auto set_scale = [](const std::shared_ptr<declib::Form>& f, Real value) {
        if (f && std::isfinite(value) && value != 0) f->fill(value);
    };
    const Real area = sum(declib::trisk_cell_measures(x[ih_].space_ptr()));
    set_scale(depth_upwinding_.scale, area / sum(x[ih_]));
    for (const Density& q : densities_)
        if (q.name == "S") set_scale(buoyancy_upwinding_.scale, area / sum(x[q.index]));
    // A tracer that is still zero is measured by the others.
    Real tracers = 0;
    for (const Density& q : densities_)
        if (q.scale && q.name != "S") tracers += std::abs(sum(x[q.index])) / sum(x[ih_]);
    for (const Density& q : densities_) {
        if (!q.scale) continue;
        const Real own = std::abs(sum(x[q.index])) / sum(x[ih_]), size = own > 0 ? own : tracers;
        if (!(size > 0) || !std::isfinite(size)) continue;
        q.scale->fill(1 / size);
        q.unit->fill(size);
    }
    if (limiter_) limiter_->initialized(x);
    if (advected_.scale) {
        const Real mass = sum(x[ih_]), whole = std::sqrt(2 * potential_enstrophy(x) / mass);
        Real rms = std::sqrt(2 * potential_enstrophy(x, advected_.kind) / mass);
        // A flow that starts without relative vorticity is measured by f / h.
        if (rms <= 1e-10 * whole) rms = whole;
        // Without any initial vorticity: values in the configuration's units, with or without scales.
        if (rms == 0) rms = 1 / ctx_->size(Unit::velocity() / Unit::length() / Unit::value("h"));
        set_scale(advected_.scale, 1 / rms);
        set_scale(advected_.unit, rms);
        set_scale(advected_.wall_scale, 1 / rms);
    }
    for (const VorticityPart* part : {&advected_, &coriolis_})
        if (part->wall) hold_wall_vorticity(x, *part);
}

void CurlFormBracket::hold_wall_vorticity(const State& x, const VorticityPart& part) const
{
    StateExprs y;
    std::vector<const declib::Form*> in;
    for (std::size_t i = 0; i < x.size(); ++i) {
        y.push_back(declib::Expr::argument(x[i].space_ptr(), "x" + std::to_string(i)));
        in.push_back(&x[i]);
    }
    declib::Form q = to_vertices_->range()->zeros();
    declib::ComposedOptions once;
    once.evaluation = declib::Evaluation::PerNode;
    declib::ComposedOperator::create({potential_vorticity(y, part.kind)}, y, "q at the walls", once)->apply(in, {&q});
    PetscReal unit = 1; // of q in the graph
    if (part.scale) check(VecMax(part.scale->global_vec(), nullptr, &unit));
    // One constant per loop: the mean of q over the wall edges, each with the value of the cell beside it.
    std::vector<Real> mean;
    for (const auto& loop : loops_) {
        PetscScalar sum, edges;
        check(VecDot(q.global_vec(), loop.cells->global_vec(), &sum));
        check(VecSum(loop.cells->global_vec(), &edges));
        mean.push_back(PetscRealPart(sum) / PetscRealPart(edges) * unit);
    }
    *part.wall = part.wall->space().from_function(
        [&mean, high = on_high_wall(ctx_->periodic()[0] ? 1 : 0)](std::span<const Real> p, std::span<Scalar> out) {
            out[0] = high(p) ? mean.back() : mean.front();
        });
}

std::function<bool(std::span<const Real>)> CurlFormBracket::on_high_wall(int axis) const
{
    if (const auto& g = ctx_->geometry(); g.type == MeshGeometry::Type::Annulus && axis == 0) // the outer circle
        return [c = g.center, middle = 0.5 * (g.radii[0] + g.radii[1])](std::span<const Real> p) {
            return std::hypot(p[0] - c[0], p[1] - c[1]) > middle;
        };
    return [a = static_cast<std::size_t>(axis), middle = ctx_->origin()[axis] + 0.5 * ctx_->lengths()[axis]](std::span<const Real> p) {
        return p[a] > middle;
    };
}

void CurlFormBracket::bind_entropy(const Entropy& S)
{
    if (edge_values_ == EdgeValues::EntropyConserving)
        entropy_ = &moist_entropy(&S, path_ + ".transport.buoyancy", "entropy-conserving");
}

declib::Expr CurlFormBracket::with_wall_velocity(const StateExprs& x) const
{
    return iw_ ? declib::with_boundary_values(x.at(iv_), x.at(*iw_)) : x.at(iv_);
}

declib::Expr CurlFormBracket::with_wall_values(const declib::Expr& B, const declib::Expr& residual) const
{
    if (!wall_values_) return B;
    return (*wall_values_)({residual ? residual : declib::Expr::constant(zero_->copy(), "0"), B});
}

declib::Expr CurlFormBracket::vorticity_form(const StateExprs& x, Vorticity kind) const
{
    const auto relative = [&] { return (*dv_)(with_wall_velocity(x)); };
    const auto coriolis = [&] { return declib::Expr::constant(f_->copy(), "f"); };
    if (kind == Vorticity::Absolute) return relative() + coriolis();
    return kind == Vorticity::Relative ? relative() : coriolis();
}

declib::Expr CurlFormBracket::potential_vorticity(const StateExprs& x, Vorticity kind) const
{
    return (*to_vertices_)(vw::divide(vorticity_form(x, kind), (*R_)(x.at(ih_))));
}

declib::Expr CurlFormBracket::wall_ratio(const Density& q, const StateExprs& x) const
{
    const auto mean = [this](const declib::Expr& density) {
        return (*wall_mean_)(declib::boundary_values(with_wall_values((*to_centers_)(density))));
    };
    const declib::Expr &a = x.at(q.index), &h = x.at(ih_);
    if (edge_values_ != EdgeValues::RatioOfMeans) return mean(vw::divide(a, h));
    const declib::Expr iv = declib::Expr::constant(inv_vol_->copy(), "1/|c|");
    return vw::divide(mean(vw::multiply(a, iv)), mean(vw::multiply(h, iv)));
}

declib::Expr CurlFormBracket::wall_gradient(const StateExprs& x, const GradientExprs& a) const
{
    declib::Expr sum;
    for (const Density& q : densities_) {
        if (q.index == ih_) continue;
        const declib::Expr& B = a.at(q.index);
        if (!B) continue;
        // On straight-on-primal walls run along edges of v, whose force has the ratio of the transport.
        const auto edges = [&] { return q.edge_value ? (*to_straight_)(upwinded_ratio(q, x, a.at(iv_))) : edge_ratio(q, x).second; };
        const declib::Expr e = no_flux_ ? vw::multiply(wall_ratio(q, x), (*wall_d_)(declib::boundary_values(with_wall_values(B))))
                                        : declib::boundary_values(vw::multiply(edges(), (*dB_)(B)));
        sum = sum ? sum + e : e;
    }
    return sum;
}

std::pair<declib::Expr, declib::Expr> CurlFormBracket::edge_ratio(const Density& q, const StateExprs& x) const
{
    const declib::Expr &a = x.at(q.index), &h = x.at(ih_);
    const auto constant = [](const std::unique_ptr<declib::Form>& f, const char* name) {
        return declib::Expr::constant(f->copy(), name);
    };
    const declib::Expr u = constant(one_straight_, "1"), g = constant(one_twisted_, "1");
    if (edge_values_ != EdgeValues::RatioOfMeans) {
        const declib::Expr s = vw::divide(a, h);
        const auto twisted = [&](const declib::Expr& c) { return vw::multiply(constant(sign_twisted_, "sign"), (*mean_twisted_)(u, c)); };
        const auto straight = [&](const declib::Expr& c) { return vw::multiply(constant(sign_straight_, "sign"), (*mean_straight_)(g, c)); };
        if (edge_values_ == EdgeValues::MeanOfRatios || (q.name != "S" && q.name != "Qv")) return {twisted(s), straight(s)};
        if (!entropy_)
            throw ConfigError(path_ + ".transport.buoyancy",
                              "entropy-conserving needs the entropy moist-shallow-water (model.entropy.type)");
        const auto jump = [&](const declib::Expr& c) { return (*dB_)(with_wall_values((*to_centers_)(c))); };
        const auto twisted_jump = [&](const declib::Expr& c) { return (*to_twisted_)(jump(c)); };
        if (q.name == "Qv") return {entropy_->vapour_edge_value(s, twisted, twisted_jump), entropy_->vapour_edge_value(s, straight, jump)};
        return {entropy_->entropy_conserving_buoyancy(s, twisted, twisted_jump), entropy_->entropy_conserving_buoyancy(s, straight, jump)};
    }
    // The signs cancel in the quotients.
    const declib::Expr iv = constant(inv_vol_, "1/|c|");
    const declib::Expr ad = vw::multiply(a, iv), hd = vw::multiply(h, iv);
    return {vw::divide((*mean_twisted_)(u, ad), (*mean_twisted_)(u, hd)),
            vw::divide((*mean_straight_)(g, ad), (*mean_straight_)(g, hd))};
}

declib::Expr CurlFormBracket::upwinded_ratio(const Density& q, const StateExprs& x, const declib::Expr& Fg) const
{
    const auto parameter = [](const std::shared_ptr<declib::Form>& f, const char* name) {
        return declib::Expr::parameter(std::shared_ptr<const declib::Form>(f), name);
    };
    const declib::Expr c = vw::multiply(vw::divide(x.at(q.index), x.at(ih_)), parameter(q.scale, "1/c0"));
    return vw::multiply((*q.edge_value)({c, Fg}), parameter(q.unit, "c0"));
}

declib::Expr CurlFormBracket::vorticity_term(const StateExprs& x, const declib::Expr& X, const declib::Expr& F,
                                             const CurlFormVorticityData& data,
                                             const std::function<declib::Expr(const declib::Expr&)>& through) const
{
    if (!half_cells_) return uncorrected_vorticity_term(x, X, F, data);
    const declib::Expr PF = (*half_cells_)(F);
    return (*half_cells_adjoint_)(uncorrected_vorticity_term(x, X, through ? through(PF) : PF, data));
}

declib::Expr CurlFormBracket::uncorrected_vorticity_term(const StateExprs& x, const declib::Expr& X, const declib::Expr& F,
                                                         const CurlFormVorticityData& data) const
{
    const bool split = coriolis_.Q != nullptr;
    declib::Expr advected;
    if (vorticity_scheme_) {
        // The skew part of F -> i_{F / h} eta. The pairing of 1-forms changes sign when its arguments swap.
        const declib::Expr w = inverse_depth(x);
        const std::vector<std::pair<declib::Form*, declib::Expr>> at{{X_frozen_.get(), X}, {eta_frozen_.get(), vorticity_form(x, advected_.kind)}};
        // An edge across the boundary takes half of its velocity along it from outside, which is absent: the other half counts twice.
        const auto twice = [this](const declib::Expr& e, bool straight) {
            if (!face_weight_) return e;
            const declib::Expr two = declib::Expr::constant(face_weight_->copy(), "2 on the boundary");
            return vw::multiply(straight ? (*to_straight_)(two) : two, e);
        };
        advected = 0.5 * twice(declib::frozen_apply(vorticity_flux_, at, vw::multiply(w, F), "vorticity flux"), true) +
               0.5 * vw::multiply((*to_straight_)(w), declib::frozen_apply(vorticity_flux_adjoint_, at, twice(F, false), "vorticity flux adjoint"));
    } else {
        advected = vorticity_part_term(advected_, x, F, split && data.whole ? data.whole - data.coriolis : data.whole);
    }
    return split ? advected + vorticity_part_term(coriolis_, x, F, data.coriolis) : advected;
}

declib::Expr CurlFormBracket::vorticity_part_term(const VorticityPart& part, const StateExprs& x, const declib::Expr& F,
                                                  const declib::Expr& data) const
{
    const auto parameter = [](const std::shared_ptr<declib::Form>& f, const char* name) {
        return declib::Expr::parameter(std::shared_ptr<const declib::Form>(f), name);
    };
    declib::Expr q = potential_vorticity(x, part.kind);
    // Edge values of q with a gradient read the data in the open faces with every flux.
    const declib::Expr q_wall = open_ && !data ? open_->inside(q) : data;
    if (part.scale) q = vw::multiply(q, parameter(part.scale, "1/q0"));
    if (q_wall) q = declib::with_boundary_values(q, part.wall_scale ? vw::multiply(q_wall, parameter(part.wall_scale, "1/q0")) : q_wall);
    else if (part.wall) q = declib::with_boundary_values(q, parameter(part.wall, "q_wall"));
    const declib::Expr QF = (*part.Q)({q, F, x.at(iv_)});
    return part.unit ? vw::multiply(QF, parameter(part.unit, "q0")) : QF;
}

declib::Expr CurlFormBracket::inverse_depth(const StateExprs& x) const
{
    return (*velocity_)(declib::Expr::constant(one_twisted_->copy(), "1"), x.at(ih_));
}

CurlFormBracket::EdgeWeights CurlFormBracket::edge_weights(const Density& q, const StateExprs& x, const declib::Expr& Fg,
                                                           const declib::Expr& X) const
{
    if (q.edge_value) {
        // The mass flux with its own edge values carries the reconstructed ratio.
        const declib::Expr twisted = upwinded_ratio(q, x, Fg), straight = (*to_straight_)(twisted);
        const EdgeWeights h = edge_weights(densities_.front(), x, Fg, X);
        return {[=](const declib::Expr& F) { return vw::multiply(twisted, h.flux(F)); },
                [=](const declib::Expr& G) { return h.gradient(vw::multiply(straight, G)); }};
    }
    if (lie_) {
        auto at = q.coefficients(x);
        at.insert(at.begin(), {X_frozen_.get(), X});
        const declib::Expr w = inverse_depth(x);
        return {[&q, at, w](const declib::Expr& F) { return declib::frozen_apply(q.flux, at, vw::multiply(w, F), "flux of " + q.name); },
                [this, &q, at, w](const declib::Expr& G) {
                    return vw::multiply((*to_straight_)(w), declib::frozen_apply(q.gradient, at, G, "gradient of " + q.name));
                }};
    }
    declib::Expr twisted, straight;
    if (q.index != ih_) std::tie(twisted, straight) = edge_ratio(q, x);
    const bool own = q.name == "S" && buoyancy_upwinding_.flux;
    const Upwinding& u = own ? buoyancy_upwinding_ : depth_upwinding_;
    declib::Expr density;
    if (u.flux)
        density = vw::multiply(x.at(own ? q.index : ih_), declib::Expr::parameter(std::shared_ptr<const declib::Form>(u.scale), "scale"));
    const auto weigh = [density, Fg](const declib::Expr& ratio, const declib::NaryPtr& upwind, const declib::Expr& e) {
        const declib::Expr y = ratio ? vw::multiply(ratio, e) : e;
        return upwind ? (*upwind)({density, Fg, y}) : y;
    };
    return {[=, &u](const declib::Expr& F) { return weigh(twisted, u.flux, F); },
            [=, &u](const declib::Expr& G) { return weigh(straight, u.gradient, G); }};
}

std::vector<declib::Expr> CurlFormBracket::expression(const StateExprs& x, const GradientExprs& frozen,
                                                      const GradientExprs& a) const
{
    return tendency(x, frozen, a, nullptr);
}

std::vector<declib::Expr> CurlFormBracket::tendency(const StateExprs& x, const GradientExprs& frozen, const GradientExprs& a,
                                                    const LimitedRatios* limited) const
{
    std::vector<declib::Expr> out(x.size());
    declib::Expr residual; // of v_t without d B_h
    const auto add_residual = [&residual](const declib::Expr& e) { residual = residual ? residual + e : e; };
    const auto subtract = [&out](std::size_t i, const declib::Expr& e) { out[i] = out[i] ? out[i] - e : -e; };
    const auto no_flux = [this](const declib::Expr& F) { return F && no_flux_ ? (*no_flux_)(F) : F; };
    const declib::Expr F = no_flux(a.at(iv_));
    // The upwind sides and frozen weights belong to the flux of the energy.
    declib::Expr Fg, X;
    if (depth_upwinding_.flux || buoyancy_upwinding_.flux || buoyancy_ratio_ || tracers_ || velocity_) Fg = no_flux(frozen.at(iv_));
    if (velocity_) X = (*velocity_)(Fg, x.at(ih_));
    // A bounded stage holds the sides of the densities with a force.
    declib::Expr Fs = Fg, Xs = X;
    if (limited && Fg) {
        Fs = limited->side;
        if (velocity_) Xs = (*velocity_)(Fs, x.at(ih_));
    }
    if (F) {
        const declib::Expr QF = vorticity_term(x, Xs, F);
        subtract(iv_, QF);
        add_residual(QF);
    }
    EdgeWeights depth;
    for (const Density& q : densities_) {
        const declib::Expr& B = a.at(q.index);
        if (!F && !B) continue;
        const bool active = q.index == ih_ || q.name == "S";
        EdgeWeights w = edge_weights(q, x, active ? Fs : Fg, active ? Xs : X);
        if (q.index == ih_) depth = w;
        if (limited && limited->of.count(q.index)) {
            // The limited ratio takes the place of the density's own, on the mass flux with its upwinded depth.
            const declib::Expr s = limited->of.at(q.index);
            if (!depth.flux) depth = edge_weights(densities_.front(), x, Fs, Xs);
            const EdgeWeights h = depth;
            w.flux = [=](const declib::Expr& e) { return vw::multiply(s, h.flux(e)); };
            w.gradient = [=, this](const declib::Expr& e) { return h.gradient(vw::multiply((*to_straight_)(s), e)); };
        }
        if (F) subtract(q.index, (*dF_)(w.flux(F)));
        if (B && q.index != ih_) {
            const declib::Expr e = w.gradient((*dB_)(with_wall_values(B)));
            subtract(iv_, e);
            add_residual(e);
        }
    }
    // On walls that cross edges of v, the wall value of B_h makes v_t zero there.
    declib::Expr Bh = a.at(ih_);
    if (!Bh && wall_values_ && residual) {
        Bh = declib::Expr::constant(dB_->domain()->zeros(), "0");
        depth = edge_weights(densities_.front(), x, Fs, Xs);
    }
    if (!Bh) return out;
    Bh = with_wall_values(Bh, residual);
    subtract(iv_, depth.gradient((*dB_)(Bh)));
    // The weight of a Lie derivative is not 1 on the crossing edges.
    if (lie_ && no_flux_) out[iv_] = (*to_straight_)((*no_flux_)((*to_twisted_)(out[iv_])));
    if (iw_) {
        subtract(*iw_, (*wall_d_)(declib::boundary_values(Bh)));
        if (const declib::Expr e = wall_gradient(x, a)) subtract(*iw_, e);
    }
    return out;
}

std::vector<declib::Expr> CurlFormBracket::boundary_expression(const StateExprs& x, const GradientExprs& frozen) const
{
    if (!open_) return {};
    return open_->expression(x, frozen, no_flux_ ? declib::Expr{} : expression(x, frozen, frozen).at(iv_));
}

void CurlFormBracket::set_inflow_states(std::size_t segment, const State& inner, const Gradient& d_inner, const State& outer,
                                        const Gradient& d_outer) const
{
    open_->set_exterior(segment, inner, d_inner, outer, d_outer);
}

std::vector<declib::Expr> CurlFormBracket::stage_expression(StageGraph& stage, const StateExprs& x, const GradientExprs& g) const
{
    const declib::Expr F = no_flux_ ? (*no_flux_)(g.at(iv_)) : g.at(iv_), one = declib::Expr::constant(one_twisted_->copy(), "1");
    LimitedRatios limited;
    limited.side = stage.held(g.at(iv_), "flux of the sides");
    const declib::Expr& Fs = limited.side;
    declib::Expr X, Xs;
    if (velocity_) {
        X = (*velocity_)(F, x.at(ih_));
        Xs = (*velocity_)(Fs, x.at(ih_));
    }
    const EdgeWeights depth = edge_weights(densities_.front(), x, Fs, Xs);
    StepLimiter::Fluxes f{depth.flux(F), depth.flux(one), {}, {}};
    for (const auto& l : limiter_->densities()) {
        const auto q = std::find_if(densities_.begin(), densities_.end(), [&l](const Density& d) { return d.index == l.index; });
        const EdgeWeights w = edge_weights(*q, x, l.active ? Fs : F, l.active ? Xs : X);
        f.flux.push_back(w.flux(F));
        f.units.push_back(w.flux(one));
    }
    if (!open_) {
        limited.of = limiter_->ratios(stage, f);
        return tendency(x, g, g, &limited);
    }
    // On twisted-on-primal the fluxes through the faces do not read the closed tendency, which the limited ratios change.
    // straight-on-primal takes the one with the ratios of the bracket for them.
    const declib::Expr closed = no_flux_ ? declib::Expr{} : tendency(x, g, g, nullptr).at(iv_);
    std::vector<declib::Expr> through = open_->expression(x, g, closed, &f.open);
    std::map<std::size_t, declib::Expr> rates;
    limited.of = limiter_->ratios(stage, f, &rates);
    through[ih_] = f.open.enters - f.open.leaves;
    for (const auto& [index, brought] : f.open.carried)
        through[index] = rates.count(index) ? rates.at(index) : brought - f.open.left.at(index);
    std::vector<declib::Expr> out = tendency(x, g, g, &limited);
    for (std::size_t i = 0; i < out.size(); ++i)
        if (through[i]) out[i] = out[i] ? out[i] + through[i] : through[i];
    return out;
}

Real CurlFormBracket::potential_enstrophy(const State& x, Vorticity kind) const
{
    return stats_(x, kind == Vorticity::Absolute ? "potential enstrophy" : "potential enstrophy of d v", [this, kind](const StateExprs& y) {
        const declib::Expr eta = vorticity_form(y, kind);
        return 0.5 * declib::sum_of(vw::divide(vw::multiply(eta, eta), (*R_)(y.at(ih_))));
    });
}

void CurlFormBracket::statistics(const State& x, StatsRow& row) const
{
    const auto total = [&x](std::size_t i) {
        PetscScalar s;
        check(VecSum(x[i].global_vec(), &s));
        return PetscRealPart(s);
    };
    for (const Density& q : densities_) row.add("mass_" + q.name, total(q.index), Unit::value(q.name) * Unit::length(2));
    const Unit circulation = Unit::velocity() * Unit::length(), vorticity = Unit::velocity() / Unit::length();
    row.add("total_vorticity",
            stats_(x, "total vorticity", [this](const StateExprs& y) { return declib::sum_of(vorticity_form(y)); }), circulation);
    row.add("potential_enstrophy", potential_enstrophy(x), vorticity * circulation / Unit::value("h"));
    const auto q = [this](const StateExprs& y) { return potential_vorticity(y); };
    row.add("min_potential_vorticity", stats_(x, "min q", [&](const StateExprs& y) { return declib::min_of(q(y)); }), vorticity / Unit::value("h"));
    row.add("max_potential_vorticity", stats_(x, "max q", [&](const StateExprs& y) { return declib::max_of(q(y)); }), vorticity / Unit::value("h"));
    // v is the velocity along an edge times its length.
    PetscReal v_sum = 0;
    check(VecNorm(x[iv_].global_vec(), NORM_1, &v_sum));
    const Real width = GridNoise::cell_width(x[ih_].space_ptr()), v_mean = v_sum / static_cast<Real>(x[iv_].space().global_size());
    if (!noise_) noise_.emplace(star_vorticity_->range(), 2);
    row.add("noise_vorticity", noise_->share(stats_, x, "vorticity", [this](const StateExprs& y) {
                return (*star_vorticity_)(vorticity_form(y, Vorticity::Relative));
            }, v_mean / (width * width)), Unit::one());
    for (const Density& q : densities_)
        if (q.name == "S")
            row.add("buoyancy_variance", stats_(x, "buoyancy variance", [this, i = q.index](const StateExprs& y) {
                        return declib::sum_of(vw::divide(vw::multiply(y.at(i), y.at(i)), y.at(ih_)));
                    }), Unit::value("S") * Unit::value("S") / Unit::value("h") * Unit::length(2));
    if (limiter_) limiter_->statistics(x, row);
    if (loops_.empty()) return;
    const std::size_t m = x.size();
    const declib::MultiSpacePtr dual = x.space().dual_space();
    if (!wall_graph_) {
        StateExprs y;
        GradientExprs a;
        for (std::size_t i = 0; i < m; ++i) y.push_back(declib::Expr::argument(x[i].space_ptr(), "x" + std::to_string(i)));
        for (std::size_t i = 0; i < m; ++i) a.push_back(declib::Expr::argument(dual->component(i), "a" + std::to_string(i)));
        std::vector<declib::Expr> leaves = y;
        leaves.insert(leaves.end(), a.begin(), a.end());
        wall_graph_ = declib::ComposedOperator::create({declib::boundary_values(with_wall_velocity(y)), wall_gradient(y, a)}, leaves,
                                                       "curl-form walls");
    }
    Gradient g = dual->zeros();
    H_->gradient(x, g);
    std::vector<const declib::Form*> in;
    for (std::size_t i = 0; i < m; ++i) in.push_back(&x[i]);
    for (std::size_t i = 0; i < m; ++i) in.push_back(&g[i]);
    declib::Form v = wall_pairing_->left()->zeros(), source = v.copy();
    wall_graph_->apply(in, {&v, &source});
    for (const auto& loop : loops_) {
        row.add("wall_circulation" + loop.suffix, PetscRealPart((*wall_pairing_)(v, *loop.indicator)), circulation);
        row.add("baroclinic_wall_source" + loop.suffix, -PetscRealPart((*wall_pairing_)(source, *loop.indicator)),
                circulation / Unit::time());
    }
}

std::vector<DiagnosticField> CurlFormBracket::diagnostic_fields(const State& x) const
{
    if (!vorticity_graph_) {
        StateExprs y;
        for (std::size_t i = 0; i < x.size(); ++i) y.push_back(declib::Expr::argument(x[i].space_ptr(), "x" + std::to_string(i)));
        vorticity_graph_ = declib::ComposedOperator::create({potential_vorticity(y), (*star_vorticity_)((*dv_)(with_wall_velocity(y)))},
                                                            y, "curl-form vorticity");
    }
    std::vector<const declib::Form*> in;
    for (std::size_t i = 0; i < x.size(); ++i) in.push_back(&x[i]);
    declib::Form q = to_vertices_->range()->zeros(), zeta = star_vorticity_->range()->zeros();
    vorticity_graph_->apply(in, {&q, &zeta});
    const Unit vorticity = Unit::velocity() / Unit::length();
    std::vector<DiagnosticField> fields;
    fields.push_back({"potential_vorticity", std::move(q), vorticity / Unit::value("h")});
    fields.push_back({"relative_vorticity", std::move(zeta), vorticity});
    return fields;
}

} // namespace gemina
