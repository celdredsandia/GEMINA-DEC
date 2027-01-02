#include "gemina/brackets/moist_diffusion.hpp"

#include <algorithm>
#include <cmath>
#include <complex>

#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/brackets/step_limiter.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/moist_shallow_water.hpp"
#include "shallow_water_metric.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;

// Far below any coefficient: quotients stay defined where a coefficient is 0.
constexpr Real tiny = 1e-30;
constexpr std::array<const char*, 4> kind_names{"heat", "vapour", "cloud", "rain"};

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("moist-diffusion: PETSc error");
}

/// Whether the Hermitian matrix @p A is positive semidefinite, to round-off: elimination with the largest pivots.
template <std::size_t n>
bool positive_semidefinite(std::array<std::array<std::complex<Real>, n>, n> A)
{
    constexpr Real small = 1e-12;
    std::array<bool, n> done{};
    for (std::size_t step = 0; step < n; ++step) {
        std::size_t p = n;
        for (std::size_t i = 0; i < n; ++i) {
            if (done[i]) continue;
            if (A[i][i].real() < -small) return false;
            if (p == n || A[i][i].real() > A[p][p].real()) p = i;
        }
        done[p] = true;
        const Real pivot = A[p][p].real();
        for (std::size_t i = 0; i < n; ++i) {
            if (done[i]) continue;
            if (pivot < small) {
                if (std::norm(A[i][p]) > small) return false;
                continue;
            }
            for (std::size_t j = 0; j < n; ++j)
                if (!done[j]) A[i][j] -= A[i][p] * A[p][j] / pivot;
        }
    }
    return true;
}

/// Adds @p b to @p sum, which may be empty.
void add(declib::Expr& sum, const declib::Expr& b) { sum = sum ? sum + b : b; }

} // namespace

struct MoistDiffusionBracket::Corners {
    Corners(const CellPairs& e, const declib::Form& inverse_volumes)
        : x(axis_orientation(e.edges(), 0)), y(axis_orientation(e.edges(), 1)), scale(e.edges()->zeros()),
          volumes(inverse_volumes.copy())
    {
        // The area l |f| of an edge as the mean of its two cells, for which the shares of the corners add up to 1.
        check(VecReciprocal(volumes.global_vec()));
        const declib::Expr v = declib::Expr::argument(volumes.space_ptr(), "|c|");
        declib::ComposedOperator::create({e.mean(v)}, {v}, "areas of the edges")
            ->apply(std::vector<const declib::Form*>{&volumes}, std::vector<declib::Form*>{&scale});
        check(VecReciprocal(scale.global_vec()));
        check(VecSqrtAbs(scale.global_vec()));
    }
    declib::Form x, y;    // the orientation of the edges normal to x and to y, 0 on the others
    declib::Form scale;   // 1 / sqrt(l |f|)
    declib::Form volumes; // |c|
};

MoistDiffusionBracket::MoistDiffusionBracket(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "conductivity", "vapour_diffusivity", "cloud_diffusivity", "rain_diffusivity", "correlations",
                       "odd_correlations", "trace_ratio"});
    if (ctx_->mapped()) throw ConfigError(path_, "moist-diffusion needs a rectilinear mesh (mesh.geometry: rectilinear)");
    const std::array<const char*, kinds> keys{"conductivity", "vapour_diffusivity", "cloud_diffusivity", "rain_diffusivity"};
    for (std::size_t a = 0; a < kinds; ++a) {
        D_[a] = block.get<Real>(keys[a], 0.0);
        if (!(D_[a] >= 0)) throw ConfigError(path_ + "." + keys[a], "must not be negative");
        const Unit unit = Unit::velocity() * Unit::length();
        D_[a] = ctx_->scaled(D_[a], a == 0 ? unit * Unit::value("S") / Unit::value("h") : unit);
    }
    if (D_[0] == 0 && D_[1] == 0)
        throw ConfigError(path_, "moist-diffusion needs a positive conductivity, vapour_diffusivity or both");
    for (std::size_t a = 0; a < kinds; ++a) C_[a][a] = 1;
    read(block.child_or_empty("correlations"), 1, C_);
    read(block.child_or_empty("odd_correlations"), -1, odd_);
    for (std::size_t a = 0; a < kinds; ++a)
        for (std::size_t b = 0; b < kinds; ++b) {
            coupled_ = coupled_ || (a != b && C_[a][b] != 0);
            rotates_ = rotates_ || odd_[a][b] != 0;
        }
    twisted_ = odd_[0][1] != 0;
    joined_ = twisted_ || C_[0][1] != 0;
    trace_ = -1;
    if (block.has("trace_ratio")) {
        trace_ = block.get<Real>("trace_ratio", 0.0);
        if (!(trace_ >= 0)) throw ConfigError(path_ + ".trace_ratio", "must not be negative");
        trace_ = ctx_->scaled(trace_, Unit::value("Qv") / Unit::value("h"));
    }
    if (rotates_ && ctx_->dim() != 2) throw ConfigError(path_ + ".odd_correlations", "needs a mesh of dimension 2");
    std::array<std::array<std::complex<Real>, kinds>, kinds> both;
    for (std::size_t a = 0; a < kinds; ++a)
        for (std::size_t b = 0; b < kinds; ++b) both[a][b] = {C_[a][b], odd_[a][b]};
    if (!positive_semidefinite(both))
        throw ConfigError(path_ + (coupled_ ? ".correlations" : ".odd_correlations"),
                          "with ones on the diagonal, C + i C' (C correlations, C' odd_correlations) must be positive semidefinite, "
                          "or the entropy could fall");
    for (std::size_t a = 2; a < kinds; ++a) {
        const bool moves = D_[a] > 0 && (C_[a][0] != 0 || C_[a][1] != 0 || odd_[a][0] != 0 || odd_[a][1] != 0);
        if (D_[a] > 0 && !moves)
            throw ConfigError(path_ + "." + keys[a], std::string("has no effect without a correlation of ") + kind_names[a] +
                                                         " with heat or vapour: the entropy does not depend on it");
    }
}

MoistDiffusionBracket::~MoistDiffusionBracket() = default;

void MoistDiffusionBracket::read(const Config& block, Real sign, Matrix& C) const
{
    if (block.is_null()) return;
    std::vector<std::string> pairs;
    for (std::size_t a = 0; a < kinds; ++a)
        for (std::size_t b = a + 1; b < kinds; ++b) pairs.push_back(std::string(kind_names[a]) + "_" + kind_names[b]);
    block.expect_keys(pairs);
    std::size_t k = 0;
    for (std::size_t a = 0; a < kinds; ++a)
        for (std::size_t b = a + 1; b < kinds; ++b, ++k) {
            if (!block.has(pairs[k])) continue;
            const Real c = block.get<Real>(pairs[k], 0.0);
            if (!(std::abs(c) <= 1)) throw ConfigError(block.path() + "." + pairs[k], "must be in [-1, 1]");
            for (const std::size_t i : {a, b})
                if (c != 0 && D_[i] == 0)
                    throw ConfigError(block.path() + "." + pairs[k],
                                      std::string("needs a positive ") + (i == 0 ? "conductivity" : std::string(kind_names[i]) + "_diffusivity"));
            C[a][b] = c;
            C[b][a] = sign * c;
        }
}

void MoistDiffusionBracket::bind(const VariableSet& vars, const Hamiltonian& H)
{
    cells_ = std::make_unique<ShallowWaterCells>();
    cells_->bind(vars, H, path_, "moist-diffusion");
    if (!cells_->H->moist()) throw ConfigError(path_, "moist-diffusion needs the moist-thermal-shallow-water Hamiltonian");
    index_ = {cells_->S, vars.index("Qv"), vars.index("Qc"), vars.index("Qr")};
    moving_.clear();
    for (std::size_t a = 1; a < kinds; ++a)
        if (D_[a] > 0) moving_.push_back(a);
    try {
        edges_ = std::make_unique<CellPairs>(*ctx_, vars.space("h"));
        if (rotates_) {
            const declib::Expr iv = cells_->inverse_volumes();
            const declib::Expr h = declib::Expr::argument(vars.space("h"), "h");
            declib::Form one = ones(vars.space("h")), v = vars.space("h")->zeros();
            declib::ComposedOperator::create({vw::multiply(h, iv)}, {h}, "1/|c|")
                ->apply(std::vector<const declib::Form*>{&one}, std::vector<declib::Form*>{&v});
            corners_ = std::make_unique<Corners>(*edges_, v);
        }
    } catch (const declib::Error& e) {
        throw ConfigError(path_, e.what());
    }
}

void MoistDiffusionBracket::bind_entropy(const Entropy& S) { S_ = &moist_entropy(&S, path_, "moist-diffusion"); }

void MoistDiffusionBracket::adjust_initial_state(State& x) const
{
    cells_->check_temperature(*ctx_, x, path_, "moist-diffusion");
    if (S_->saturation().family == SaturationCurve::Family::IdealGasLike) cells_->check_buoyancy(*ctx_, x, path_, "moist-diffusion");
}

void MoistDiffusionBracket::bind_poisson(const std::vector<const PoissonBracket*>& brackets)
{
    const auto keeps = [&](std::size_t a) {
        return std::any_of(brackets.begin(), brackets.end(),
                           [&](const auto* b) { return b->limits_steps() && b->keeps_positive(index_[a]); });
    };
    limited_ = moving_;
    if (D_[0] > 0 && keeps(0)) limited_.push_back(0);
    bounded_ = !limited_.empty() && std::all_of(moving_.begin(), moving_.end(), keeps);
    if (!bounded_) return;
    limiter_ = declib::FluxLimiter::create(edges_->divergence->range());
    caps_ = std::any_of(brackets.begin(), brackets.end(), [](const auto* b) { return b->limits_steps() && b->caps_sources(); });
    number_ = std::make_shared<declib::Form>(limiter_->fluxes()->zeros());
    capped_ = std::make_shared<declib::Form>(limiter_->fluxes()->zeros());
}

std::vector<declib::Expr> MoistDiffusionBracket::stage_expression(StageGraph& stage, const StateExprs& x, const GradientExprs& b,
                                                                  const GradientExprs& s, const StateExprs& budget) const
{
    const declib::SpacePtr edge = limiter_->fluxes();
    const declib::Expr &h1 = budget.at(cells_->h), &S1 = budget.at(index_[0]), &Q1 = budget.at(index_[1]);
    const declib::ScalarExpr& dt = stage.dt();
    const CellPairs& e = *edges_;
    const declib::Expr pi = cells_->point_values(b[index_[0]]), one = declib::Expr::constant(ones(edge), "1");
    // For heat and for vapour: the number u of a cell that the exchange evens out, what it changes by per unit that
    // a cell gains,
    // and the factor from its difference to that of the force, all of the cells that the transport leaves.
    const SaturationCurve& curve = S_->saturation();
    const bool ideal = curve.family == SaturationCurve::Family::IdealGasLike;
    const declib::Expr s1 = vw::divide(S1, h1), q1 = vw::divide(Q1, h1);
    const auto jump = [&e](const declib::Expr& c) { return (*e.jump)(c); };
    struct Level {
        declib::Expr difference, response, force;
    };
    std::array<Level, 2> level;
    if (D_[0] > 0) {
        // T = pi s / g, or ln T = ln pi - alpha (1 - s / g).
        const declib::Expr beta = e.mean(vw::divide(curve.entropy_slope(s1), pi));
        if (ideal) level[0] = {jump(vw::multiply(pi, s1) * (1 / curve.g)), vw::divide(1 / curve.g, h1), vw::multiply(beta, beta)};
        else level[0] = {jump(vw::log(pi) + (curve.alpha / curve.g) * s1), vw::divide(curve.alpha / curve.g, vw::multiply(pi, h1)), beta};
    }
    if (D_[1] > 0) {
        const declib::Expr k = S_->vapour_mobility(q1, e.mean, jump);
        level[1] = {jump(q1), vw::divide(1.0, h1), vw::divide(1.0, vw::plus(k, tiny))};
    }
    // The largest factor in [0, 1] on a for which it does not pass b: 0 if they have opposite signs, 1 if a is 0.
    const auto up_to = [](const declib::Expr& ab, const declib::Expr& aa) {
        return vw::min(vw::divide(vw::plus(vw::max(ab, 0.0), tiny * tiny), vw::plus(aa, tiny * tiny)), 1.0);
    };
    // Every cell has two edges per dimension, and each may take it that part of the way to where the entropy of its
    // pair is largest.
    const Real part = 1.0 / (2 * ctx_->dim());
    std::array<declib::Expr, 2> caps{one, one};
    declib::Expr stopped;
    // 1 where a factor below 1 stops an exchange on its way to equal values, for the statistics.
    const auto count = [&stopped](const declib::Expr& factor, const declib::Expr& w) {
        const declib::Expr c = vw::multiply(vw::step(w), vw::plus(-vw::step(vw::plus(factor, -1.0)), 1.0));
        stopped = stopped ? vw::max(stopped, c) : c;
    };
    const auto limited = [this](std::size_t a) { return std::find(limited_.begin(), limited_.end(), a) != limited_.end(); };
    const auto left = [&](std::size_t a) { return a == 0 ? vw::multiply(pi, S1) : budget.at(index_[a]); }; // heat takes 1 / pi from S
    // Factors t_a from what is there of each kind a and c from the equilibrium. Each kind is limited with the factors of those before it, heat
    // before vapour before cloud and rain, which have no force of their own and change nothing for the others.
    const declib::Expr nothing = or_zero({}, limiter_->densities());
    const auto limit = [&](std::size_t a, const std::string& what, const declib::Expr& flux, bool both_ways) {
        const declib::Expr there = left(a), A = -(dt * flux);
        return stage.decreasing(edge, "limiter of the diffusion of " + what, [&](declib::Expr most) {
            if (!both_ways) return limiter_->factors(there, nothing, {}, A, most).frozen();
            // A bound of the flux, taken to leave both cells: half of what is there for each of the two orientations.
            for (const Real side : {1.0, -1.0}) most = limiter_->factors(0.5 * there, nothing, {}, side * A, most).frozen();
            return most;
        });
    };
    // The flux of vapour with the factor t in terms of its own force and of that of heat: t (own + cross) = d own + e cross with
    // e = t + (1 - t) r, r in [0, 1] the smaller over the larger of the two where they oppose each other, else 0, and d = t + (1 - t) r^2, or 1
    // where cross is the larger one, so d >= e^2. The flux of heat has e on its coupling to vapour. So the matrix of the two is T L T, T = diag(t_heat, e), and more on the diagonal: symmetric
    // and positive. With t itself in place of e the flux of heat would jump where that of vapour turns, next to a cell without any.
    const declib::Expr own = joined_ ? fluxes(x, b, s, Part::Own)[1] : declib::Expr{};
    const auto shared = [&](const declib::Expr& t, const declib::Expr& whole) {
        const declib::Expr cross = whole - own, product = vw::max(-vw::multiply(own, cross), 0.0);
        const declib::Expr largest = vw::max(vw::multiply(own, own), vw::multiply(cross, cross));
        const declib::Expr r = vw::divide(product, vw::plus(largest, tiny * tiny));
        return t + vw::multiply(vw::plus(-t, 1.0), r);
    };
    // The factor for all terms of an edge from the entropy that the fluxes @p J make: it does not change its sign, to first order.
    const auto joint_cap = [&](const std::array<declib::Expr, kinds>& J) {
        declib::Expr work, change;
        for (std::size_t a = 0; a < 2; ++a) {
            if (!level[a].difference || !J[a]) continue;
            const declib::Expr both = 2 * e.mean(level[a].response);
            const declib::Expr F = dt * J[a];
            add(work, vw::multiply(level[a].force, vw::multiply(-F, level[a].difference)));
            add(change, vw::multiply(level[a].force, vw::multiply(vw::multiply(F, F), both)));
        }
        if (!twisted_) {
            const declib::Expr cap = up_to(part * work, change);
            count(cap, work);
            return cap;
        }
        // C' joins the edges of a cell: a flux over one of them makes its entropy with the forces on others. So the sums over the edges of
        // the cells, and the smaller factor of the two cells of an edge.
        const declib::Expr cells = up_to(part * e.mean_transpose(work), e.mean_transpose(change));
        const declib::Expr cap = e.mean(cells) - 0.5 * vw::abs(jump(cells));
        count(cap, work);
        return cap;
    };
    const auto along = fluxes(x, b, s, Part::Even);
    if (caps_ && joined_) {
        // With the vapour that is there: in dry air the Soret effect takes none, and does not hold up the heat.
        const Part part = twisted_ ? Part::All : Part::Even;
        auto J = fluxes(x, b, s, part);
        const declib::Expr whole = fluxes(x, b, s, Part::All)[1];
        const declib::Expr t = limited(1) ? limit(1, "vapour with heat", whole, false) : one;
        J[0] = fluxes(x, b, s, part, {declib::Expr{}, shared(t, whole)})[0];
        J[1] = vw::multiply(t, J[1]);
        caps[0] = caps[1] = joint_cap(J);
    }
    for (std::size_t a = 0; a < 2 && caps_ && !joined_; ++a) {
        if (!level[a].difference || !along[a]) continue;
        const declib::Expr F = dt * along[a], both = 2 * e.mean(level[a].response);
        const declib::Expr w = vw::multiply(-F, level[a].difference);
        caps[a] = up_to(part * vw::divide(w, both), vw::multiply(F, F));
        count(caps[a], w);
    }

    declib::Expr number;
    const declib::Expr weight = edge_weight(x);
    for (std::size_t a = 0; a < 2; ++a) {
        if (D_[a] == 0) continue;
        // K X = -(K force) [u] for heat; the coefficient of Fick's law for vapour.
        const declib::Expr K = a == 0 ? vw::multiply(coefficients(x, b)[0], level[0].force) : D_[1] * weight;
        const declib::Expr c = dt * vw::multiply(K, e.mean(level[a].response));
        number = number ? vw::max(number, c) : c;
    }
    stage.watch(number, number_);

    // On the forces for the other kinds, t_heat and e, or with C' between heat and vapour c times these: that couples edges with a c of
    // their own. And on the fluxes.
    Factors inner;
    std::array<declib::Expr, 2> outer;
    for (std::size_t a = 0; a < 2; ++a) {
        if (!along[a]) continue;
        // The flux of heat depends on the factor of vapour, which comes after it.
        const bool ahead = a == 0 && joined_;
        const declib::Expr flux = fluxes(x, b, s, ahead ? Part::Bound : Part::All, inner)[a];
        outer[a] = limited(a) ? limit(a, kind_names[a], vw::multiply(caps[a], flux), ahead) : one;
        inner[a] = a == 1 && joined_ ? shared(outer[a], flux) : outer[a];
        if (twisted_) inner[a] = vw::multiply(caps[a], inner[a]);
    }
    if (caps_ && joined_ && !twisted_) {
        // The factor c once more for the fluxes with t, which can take a term away that worked against another one.
        auto kept = fluxes(x, b, s, Part::Even, inner);
        for (std::size_t a = 0; a < 2; ++a)
            if (kept[a]) kept[a] = vw::multiply(outer[a], kept[a]);
        caps[0] = caps[1] = vw::min(caps[0], joint_cap(kept));
    }
    auto J = fluxes(x, b, s, Part::All, inner);
    Factors driving;
    for (std::size_t a = 0; a < 2; ++a) {
        if (!J[a]) continue;
        J[a] = vw::multiply(vw::multiply(caps[a], outer[a]), J[a]);
        driving[a] = twisted_ ? inner[a] : vw::multiply(caps[a], inner[a]);
    }
    // The flux into a cell with little water grows with its content there, in a long step out of almost nothing. The middle of a step that
    // resolves this has less than twice the content of the start, and more does not count (as in phase-change). It has at least half of what the
    // transport leaves; with less, water that comes in and goes on in one step would count in every other sweep only.
    StateExprs there = x;
    if (!stage.euler())
        for (std::size_t a = 2; a < kinds; ++a)
            if (D_[a] > 0) there[index_[a]] = vw::max(vw::min(x.at(index_[a]), 2.0 * budget.at(index_[a])), 0.5 * budget.at(index_[a]));
    const auto driven = fluxes(there, b, s, Part::All, driving);
    for (std::size_t a = 2; a < kinds; ++a)
        if (driven[a]) J[a] = vw::multiply(limit(a, kind_names[a], driven[a], false), driven[a]);
    stage.watch(or_zero(stopped, edge), capped_);
    auto out = tendency(J, b);
    if (edges_->beside.empty()) return out;
    const auto sides = through_sides(J, b);
    for (std::size_t i = 0; i < out.size(); ++i)
        if (sides[i]) out[i] = out[i] + sides[i];
    return out;
}

std::array<declib::Expr, MoistDiffusionBracket::kinds> MoistDiffusionBracket::forces(const GradientExprs& dH,
                                                                                     const GradientExprs& dS) const
{
    std::array<declib::Expr, kinds> X;
    for (std::size_t a = 0; a < kinds; ++a) {
        if (D_[a] == 0 || !dS.at(index_[a])) continue;
        declib::Expr v = cells_->point_values(dS.at(index_[a]));
        if (a == 0) v = vw::divide(v, cells_->point_values(dH.at(index_[0])));
        X[a] = (*edges_->jump)(v);
    }
    return X;
}

declib::Expr MoistDiffusionBracket::edge_weight(const StateExprs& x) const
{
    return vw::multiply(edges_->weight, edges_->mean(vw::multiply(x.at(cells_->h), cells_->inverse_volumes())));
}

declib::Expr MoistDiffusionBracket::ratio(const StateExprs& x, std::size_t a) const
{
    // Of two cells, (a + b)^2 / 4 - (a - b)^2 / 4 = a b, which can be a round-off below 0.
    const declib::Expr q = vw::max(vw::divide(x.at(index_[a]), x.at(cells_->h)), 0.0), mean = edges_->mean(q),
                       half = 0.5 * (*edges_->jump)(q);
    return vw::divide(vw::max(vw::multiply(mean, mean) - vw::multiply(half, half), 0.0), vw::plus(mean, tiny));
}

std::array<declib::Expr, MoistDiffusionBracket::kinds> MoistDiffusionBracket::coefficients(const StateExprs& x,
                                                                                           const GradientExprs& dH) const
{
    const CellPairs& e = *edges_;
    const declib::Expr& h = x.at(cells_->h);
    const declib::Expr weight = edge_weight(x);
    const auto jump = [&e](const declib::Expr& c) { return (*e.jump)(c); };
    // Of two cells, (a + b)^2 / 4 - (a - b)^2 / 4 = a b.
    const auto product = [&](const declib::Expr& mean, const declib::Expr& c) {
        const declib::Expr half = 0.5 * jump(c);
        return vw::multiply(mean, mean) - vw::multiply(half, half);
    };
    std::array<declib::Expr, kinds> K;
    if (D_[0] > 0) {
        const declib::Expr T = vw::divide(cells_->point_values(dH.at(cells_->S)),
                                          S_->saturation().entropy_slope(vw::divide(x.at(cells_->S), h)));
        K[0] = D_[0] * vw::multiply(weight, product(e.mean(T), T));
    }
    if (D_[1] > 0) {
        const SaturationCurve& c = S_->saturation();
        if (c.family == SaturationCurve::Family::ZerroukatAllen) K[1] = D_[1] * c.q0 * c.H0 / (2 * S_->latent_energy()) * weight;
        else K[1] = D_[1] * vw::multiply(weight, S_->vapour_mobility(vw::divide(x.at(index_[1]), h), e.mean, jump));
    }
    for (std::size_t a = 2; a < kinds; ++a)
        if (D_[a] > 0) K[a] = D_[a] * S_->condensate_mobility() * vw::multiply(weight, ratio(x, a));
    return K;
}

std::array<declib::Expr, MoistDiffusionBracket::kinds>
MoistDiffusionBracket::roots(const StateExprs& x, const std::array<declib::Expr, kinds>& K) const
{
    const SaturationCurve& curve = S_->saturation();
    const Real trace = trace_ < 0 ? 1e-3 * curve.q0 : trace_;
    const bool ideal = curve.family == SaturationCurve::Family::IdealGasLike;
    std::array<declib::Expr, kinds> root;
    for (std::size_t a = 0; a < kinds; ++a) {
        if (!K[a]) continue;
        if (a >= 2 || (a == 1 && ideal)) {
            // K goes with the mixing ratio q: sqrt(K) sqrt(q / (q + trace)), linear in q at the end.
            const declib::Expr dilute = (D_[a] * S_->condensate_mobility() * trace) * edge_weight(x);
            root[a] = vw::divide(K[a], vw::sqrt(vw::plus(K[a] + dilute, tiny)));
        } else {
            root[a] = vw::divide(K[a], vw::sqrt(vw::plus(K[a], tiny)));
        }
    }
    return root;
}

std::array<declib::Expr, MoistDiffusionBracket::kinds>
MoistDiffusionBracket::fluxes(const StateExprs& x, const GradientExprs& dH, const GradientExprs& dS, Part part,
                              const Factors& theta) const
{
    const bool bound = part == Part::Bound, rotates = rotates_ && part != Part::Even;
    const auto K = coefficients(x, dH);
    auto X = forces(dH, dS);
    const auto size = [bound](const declib::Expr& e) { return bound ? vw::abs(e) : e; };
    const auto number = [bound](Real c) { return bound ? std::abs(c) : c; };
    std::array<declib::Expr, kinds> J, y;
    for (std::size_t a = 0; a < kinds; ++a) {
        if (!X[a]) continue;
        X[a] = size(X[a]);
        J[a] = vw::multiply(K[a], X[a]);
    }
    if ((!coupled_ && !rotates) || part == Part::Own) return J;
    // The scaled forces y = sqrt(K) X.
    const auto root = roots(x, K);
    for (std::size_t a = 0; a < kinds; ++a)
        if (X[a]) y[a] = vw::multiply(root[a], theta[a] ? vw::multiply(theta[a], X[a]) : X[a]);
    for (std::size_t a = 0; a < kinds; ++a) {
        if (!K[a]) continue;
        declib::Expr sum;
        for (std::size_t b = 0; b < kinds; ++b)
            if (b != a && y[b] && C_[a][b] != 0) add(sum, number(C_[a][b]) * y[b]);
        if (rotates) {
            const CellPairs& e = *edges_;
            const auto across = [&](const declib::Form& component, Real sign, const declib::Form& other) {
                // The other component of the scaled forces in the cells, and its mean on the edges of this one.
                const declib::Expr scale = constant(corners_->scale, "1/sqrt(l|f|)");
                declib::Expr cells;
                for (std::size_t b = 0; b < kinds; ++b)
                    if (y[b] && odd_[a][b] != 0)
                        add(cells, number(sign * odd_[a][b]) *
                                       e.mean_transpose(size(vw::multiply(vw::multiply(constant(other, "orientation"), scale), y[b]))));
                if (!cells) return;
                add(sum, size(vw::multiply(vw::multiply(constant(component, "orientation"), scale),
                                           e.mean(vw::multiply(constant(corners_->volumes, "|c|"), cells)))));
            };
            across(corners_->x, -1, corners_->y);
            across(corners_->y, 1, corners_->x);
        }
        if (sum) add(J[a], vw::multiply(root[a], sum));
    }
    return J;
}

std::vector<declib::Expr> MoistDiffusionBracket::expression(const StateExprs& x, const GradientExprs& dH,
                                                            const GradientExprs& dS, const StateExprs& poisson) const
{
    (void)poisson;
    return tendency(fluxes(x, dH, dS, Part::All), dH);
}

std::vector<declib::Expr> MoistDiffusionBracket::boundary_expression(const StateExprs& x, const GradientExprs& dH, const GradientExprs& dS) const
{
    if (edges_->beside.empty()) return {};
    return through_sides(fluxes(x, dH, dS, Part::All), dH);
}

std::vector<declib::Expr> MoistDiffusionBracket::through_sides(const std::array<declib::Expr, kinds>& J, const GradientExprs& dH) const
{
    std::vector<declib::Expr> out(dH.size());
    for (std::size_t a = 0; a < kinds; ++a) {
        if (!J[a]) continue;
        out[index_[a]] = -edges_->at_sides(J[a]);
        if (a == 0) out[index_[0]] = vw::divide(out[index_[0]], cells_->point_values(dH.at(cells_->S)));
    }
    return out;
}

std::vector<declib::Expr> MoistDiffusionBracket::tendency(const std::array<declib::Expr, kinds>& J, const GradientExprs& dH) const
{
    std::vector<declib::Expr> out(dH.size());
    for (std::size_t a = 0; a < kinds; ++a) {
        if (!J[a]) continue;
        out[index_[a]] = (*edges_->divergence)(J[a]);
        if (a == 0) out[index_[0]] = vw::divide(out[index_[0]], cells_->point_values(dH.at(cells_->S)));
    }
    return out;
}

void MoistDiffusionBracket::statistics(const State& x, StatsRow& row) const
{
    if (bounded_) {
        PetscReal number = 0;
        PetscScalar capped = 0;
        check(VecMax(number_->global_vec(), nullptr, &number));
        check(VecSum(capped_->global_vec(), &capped));
        row.add("max_diffusion_number", number, Unit::one());
        row.add("capped_edges", PetscRealPart(capped), Unit::one());
    }
    row.add("entropy_production_moist-diffusion", cells_->entropy_production(*this, *S_, x), S_->unit() / Unit::time());
    // T = pi / y with y a number.
    const Unit T = ThermalShallowWaterHamiltonian::buoyancy_gradient_unit(), ratio = Unit::value("Qv") / Unit::value("h");
    const auto temperature = [this](const StateExprs& v) {
        return vw::divide(cells_->H->buoyancy_gradient(v),
                          S_->saturation().entropy_slope(vw::divide(v.at(cells_->S), v.at(cells_->h))));
    };
    const auto vapour = [this](const StateExprs& v) { return vw::divide(v.at(index_[1]), v.at(cells_->h)); };
    row.add("min_temperature", stats_(x, "min temperature", [&](const StateExprs& v) { return declib::min_of(temperature(v)); }), T);
    row.add("max_temperature", stats_(x, "max temperature", [&](const StateExprs& v) { return declib::max_of(temperature(v)); }), T);
    row.add("min_vapour", stats_(x, "min vapour", [&](const StateExprs& v) { return declib::min_of(vapour(v)); }), ratio);
    row.add("max_vapour", stats_(x, "max vapour", [&](const StateExprs& v) { return declib::max_of(vapour(v)); }), ratio);
}

} // namespace gemina
