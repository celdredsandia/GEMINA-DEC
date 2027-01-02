#include "gemina/brackets/fourth_order_regularization.hpp"

#include <algorithm>
#include <array>
#include <utility>

#include <petscvec.h>

#include "declib/declib.hpp"
#include "declib/operators/flux_limiter.hpp"
#include "../discrete/entry_formulas.hpp"
#include "gemina/brackets/curl_form_regularization.hpp"
#include "shallow_water_metric.hpp"
#include "velocity_jumps.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/compressible_euler.hpp"
#include "gemina/system/functional.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/system/point_nodes.hpp"

namespace gemina {

namespace vw = declib::valuewise;
namespace sm = declib::stencil_math;

using Values = std::vector<declib::StencilValue>;

// The formulas are split into nodes on purpose: neighbours are read by nodes of one input, and nodes of many inputs
// are per cell. The derivatives of one large stencil of many inputs are kernels of megabytes.
struct FourthOrderRegularization::Ops {
    declib::SpacePtr C, M;           // densities; vectors per cell, in the layout of dH/dm
    std::vector<declib::OpPtr> pick; // component a of a vector per cell
    std::vector<declib::OpPtr> put;  // its transpose
    // Per axis: the undivided second difference of the cells with both neighbours, 0 in the cells beside a boundary.
    std::vector<std::shared_ptr<const declib::StencilOperator>> second;
    // Per axis: the difference of the bracket. Of order 4: `second`. Of order 2: the one over the face above a cell, kept as a value of
    // that cell, 0 on a boundary.
    std::vector<std::shared_ptr<const declib::StencilOperator>> difference;
    std::vector<std::shared_ptr<const declib::StencilOperator>> back; // its transpose for values that are 0 where it is 0
    // Order 2, per axis: the mean over the face above a cell (beside a boundary: the value), and its transpose.
    std::vector<std::shared_ptr<const declib::StencilOperator>> mean, share;
    std::vector<std::shared_ptr<const declib::StencilOperator>> squared_jumps; // per axis: the mean of the two squared jumps
    std::vector<std::shared_ptr<const declib::StencilOperator>> common; // per axis: the part three neighbours share, as below
    std::vector<std::shared_ptr<const declib::StencilOperator>> extend; // per axis: into the cells beside a boundary (null: none)
    std::shared_ptr<const declib::Form> ones;                // 1 in every cell; beyond a boundary a stencil reads 0
    std::vector<std::shared_ptr<const declib::Form>> inner;  // per axis: 1 in the cells with both neighbours, 0 beside a
                                                             // boundary (null on a periodic axis)
    std::vector<std::shared_ptr<const declib::Form>> sites;  // per axis: 1 where `difference` is not 0 (null: everywhere)
    // On a stretched grid, per axis: the parts -L^T (a value of the cell) that a cell receives from the cells below and
    // above it, relative to that value and per volume (without the sign); empty on equal cells, where both are 1. Of order 2: from
    // the face below and from the one above.
    std::vector<std::shared_ptr<const declib::Form>> from_below, from_above;
    std::shared_ptr<const declib::StencilOperator> lowest, highest; // over a cell and its face neighbours
    declib::Expr volume, sign, sign_m; // cell volumes, and the signs of the pairing of densities and vectors
    std::vector<declib::Expr> inverse_width; // per axis: 1 / (the width of the cell, or the distance of the two cells)
    declib::Expr width;                      // the smallest width of the cell
    declib::Expr topography;                 // shallow water: the height of the bottom (null: 0)
    std::vector<declib::Expr> bottom;        // per axis: its difference
};

/// Point values per cell at a state: the densities (rho, m by component, s, and the water densities of a moist
/// fluid), u and sigma = s / rho, rho c_v, the coefficients of the energy's second derivative and its round-off, and
/// the speed. In shallow water rho is the depth and s the density that the bracket acts on.
struct FourthOrderRegularization::Fields {
    std::vector<declib::Expr> q, u;
    declib::Expr rho, sigma, heat_capacity, compression, mixed, thermal, floor, speed;
    // Shallow water only.
    std::vector<declib::Expr> ratios;  // water / rho
    declib::Expr slope;                // d(sigma) / d(buoyancy), null: 1
    std::vector<declib::Expr> entropy; // the gradient (by h, m, S, water) of the model's entropy, null where S itself is the entropy
};

/// What a cell can give up or take: the density down to and up to the extremes of its neighbourhood, and
/// s - (the lowest sigma of its neighbourhood) rho.
struct FourthOrderRegularization::Rooms {
    declib::Expr below, above, entropy, lowest_sigma;
    /// (A ratio's) value times rho above its lowest and below its highest one around the cell, and these two.
    struct Ratio {
        declib::Expr down, up, lowest, highest;
    };
    std::vector<Ratio> ratios; // shallow water: of sigma (its lower bound is `entropy`), then of the water
};

namespace {

using Offset = std::array<int, 3>;

Offset along(int axis, int by)
{
    Offset o{0, 0, 0};
    o[static_cast<std::size_t>(axis)] = by;
    return o;
}

declib::Expr value_of(const std::shared_ptr<const declib::StencilOperator>& op, const declib::Expr& e)
{
    return (*op)(std::vector<declib::Expr>{e});
}

/// sum_i a_i b_i per cell.
declib::Expr dot(const std::vector<declib::Expr>& a, const std::vector<declib::Expr>& b)
{
    std::vector<declib::Expr> in = a;
    in.insert(in.end(), b.begin(), b.end());
    return detail::formula("dot product", in, a.front().space(), [k = a.size()](const Values& v) {
        auto sum = v[0] * v[k];
        for (std::size_t i = 1; i < k; ++i) sum += v[i] * v[k + i];
        return sum;
    });
}

using Coefficients = std::vector<std::shared_ptr<const declib::Form>>;

/// @p v where coefficient 0 of @p s is 1 at @p at, @p other where it is 0.
declib::StencilValue where(declib::Stencil& s, unsigned cell, const Offset& at, const declib::StencilValue& v,
                           const declib::StencilValue& other)
{
    return sm::select(s.coefficient(0, cell, at) - 0.5, v, other);
}

/// The part of @p need that fits into @p room, in [0, 1].
declib::StencilValue part(const declib::StencilValue& room, const declib::StencilValue& need)
{
    const auto zero = need.stencil()->constant(0), one = need.stencil()->constant(1);
    return sm::select(need - room, sm::max(room, zero) / sm::max(need, 1e-300 * one), one);
}

} // namespace

FourthOrderRegularization::FourthOrderRegularization(std::shared_ptr<const DecContext> ctx, const Config& block, int order)
    : ctx_(std::move(ctx)), block_(block), path_(block.path()), order_(order), strength_(order == 2 ? 1.0 / 4 : 1.0 / 16)
{
    if (order != 2 && order != 4) throw Error("fourth-order-regularization: the order is 2 or 4");
    block.expect_keys({"type", "strength", "limiter", "point_jacobians", "variable", "velocity_strength"});
    point_jacobians_ = point_jacobians_of(block);
    strength_ = block.get<Real>("strength", strength_);
    if (!(strength_ >= 0)) throw ConfigError(path_ + ".strength", "must be nonnegative");
    const auto limiter = block.get<std::string>("limiter", "relaxed");
    if (limiter != "relaxed" && limiter != "local" && limiter != "none")
        throw ConfigError(path_ + ".limiter", "unknown limiter '" + limiter + "' (known: relaxed, local, none)");
    if (block.has("variable")) {
        variable_ = block.get<std::string>("variable");
        if (variable_ != "entropy" && variable_ != "buoyancy")
            throw ConfigError(path_ + ".variable", "unknown variable '" + variable_ + "' (known: entropy, buoyancy)");
    }
    limited_ = limiter != "none";
    relaxed_ = limiter == "relaxed";
}

FourthOrderRegularization::~FourthOrderRegularization() = default;

void FourthOrderRegularization::bind(const VariableSet& vars, const Hamiltonian& H)
{
    curl_.reset();
    if (vars.contains("v")) {
        curl_ = std::make_unique<CurlFormRegularization>(ctx_, block_, order_);
        curl_->bind(vars, H);
        return;
    }
    if (ctx_->mapped() && ctx_->geometry().type != MeshGeometry::Type::Stretched)
        throw ConfigError(path_, name() + " needs a rectilinear or a stretched mesh: on the other mapped "
                                 "ones its differences do not remove linear fields, and momentum is not conserved");
    fluid_ = dynamic_cast<const FluidHamiltonian*>(&H);
    water_ = dynamic_cast<const ThermalShallowWaterHamiltonian*>(&H);
    if (!fluid_ && !water_)
        throw ConfigError(path_, "needs the energy of a fluid with a mass and an entropy density (compressible-euler, "
                                 "thermal-shallow-water or moist-thermal-shallow-water)");
    if (!vars.contains("m")) throw ConfigError(path_, "needs the momentum m of the lie-poisson bracket or the velocity v of curl-form");
    if (block_.has("velocity_strength")) throw ConfigError(path_ + ".velocity_strength", "is for the curl form only");
    if (fluid_ && !variable_.empty()) throw ConfigError(path_ + ".variable", "is for the shallow water energies only");
    H_ = &H;
    vars_ = &vars;
    im_ = vars.index("m");
    irho_ = vars.index(water_ ? "h" : fluid_->mass_variable());
    is_ = vars.index(water_ ? "S" : fluid_->entropy_variable());
    iwater_.clear();
    if (water_ && water_->moist())
        for (const char* q : {"Qv", "Qc", "Qr"}) iwater_.push_back(vars.index(q));
    ops_ = std::make_unique<Ops>();
    auto& o = *ops_;
    o.C = vars.space(vars[irho_].name);
    o.M = vars.dual_space("m");
    const auto n = static_cast<std::size_t>(ctx_->dim());
    if (vars.space("m")->local_size() != o.C->local_size() * n)
        throw ConfigError(path_, "m and the densities do not share their cells (use twisted-on-primal)");
    o.ones = std::make_shared<const declib::Form>(vw::constant(o.C, 1));
    const auto stencil = [&o](const char* name, std::function<declib::StencilValue(declib::Stencil&, unsigned)> f,
                              const Coefficients& coefficients = {}) {
        return declib::StencilOperator::create(
            {o.C}, o.C,
            [f = std::move(f)](declib::Stencil& s) {
                for (const unsigned cell : s.range_strata()) s.assign(cell, f(s, cell));
            },
            name, coefficients);
    };
    constexpr Offset here{0, 0, 0};
    const bool stretched = ctx_->mapped();
    declib::Form volume = o.C->zeros();
    VecCopy(ctx_->cell_volumes().global_vec(), volume.global_vec());
    for (std::size_t a = 0; a < n; ++a) {
        std::vector<Scalar> unit(n, 0);
        unit[a] = 1;
        o.pick.push_back(declib::fiber_map(o.M, o.C, unit));
        o.put.push_back(declib::fiber_map(o.C, o.M, unit));
        const Offset up = along(static_cast<int>(a), 1), down = along(static_cast<int>(a), -1);
        const auto difference = [up, down](declib::Stencil& s, unsigned cell) {
            return s.read(0, cell, up) - 2.0 * s.read(0, cell) + s.read(0, cell, down);
        };
        o.back.push_back(stencil("second difference", difference));
        o.squared_jumps.push_back(detail::mean_squared_jump(o.C, static_cast<int>(a), ctx_->periodic()[a]));
        // |minmod| of three values: the smallest size if the signs agree, else 0.
        const auto shared = [](const declib::StencilValue& v, const declib::StencilValue& p, const declib::StencilValue& q) {
            const auto zero = v.stencil()->constant(0);
            return sm::max(sm::min(v, sm::min(p, q)), zero) + sm::max(sm::min(-v, sm::min(-p, -q)), zero);
        };
        if (ctx_->periodic()[a]) {
            o.inner.push_back(nullptr);
            o.extend.push_back(nullptr);
            o.second.push_back(o.back.back());
            if (stretched) weigh_differences(a, volume);
            o.common.push_back(stencil("smallest common part", [up, down, shared](declib::Stencil& s, unsigned cell) {
                return shared(s.read(0, cell), s.read(0, cell, up), s.read(0, cell, down));
            }));
            continue;
        }
        declib::Form inner = o.C->zeros();
        stencil("cells with both neighbours", [up, down](declib::Stencil& s, unsigned cell) {
            return s.read(0, cell, up) * s.read(0, cell, down);
        })->apply({o.ones.get()}, inner);
        o.inner.push_back(std::make_shared<const declib::Form>(std::move(inner)));
        o.second.push_back(stencil("second difference inside", [=](declib::Stencil& s, unsigned cell) {
            return where(s, cell, here, difference(s, cell), s.constant(0));
        }, {o.inner.back()}));
        if (stretched) weigh_differences(a, volume);
        // The cells beside a boundary have no second difference: their neighbours leave it out, and they take the
        // result of the next cell.
        o.common.push_back(stencil("smallest common part", [up, down, shared](declib::Stencil& s, unsigned cell) {
            const auto v = s.read(0, cell);
            return shared(v, where(s, cell, up, s.read(0, cell, up), v), where(s, cell, down, s.read(0, cell, down), v));
        }, {o.inner.back()}));
        o.extend.push_back(stencil("beside a boundary", [up, down, here](declib::Stencil& s, unsigned cell) {
            const auto zero = s.constant(0);
            const auto next = where(s, cell, up, s.read(0, cell, up), where(s, cell, down, s.read(0, cell, down), zero));
            return where(s, cell, here, s.read(0, cell), next);
        }, {o.inner.back()}));
    }
    if (order_ == 2) face_differences(volume);
    else {
        o.difference = o.second;
        o.sites = o.inner;
    }
    o.lowest = declib::NeighbourExtremum::create(o.C, declib::Extremum::Minimum);
    o.highest = declib::NeighbourExtremum::create(o.C, declib::Extremum::Maximum);
    declib::Form sign = o.C->zeros(), sign_m = o.M->zeros(), width = o.C->zeros();
    VecCopy(ctx_->cell_widths().global_vec(), width.global_vec());
    o.width = declib::Expr::constant(std::move(width), "smallest cell widths");
    for (std::size_t a = 0; a < n; ++a) {
        declib::Form inverse = o.C->zeros();
        VecCopy(ctx_->axis_widths(static_cast<int>(a)).global_vec(), inverse.global_vec());
        if (order_ == 2) { // (between the centers of the two cells)
            const declib::Form width = inverse.copy();
            o.mean[a]->apply({&width}, inverse);
        }
        VecReciprocal(inverse.global_vec());
        o.inverse_width.push_back(declib::Expr::constant(std::move(inverse), "inverse cell widths"));
    }
    for (const auto& [V, to] : {std::pair{o.C, &sign}, std::pair{vars.space("m"), &sign_m}}) {
        Vec s = declib::TopologicalPairing::signs(*V);
        VecCopy(s, to->global_vec());
        VecDestroy(&s);
    }
    o.volume = declib::Expr::constant(std::move(volume), "cell volumes");
    o.sign = declib::Expr::constant(std::move(sign), "pairing signs");
    o.sign_m = declib::Expr::constant(std::move(sign_m), "pairing signs of m");
    if (!water_) return;
    cells_ = std::make_unique<ShallowWaterCells>();
    cells_->bind(vars, H, path_, name());
    declib::Form bottom = o.C->zeros();
    VecCopy(water_->topography().global_vec(), bottom.global_vec());
    if (bottom.norm2() == 0) return;
    for (const auto& difference : o.difference) {
        declib::Form d = o.C->zeros();
        difference->apply({&bottom}, d);
        o.bottom.push_back(declib::Expr::constant(std::move(d), "difference of the topography"));
    }
    o.topography = declib::Expr::constant(std::move(bottom), "topography");
}

void FourthOrderRegularization::bind_entropy(const Entropy& S)
{
    if (curl_) return curl_->bind_entropy(S);
    S_ = &S;
    if (!water_) return;
    // S itself is the entropy, or a nonlinear one of the densities, of which the bracket takes the gradient.
    const auto v = S.required_variables();
    if (std::find(v.begin(), v.end(), "S") == v.end())
        throw ConfigError(path_, name() + " needs an entropy that depends on S: shallow-water, "
                                 "moist-shallow-water, or total-entropy with variable: S");
    nonlinear_ = dynamic_cast<const TotalEntropy*>(&S) == nullptr;
}

void FourthOrderRegularization::adjust_initial_state(State& x) const
{
    if (curl_) return curl_->adjust_initial_state(x);
    if (!water_) return;
    cells_->check_temperature(*ctx_, x, path_, name());
    cells_->check_buoyancy(*ctx_, x, path_, name());
}

void FourthOrderRegularization::weigh_differences(std::size_t axis, const declib::Form& volume)
{
    // With the distances d-, d+ between the centers of the cells, L v = 2 (d- (v+ - v) + d+ (v- - v)) / (d- + d+) removes
    // linear fields; it is 0 in the cells beside a boundary. For its transpose with the volumes V, the part of a value f
    // that a cell sends up is V f 2 d- / (d- + d+), divided by the volume of the cell above, which gets it.
    auto& o = *ops_;
    const Offset up = along(static_cast<int>(axis), 1), down = along(static_cast<int>(axis), -1);
    declib::Form centers = o.C->zeros();
    VecCopy(ctx_->cell_centroids()[axis].global_vec(), centers.global_vec());
    using Formula = std::function<declib::StencilValue(declib::Stencil&, unsigned)>;
    const auto evaluate = [&o](const char* name, const Formula& f, const std::vector<const declib::Form*>& in) {
        declib::Form out = o.C->zeros();
        declib::StencilOperator::create(std::vector<declib::SpacePtr>(in.size(), o.C), o.C,
                                        [&f](declib::Stencil& s) {
                                            for (const unsigned cell : s.range_strata()) s.assign(cell, f(s, cell));
                                        },
                                        name)
            ->apply(in, out);
        return std::make_shared<const declib::Form>(std::move(out));
    };
    const auto& inner = o.inner[axis] ? *o.inner[axis] : *o.ones;
    const auto weight = [&](const char* name, const Offset& opposite) {
        return evaluate(name, [=, periodic = ctx_->periodic()[axis], period = ctx_->lengths()[axis]](declib::Stencil& s, unsigned cell) {
            const auto distance = [&](const Offset& to) {
                const auto d = sm::abs(s.read(0, cell, to) - s.read(0, cell));
                return periodic ? sm::min(d, sm::abs(period - d)) : d; // (across the end of the axis)
            };
            const auto sum = distance(up) + distance(down);
            return s.read(1, cell) * 2.0 * distance(opposite) / sum;
        }, {&centers, &inner});
    };
    const auto above = weight("weight of the cell above", down), below = weight("weight of the cell below", up);
    const auto received = [&](const char* name, const Offset& from, const declib::Form& sent) {
        return evaluate(name, [=](declib::Stencil& s, unsigned cell) {
            return s.read(0, cell, from) * s.read(1, cell, from) / s.read(0, cell);
        }, {&volume, &sent});
    };
    o.from_below.push_back(received("part from the cell below", down, *above));
    o.from_above.push_back(received("part from the cell above", up, *below));
    o.second[axis] = declib::StencilOperator::create({o.C}, o.C, [=](declib::Stencil& s) {
        for (const unsigned cell : s.range_strata()) {
            const auto v = s.read(0, cell);
            s.assign(cell, s.coefficient(0, cell) * (s.read(0, cell, up) - v) + s.coefficient(1, cell) * (s.read(0, cell, down) - v));
        }
    }, "weighted second difference", {above, below});
    o.back[axis] = declib::StencilOperator::create({o.C}, o.C, [=](declib::Stencil& s) {
        for (const unsigned cell : s.range_strata())
            s.assign(cell, s.coefficient(0, cell) * s.read(0, cell, down) - 2.0 * s.read(0, cell) + s.coefficient(1, cell) * s.read(0, cell, up));
    }, "transpose of the weighted second difference", {o.from_below[axis], o.from_above[axis]});
}

void FourthOrderRegularization::face_differences(const declib::Form& volume)
{
    auto& o = *ops_;
    const bool stretched = ctx_->mapped();
    constexpr Offset here{0, 0, 0};
    o.back.clear();
    o.from_below.clear();
    o.from_above.clear();
    for (std::size_t a = 0; a < o.pick.size(); ++a) {
        const Offset up = along(static_cast<int>(a), 1), down = along(static_cast<int>(a), -1);
        const auto stencil = [&o](const char* name, std::function<declib::StencilValue(declib::Stencil&, unsigned)> f,
                                  const Coefficients& coefficients) {
            return declib::StencilOperator::create({o.C}, o.C, [f = std::move(f)](declib::Stencil& s) {
                for (const unsigned cell : s.range_strata()) s.assign(cell, f(s, cell));
            }, name, coefficients);
        };
        Coefficients sites; // 1 in the cells with a neighbour above
        if (!ctx_->periodic()[a]) {
            declib::Form site = o.C->zeros();
            stencil("cells with a neighbour above", [up](declib::Stencil& s, unsigned cell) { return s.read(0, cell, up); }, {})
                ->apply({o.ones.get()}, site);
            sites.push_back(std::make_shared<const declib::Form>(std::move(site)));
        }
        o.sites.push_back(sites.empty() ? nullptr : sites.front());
        const bool bounded = !sites.empty();
        o.difference.push_back(stencil("difference over a face", [=](declib::Stencil& s, unsigned cell) {
            const auto d = s.read(0, cell, up) - s.read(0, cell);
            return bounded ? where(s, cell, here, d, s.constant(0)) : d;
        }, sites));
        o.mean.push_back(stencil("mean over a face", [=](declib::Stencil& s, unsigned cell) {
            const auto v = s.read(0, cell), m = 0.5 * (v + s.read(0, cell, up));
            return bounded ? where(s, cell, here, m, v) : m;
        }, sites));
        if (!stretched) {
            o.back.push_back(stencil("transpose of the difference over a face", [=](declib::Stencil& s, unsigned cell) {
                return s.read(0, cell, down) - s.read(0, cell);
            }, {}));
            o.share.push_back(stencil("halves of two faces", [=](declib::Stencil& s, unsigned cell) {
                return 0.5 * (s.read(0, cell, down) + s.read(0, cell));
            }, {}));
            continue;
        }
        // The volume between the centers of two cells is the mean of theirs.
        declib::Form between = o.C->zeros(), below = o.C->zeros(), above = o.C->zeros();
        o.mean[a]->apply({&volume}, between);
        declib::StencilOperator::create({o.C, o.C}, o.C, [=](declib::Stencil& s) {
            for (const unsigned cell : s.range_strata()) s.assign(cell, s.read(0, cell, down) / s.read(1, cell));
        }, "part from the face below")->apply({&between, &volume}, below);
        VecPointwiseDivide(above.global_vec(), between.global_vec(), volume.global_vec());
        o.from_below.push_back(std::make_shared<const declib::Form>(std::move(below)));
        o.from_above.push_back(std::make_shared<const declib::Form>(std::move(above)));
        const Coefficients parts{o.from_below[a], o.from_above[a]};
        o.back.push_back(stencil("transpose of the difference over a face", [=](declib::Stencil& s, unsigned cell) {
            return s.coefficient(0, cell) * s.read(0, cell, down) - s.coefficient(1, cell) * s.read(0, cell);
        }, parts));
        o.share.push_back(stencil("halves of two faces", [=](declib::Stencil& s, unsigned cell) {
            return 0.5 * (s.coefficient(0, cell) * s.read(0, cell, down) + s.coefficient(1, cell) * s.read(0, cell));
        }, parts));
    }
}

declib::Expr FourthOrderRegularization::on_cells(const declib::Expr& e) const
{
    const auto& C = ops_->C;
    return e.space() == C ? e : (*declib::layout_identity(e.space(), C))(e);
}

std::vector<declib::Expr> FourthOrderRegularization::gradient_values(const GradientExprs& a) const
{
    const auto& o = *ops_;
    const auto entry = [&](std::size_t i) { return or_zero(a.at(i), vars_->dual_space((*vars_)[i].name)); };
    std::vector<declib::Expr> out{vw::multiply(on_cells(entry(irho_)), o.sign)};
    const declib::Expr m = vw::multiply(entry(im_), o.sign_m);
    for (const auto& p : o.pick) out.push_back((*p)(m));
    out.push_back(vw::multiply(on_cells(entry(is_)), o.sign));
    for (const std::size_t i : iwater_) out.push_back(vw::multiply(on_cells(entry(i)), o.sign));
    return out;
}

void FourthOrderRegularization::to_entropy_variable(const Fields& f, std::vector<declib::Expr>& a) const
{
    // By the chain rule: the entropy density e(h, S, Q) takes the place of S, a_e = a_S / e_S, a_h -> a_h - a_e e_h.
    const std::size_t is = ops_->pick.size() + 1;
    a[is] = vw::divide(a[is], f.entropy[is]);
    for (std::size_t i = 0; i < a.size(); ++i)
        if (i == 0 || i > is) a[i] = a[i] - vw::multiply(a[is], f.entropy[i]);
}

FourthOrderRegularization::Fields FourthOrderRegularization::water_fields(const StateExprs& x) const
{
    const auto& o = *ops_;
    Fields f;
    const auto density = [&o](const declib::Expr& e) { return vw::divide(e, o.volume); };
    const declib::Expr h = density(on_cells(x.at(irho_)));
    const declib::Expr m = (*declib::layout_identity(x.at(im_).space(), o.M))(x.at(im_));
    const declib::Expr S = density(on_cells(x.at(is_))), s = vw::divide(S, h);
    f.rho = h;
    f.q.push_back(h);
    for (const auto& p : o.pick) {
        f.q.push_back(density((*p)(m)));
        f.u.push_back(vw::divide(f.q.back(), h));
    }
    f.q.push_back(S);
    for (const std::size_t i : iwater_) {
        f.q.push_back(density(on_cells(x.at(i))));
        f.ratios.push_back(vw::divide(f.q.back(), h));
    }
    f.sigma = s;
    f.heat_capacity = S; // the size of s - (its lowest value), for the round-off
    if (nonlinear_) {
        const auto F = declib::ComposedFunctional::create(*S_->expression(x), x, "entropy");
        GradientExprs g;
        for (std::size_t j = 0; j < x.size(); ++j) g.push_back(F->gradient_expression(static_cast<int>(j)));
        f.entropy = gradient_values(g);
        if (variable_ != "buoyancy") {
            // The entropy per mass: the entropy density is homogeneous of degree 1 in (h, S, Q), so it is the sum of these
            // times its derivatives.
            const std::size_t is = o.pick.size() + 1;
            f.slope = f.entropy[is];
            declib::Expr eta = f.entropy[0] + vw::multiply(s, f.slope);
            for (std::size_t i = 0; i < f.ratios.size(); ++i) eta = eta + vw::multiply(f.ratios[i], f.entropy[is + 1 + i]);
            f.sigma = eta;
            f.q[is] = vw::multiply(h, eta);
            f.heat_capacity = vw::multiply(S, f.slope);
        }
    }
    // The energy h |du|^2 + P dh dS of a change has no sign. Its size is measured by h |du|^2 + P (s dh^2 + h^2 ds^2 / (2 s)),
    // the second derivative of h |u|^2 / 2 + P h S / 2 in the variables (h, m, h ln s) without its mixed term.
    const Real P = water_->potential_factor();
    f.compression = P * s;
    f.thermal = detail::formula("thermal coefficient", {h, s}, o.C, [P](const Values& v) { return 0.5 * P * v[0] * v[0] / v[1]; });
    const declib::Expr c2 = P * S;
    f.floor = 1e-24 * vw::multiply(h, c2);
    declib::Expr speed2 = c2;
    for (const auto& u : f.u)
        for (const auto& J : o.squared_jumps) speed2 = speed2 + value_of(J, u);
    f.speed = vw::sqrt(speed2);
    return f;
}

FourthOrderRegularization::Fields FourthOrderRegularization::fields(const StateExprs& x) const
{
    if (water_) return water_fields(x);
    const auto& o = *ops_;
    Fields f;
    const auto density = [&o](const declib::Expr& e) { return vw::divide(e, o.volume); };
    f.q.push_back(density(on_cells(x.at(irho_))));
    const declib::Expr m = (*declib::layout_identity(x.at(im_).space(), o.M))(x.at(im_));
    for (const auto& p : o.pick) f.q.push_back(density((*p)(m)));
    f.q.push_back(density(on_cells(x.at(is_))));
    f.rho = f.q.front();
    for (std::size_t a = 0; a < o.pick.size(); ++a) f.u.push_back(vw::divide(f.q[1 + a], f.rho));
    f.sigma = vw::divide(f.q.back(), f.rho);

    const auto th = fluid_->thermodynamics_nodes(x, point_jacobians_);
    if (th.size() != 7) throw Error(name() + ": the energy gives no thermodynamics as graph nodes");
    const declib::Expr &rho = th[0], &T = th[1], &c2 = th[2], &heat = th[3], &pT = th[6];
    // d2H (dq, dq) = compression drho^2 + 2 mixed drho dsigma + thermal dsigma^2 + rho |du|^2 per volume, from
    // dT/dsigma = rho T / C at fixed rho, dT/drho = T p_T / (rho C) at fixed sigma, C = rho c_v.
    f.heat_capacity = heat;
    f.compression = vw::divide(c2, rho);
    f.mixed = detail::formula("mixed coefficient", {T, pT, heat}, o.C, [](const Values& v) { return v[0] * v[1] / v[2]; });
    f.thermal = detail::formula("thermal coefficient", {rho, T, heat}, o.C, [](const Values& v) { return v[0] * v[0] * v[1] / v[2]; });
    // Round-off of an energy density, for uniform states.
    f.floor = 1e-24 * vw::multiply(rho, T);

    declib::Expr speed2 = c2;
    for (const auto& u : f.u)
        for (const auto& J : o.squared_jumps) speed2 = speed2 + value_of(J, u);
    f.speed = vw::sqrt(speed2);
    return f;
}

FourthOrderRegularization::Rooms FourthOrderRegularization::rooms(const Fields& f) const
{
    const auto& o = *ops_;
    Rooms r;
    r.lowest_sigma = value_of(o.lowest, f.sigma);
    // Round-off counts as room, or it would switch the bracket off where rho or sigma is uniform.
    constexpr Real tolerance = 1e-10;
    // (Over a topography the surface is what the bracket smooths, so the bounds are those of its height; the depth keeps at
    // least half of the lowest one around it.)
    const declib::Expr level = o.topography ? f.rho + o.topography : f.rho;
    const declib::Expr low = value_of(o.lowest, level), high = value_of(o.highest, level);
    const declib::Expr shallowest = o.topography ? value_of(o.lowest, f.rho) : low;
    if (o.topography) {
        r.below = level - low + tolerance * f.rho;
        r.above = high - level + tolerance * f.rho;
    } else {
        r.below = (1 + tolerance) * f.rho - low;
        r.above = high - (1 - tolerance) * f.rho;
    }
    r.entropy = vw::multiply(f.rho, f.sigma - r.lowest_sigma) + tolerance * f.heat_capacity;
    // The same for a ratio with the size @p scale of rho times it.
    const auto ratio = [&](const declib::Expr& v, const declib::Expr& scale) {
        Rooms::Ratio b;
        b.lowest = value_of(o.lowest, v);
        b.highest = value_of(o.highest, v);
        b.down = vw::multiply(f.rho, v - b.lowest) + tolerance * scale;
        b.up = vw::multiply(f.rho, b.highest - v) + tolerance * scale;
        return b;
    };
    // (A ratio of water that is 0 everywhere needs some room too.)
    const auto water_size = [&](std::size_t i) { return vw::multiply(f.rho, vw::plus(value_of(o.highest, vw::abs(f.ratios[i])), 1e-12)); };
    if (water_) {
        r.ratios.push_back(ratio(f.sigma, f.heat_capacity));
        for (std::size_t i = 0; i < f.ratios.size(); ++i) r.ratios.push_back(ratio(f.ratios[i], water_size(i)));
    }
    if (relaxed_) {
        // The curvature that a cell shares with its neighbours: the whole of it at a smooth extremum, more than the
        // bracket changes there in a step, and nothing beside a jump or in noise. And a small part of the range of the
        // neighbourhood: without it theta jumps from 1 to 0 where a part of a cell at an extreme changes its sign,
        // and Newton's method stalls there.
        const Real scale = (order_ == 2 ? 4 : 16) * strength_ * static_cast<Real>(o.pick.size());
        constexpr Real share = 0.02;
        const auto allowance = [&](const declib::Expr& v, const declib::Expr& low, const declib::Expr& high) {
            declib::Expr sum;
            for (std::size_t a = 0; a < o.second.size(); ++a) {
                declib::Expr c = value_of(o.common[a], value_of(o.second[a], v));
                if (o.extend[a]) c = value_of(o.extend[a], c);
                sum = sum ? sum + c : c;
            }
            return scale * sum + share * (high - low);
        };
        const declib::Expr extra = allowance(level, low, high);
        // (The density keeps at least half of the lowest one around it.)
        r.below = r.below + (o.topography ? extra : vw::min(extra, 0.5 * low));
        r.above = r.above + extra;
        // (Where sigma is nearly uniform its own part is noise: rho c_v times the relative one of rho is the scale.)
        r.entropy = r.entropy + vw::multiply(f.rho, allowance(f.sigma, r.lowest_sigma, value_of(o.highest, f.sigma))) +
                    vw::multiply(vw::divide(f.heat_capacity, f.rho), extra);
        for (std::size_t i = 0; i < r.ratios.size(); ++i) {
            auto& b = r.ratios[i];
            const declib::Expr& v = i == 0 ? f.sigma : f.ratios[i - 1];
            const declib::Expr more = vw::multiply(f.rho, allowance(v, b.lowest, b.highest)) +
                                      vw::multiply(vw::divide(i == 0 ? f.heat_capacity : water_size(i - 1), f.rho), extra);
            b.up = b.up + more;
            // (Water stays nonnegative: its ratio gets half of its lowest value at most.)
            b.down = b.down + (i == 0 ? more : vw::min(more, 0.5 * vw::multiply(f.rho, b.lowest)));
        }
    }
    if (o.topography) r.below = vw::min(r.below, f.rho - 0.5 * shallowest);
    return r;
}

declib::Expr FourthOrderRegularization::factor(const Fields& f, const Rooms& room, std::size_t axis,
                                               const std::vector<declib::Expr>& parts) const
{
    // A cell sends -L (its value) to itself and to its two neighbours along the axis: 2, -1 and -1 times (mass, entropy).
    // Every cell receives three such parts per axis and gives each of them the share 1 / (3 dim) of its room, over the
    // step h / speed (h its smallest width): twice the step h / (2 speed) that the bounds are for, since x + t (R + R') is the mean of
    // x + 2 t R and x + 2 t R' and the rates R' of the rest of the system are given the other half.
    // Of order 2 a face sends its value to the cell below it and takes it from the one above: two parts per axis and cell.
    const auto& o = *ops_;
    const declib::Expr &mass = parts.at(0), &entropy = parts.at(1);
    const Offset up = along(static_cast<int>(axis), 1), down = along(static_cast<int>(axis), -1);
    const auto& inner = o.sites[axis]; // (the others send nothing)
    const bool stretched = !o.from_below.empty();
    const bool faces = order_ == 2;
    const Real shares = (faces ? 2.0 : 3.0) * static_cast<Real>(o.pick.size());
    Coefficients coefficients;
    if (inner) coefficients.push_back(inner);
    const unsigned first = inner ? 1 : 0; // (the parts from below and above on a stretched grid)
    if (stretched) coefficients.insert(coefficients.end(), {o.from_below[axis], o.from_above[axis]});
    const declib::Expr rate = vw::divide(f.speed, o.width);
    using Part = std::function<declib::StencilValue(declib::Stencil&, unsigned, const Offset&, const declib::StencilValue&)>;
    const auto smallest = [&](const char* name, const std::vector<declib::Expr>& in, Part of_cell) {
        const auto op = declib::StencilOperator::create(
            std::vector<declib::SpacePtr>(in.size(), o.C), o.C,
            [of_cell = std::move(of_cell), up, down, shares, stretched, faces, first, bounded = inner != nullptr](declib::Stencil& s) {
                for (const unsigned cell : s.range_strata()) {
                    // (Input 0 is speed / h of the receiving cell.)
                    const auto own = (faces ? 1 : 2) * shares / s.read(0, cell);
                    auto least = of_cell(s, cell, Offset{0, 0, 0}, faces && stretched ? s.coefficient(first + 1, cell) * own : own);
                    for (unsigned side = 0; side < (faces ? 1U : 2U); ++side) { // the cell above receives from below
                        const Offset& to = side == 0 ? up : down;
                        const auto w = -shares / s.read(0, cell, to);
                        least = sm::min(least, of_cell(s, cell, to, stretched ? s.coefficient(first + side, cell, to) * w : w));
                    }
                    s.assign(cell, bounded ? where(s, cell, Offset{0, 0, 0}, least, s.constant(1)) : least);
                }
            },
            name, coefficients);
        return (*op)(in);
    };
    const declib::Expr below = smallest("limiter: lowest density", {rate, room.below, mass},
                                        [](declib::Stencil& s, unsigned cell, const Offset& to, const declib::StencilValue& w) {
                                            return part(s.read(1, cell, to), -w * s.read(2, cell));
                                        });
    const declib::Expr above = smallest("limiter: highest density", {rate, room.above, mass},
                                        [](declib::Stencil& s, unsigned cell, const Offset& to, const declib::StencilValue& w) {
                                            return part(s.read(1, cell, to), w * s.read(2, cell));
                                        });
    // s - (the lowest sigma) rho stays nonnegative; the heating only adds to it.
    const declib::Expr lowest = smallest("limiter: lowest specific entropy", {rate, room.entropy, mass, entropy, room.lowest_sigma},
                                         [](declib::Stencil& s, unsigned cell, const Offset& to, const declib::StencilValue& w) {
                                             return part(s.read(1, cell, to),
                                                         -w * (s.read(3, cell) - s.read(4, cell, to) * s.read(2, cell)));
                                         });
    declib::Expr least = vw::min(below, vw::min(above, lowest));
    // Shallow water: the highest sigma too (only the heating passes it), and both bounds of the ratios of water.
    for (std::size_t i = 0; i < room.ratios.size(); ++i) {
        const auto& b = room.ratios[i];
        const auto bound = [&](const char* name, const declib::Expr& available, const declib::Expr& limit, Real sign) {
            return smallest(name, {rate, available, mass, parts.at(1 + i), limit},
                            [sign](declib::Stencil& s, unsigned cell, const Offset& to, const declib::StencilValue& w) {
                                return part(s.read(1, cell, to),
                                            sign * w * (s.read(3, cell) - s.read(4, cell, to) * s.read(2, cell)));
                            });
        };
        least = vw::min(least, bound("limiter: highest ratio", b.up, b.highest, 1));
        if (i > 0) least = vw::min(least, bound("limiter: lowest ratio", b.down, b.lowest, -1));
    }
    return least;
}

std::vector<declib::Expr> FourthOrderRegularization::expression(const StateExprs& x, const GradientExprs& dH,
                                                                const GradientExprs& dS, const StateExprs& poisson) const
{
    if (curl_) return curl_->expression(x, dH, dS, poisson);
    return evaluate(x, dH, dS, nullptr);
}

std::vector<declib::Expr> FourthOrderRegularization::evaluate(const StateExprs& x, const GradientExprs& dH, const GradientExprs& dS,
                                                              std::vector<declib::Expr>* factors) const
{
    const auto& o = *ops_;
    const std::size_t n = o.pick.size(), is = n + 1, k = n + 2 + iwater_.size();
    const Fields f = fields(x);
    auto g = gradient_values(dH), a = gradient_values(dS);
    const bool entropy_variable = water_ && f.slope;     // the entropy density takes the place of S
    const bool other_entropy = nonlinear_ && !f.slope;   // the bracket acts on S, but S is not the entropy
    if (entropy_variable) {
        to_entropy_variable(f, g);
        to_entropy_variable(f, a);
    }
    const Rooms room = limited_ ? rooms(f) : Rooms{};

    std::vector<declib::Expr> rate(k); // of the densities
    for (std::size_t axis = 0; axis < n; ++axis) {
        // The value of the cell, or of order 2 the mean of the two cells of the face.
        const auto at = [&](const declib::Expr& v) { return order_ == 2 ? value_of(o.mean[axis], v) : v; };
        const declib::Expr rho = at(f.rho), sigma = at(f.sigma), slope = f.slope ? at(f.slope) : f.slope;
        const declib::Expr T = at(g[is]), as = at(a[is]);
        std::vector<declib::Expr> u, ratios;
        for (const auto& v : f.u) u.push_back(at(v));
        for (const auto& v : f.ratios) ratios.push_back(at(v));
        const auto difference = [&](const std::vector<declib::Expr>& v) {
            std::vector<declib::Expr> out;
            for (const auto& e : v) out.push_back(value_of(o.difference[axis], e));
            return out;
        };
        auto Lq = difference(f.q);
        const auto Lg = difference(g), La = difference(a);
        if (!o.bottom.empty()) {
            // The surface takes the place of the depth, and the other densities move with the water: a lake at rest has no
            // difference, and uniform velocities, buoyancies and ratios stay uniform.
            const auto& b = o.bottom[axis];
            Lq[0] = Lq[0] + b;
            for (std::size_t i = 0; i < n; ++i) Lq[1 + i] = Lq[1 + i] + vw::multiply(b, u[i]);
            Lq[is] = Lq[is] + vw::multiply(b, sigma);
            for (std::size_t i = 0; i < f.ratios.size(); ++i) Lq[is + 1 + i] = Lq[is + 1 + i] + vw::multiply(b, ratios[i]);
        }
        // The changes of u and sigma that belong to the change Lq of the densities.
        const auto change = [&](const declib::Expr& value, const declib::Expr& dq) {
            return detail::formula("change of a specific value", {rho, value, Lq[0], dq}, o.C,
                                   [](const Values& v) { return (v[3] - v[1] * v[2]) / v[0]; });
        };
        std::vector<declib::Expr> du;
        for (std::size_t i = 0; i < n; ++i) du.push_back(change(u[i], Lq[1 + i]));
        declib::Expr internal;
        if (water_) {
            declib::Expr ds = change(sigma, Lq[is]);
            if (slope) ds = vw::divide(ds, slope);
            internal = detail::formula("size of the internal energy", {at(f.compression), at(f.thermal), Lq[0], ds}, o.C,
                                       [](const Values& v) { return v[0] * v[2] * v[2] + v[1] * v[3] * v[3]; });
        } else {
            internal = detail::formula(
                "second derivative of the internal energy", {at(f.compression), at(f.mixed), at(f.thermal), Lq[0], change(sigma, Lq.back())}, o.C,
                [](const Values& v) { return v[0] * v[3] * v[3] + 2.0 * v[1] * v[3] * v[4] + v[2] * v[4] * v[4]; });
        }
        declib::Expr b = internal + vw::multiply(rho, dot(du, du)), floor = at(f.floor);
        b = b + floor;
        const declib::Expr heat = dot(Lq, Lg); // Lx . L dH
        declib::Expr work = heat;              // Lx . Phi of the entropy, which is L dH where that is the variable
        if (other_entropy) {
            const declib::Expr slope_S = at(f.entropy[is]);
            work = vw::multiply(slope_S, heat) - vw::multiply(T, dot(Lq, difference(f.entropy)));
            b = vw::multiply(slope_S, b);
            floor = vw::multiply(slope_S, floor);
        }
        const declib::Expr psi = detail::formula("switch", {work, b, floor}, o.C, [](const Values& v) {
            const auto zero = v[0].stencil()->constant(0), one = v[0].stencil()->constant(1);
            const auto z = (v[0] + v[2]) / v[1];
            const auto t = sm::min(sm::max(10.0 * z, zero), one);
            return sm::select(z - 0.1, 1.0 / sm::max(z, 0.1 * one), 10.0 * t * (3.0 - 2.0 * t));
        });
        declib::Expr weight = detail::formula("weight", {at(f.speed), psi, b, T, o.inverse_width[axis]}, o.C, [c = strength_](const Values& v) {
            return c * v[4] * v[0] * v[1] / (v[3] * v[2]); // nu psi / (T b)
        });
        if (limited_) {
            // The factor belongs to the state: it bounds T Q of the total entropy, whose force is L dH, whatever dS is, so
            // the bracket stays linear in dS and symmetric.
            const declib::Expr flux = detail::formula("limited rate", {weight, T, work}, o.C,
                                                      [](const Values& v) { return v[0] * v[1] * v[2]; });
            std::vector<declib::Expr> parts{vw::multiply(flux, Lq[0])};
            for (std::size_t i = is; i < k; ++i) parts.push_back(vw::multiply(flux, Lq[i]));
            const declib::Expr theta = factor(f, room, axis, parts);
            if (factors) factors->push_back(theta);
            weight = vw::multiply(weight, theta);
        }
        // w (Lx . Phi(a)) = w (a_s Lx . L dH - T Lx . L a).
        const declib::Expr p = detail::formula("projected force", {weight, T, as, heat, dot(Lq, La)}, o.C, [](const Values& v) {
            return v[0] * (v[2] * v[3] - v[1] * v[4]);
        });
        const declib::Expr Tp = vw::multiply(T, p);
        for (std::size_t i = 0; i < k; ++i) {
            // (Lq is 0 beside a boundary, so this is the transpose of `difference` there too.)
            const declib::Expr r = -1.0 * value_of(o.back[axis], vw::multiply(Tp, Lq[i]));
            rate[i] = rate[i] ? rate[i] + r : r;
        }
        const declib::Expr heating = vw::multiply(p, heat);
        rate[is] = rate[is] + (order_ == 2 ? value_of(o.share[axis], heating) : heating);
    }
    if (entropy_variable) {
        // Back to S: e_S S_t = e_t - e_h h_t - e_Q Q_t.
        declib::Expr r = rate[is] - vw::multiply(f.entropy[0], rate[0]);
        for (std::size_t i = is + 1; i < k; ++i) r = r - vw::multiply(f.entropy[i], rate[i]);
        rate[is] = vw::divide(r, f.slope);
    }

    std::vector<declib::Expr> out(vars_->size());
    const auto into = [&](std::size_t i, const declib::Expr& e) {
        const auto& V = vars_->space((*vars_)[i].name);
        out[i] = e.space() == V ? e : (*declib::layout_identity(e.space(), V))(e);
    };
    for (auto& r : rate) r = vw::multiply(o.volume, r);
    declib::Expr m;
    for (std::size_t i = 0; i < n; ++i) {
        const declib::Expr c = (*o.put[i])(rate[1 + i]);
        m = m ? m + c : c;
    }
    into(irho_, rate.front());
    into(im_, m);
    into(is_, rate[is]);
    for (std::size_t i = 0; i < iwater_.size(); ++i) into(iwater_[i], rate[is + 1 + i]);
    return out;
}

void FourthOrderRegularization::statistics(const State& x, StatsRow& row) const
{
    if (curl_) return curl_->statistics(x, row);
    const std::string label = order_ == 2 ? "second_order" : "fourth_order";
    const auto gradient = [](const declib::ScalarExpr& F, const StateExprs& v, const char* name) {
        const auto graph = declib::ComposedFunctional::create(F, v, name);
        GradientExprs g;
        for (std::size_t j = 0; j < v.size(); ++j) g.push_back(graph->gradient_expression(static_cast<int>(j)));
        return g;
    };
    if (S_) {
        const Real production = stats_(x, "entropy production", [&](const StateExprs& v) {
            const GradientExprs dS = gradient(*S_->expression(v), v, "entropy");
            const auto rate = expression(v, gradient(*H_->expression(v), v, "energy"), dS, StateExprs(v.size()));
            // The entropy depends on densities only.
            declib::ScalarExpr sum;
            std::vector<std::size_t> densities{irho_, is_};
            densities.insert(densities.end(), iwater_.begin(), iwater_.end());
            for (const std::size_t j : densities)
                if (dS[j]) sum = sum + declib::sum_of(vw::multiply(vw::multiply(on_cells(dS[j]), ops_->sign), on_cells(rate[j])));
            return sum;
        });
        row.add("entropy_production_" + name(), production, S_->unit() / Unit::time());
    }
    const Real rate = stats_(x, "rate", [this](const StateExprs& v) { return declib::max_of(vw::divide(fields(v).speed, ops_->width)); });
    row.add("max_" + label + "_rate", strength_ * rate, Unit::one() / Unit::time());
    if (!limited_) return;
    const auto factors = [&](const StateExprs& v) {
        std::vector<declib::Expr> theta;
        (void)evaluate(v, gradient(*H_->expression(v), v, "energy"), GradientExprs(v.size()), &theta);
        return theta;
    };
    const Real least = stats_(x, "least factor", [&](const StateExprs& v) {
        const auto theta = factors(v);
        declib::Expr all = theta.front();
        for (std::size_t a = 1; a < theta.size(); ++a) all = vw::min(all, theta[a]);
        return declib::min_of(all);
    });
    const Real sum = stats_(x, "sum of factors", [&](const StateExprs& v) {
        declib::ScalarExpr total;
        for (const auto& t : factors(v)) total = total + declib::sum_of(t);
        return total;
    });
    PetscInt cells = 0;
    VecGetSize(ctx_->cell_volumes().global_vec(), &cells);
    row.add("min_" + label + "_factor", least, Unit::one());
    row.add("mean_" + label + "_factor", sum / static_cast<Real>(cells * ctx_->dim()), Unit::one());
}

} // namespace gemina
