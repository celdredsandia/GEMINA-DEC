#include "gemina/brackets/step_limiter.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <sstream>

#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;

/// Donor-cell substeps of one step; more means a step far beyond the transport's own limit.
constexpr int max_substeps = 50;
/// The widening of bounds other than 0, relative to themselves.
constexpr Real slack = 1e-14;
/// The part of a density that a limited step leaves in a cell, so that round-off does not make it negative.
constexpr Real reserve = 1e-14;
/// Added to that part: a cell with less than this counts as empty, before products of its content lose digits near the
/// smallest number that a double can hold.
constexpr Real floor_content = 1e-290;
/// Added to the square of the largest mass flux, so that a fluid at rest has a ratio.
constexpr Real no_flux = 1e-200;
/// Below this part of the largest mass flux the face ratio comes from the unit flux instead of a quotient of fluxes.
constexpr Real small_flux = 1e-3;

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("step_limiter: PETSc error");
}

Real largest(const declib::Form& f)
{
    PetscReal v = 0;
    check(VecMax(f.global_vec(), nullptr, &v));
    return v;
}

Real least(const declib::Form& f)
{
    PetscReal v = 0;
    check(VecMin(f.global_vec(), nullptr, &v));
    return v;
}

/// a / b, and 0 where b is 0.
void divide(const declib::Form& a, const declib::Form& b, declib::Form& out)
{
    check(VecPointwiseDivide(out.global_vec(), a.global_vec(), b.global_vec()));
}

StepLimiter::Bounds read_bounds(const Config& block)
{
    StepLimiter::Bounds b;
    const auto kind = block.get<std::string>("bounds", "positive");
    using Kind = StepLimiter::Bounds::Kind;
    if (kind == "local") b.kind = Kind::Local;
    else if (kind == "global") b.kind = Kind::Global;
    else if (kind == "none") b.kind = Kind::None;
    else if (kind != "positive") throw ConfigError(block.child("bounds").path(), "must be positive, local, global or none");
    const bool lower = block.has("lower"), upper = block.has("upper");
    if (!lower && !upper) return b;
    if (b.kind != Kind::Global) throw ConfigError(block.child(lower ? "lower" : "upper").path(), "needs bounds: global");
    if (lower != upper) throw ConfigError(block.path(), "give both lower and upper, or neither for those of the initial state");
    b.given = true;
    b.lower = block.get<Real>("lower");
    b.upper = block.get<Real>("upper");
    if (!(b.lower < b.upper)) throw ConfigError(block.child("lower").path(), "must be below upper");
    return b;
}

} // namespace

StepLimiter::StepLimiter(const Config& block) : path_(block.path())
{
    block.expect_keys({"default", "per_variable", "sums", "equilibrium"});
    const auto equilibrium = block.get<std::string>("equilibrium", "cap");
    if (equilibrium != "cap" && equilibrium != "none") throw ConfigError(block.path() + ".equilibrium", "must be cap or none");
    caps_sources_ = equilibrium == "cap";
    const auto variable = [](const Config& c) {
        c.expect_keys({"bounds", "lower", "upper"});
        return read_bounds(c);
    };
    if (block.has("default")) default_ = variable(block.child("default"));
    const Config each = block.child_or_empty("per_variable");
    if (!each.is_null())
        for (const auto& name : each.keys()) per_variable_.emplace_back(name, variable(each.child(name)));
    const Config sums = block.child_or_empty("sums");
    if (sums.is_null()) return;
    for (const auto& name : sums.keys()) {
        const Config sum = sums.child(name);
        sum.expect_keys({"of", "bounds", "lower", "upper"});
        for (const char* key : {"of", "bounds"})
            if (!sum.has(key)) throw ConfigError(sum.child(key).path(), "is required");
        SumBlock s{name, {}, read_bounds(sum)};
        if (s.bounds.kind == Bounds::Kind::None) throw ConfigError(sum.child("bounds").path(), "must be positive, local or global");
        const Config of = sum.child("of");
        if (of.is_map()) {
            for (const auto& member : of.keys()) s.of.emplace_back(member, of.get<Real>(member));
        } else {
            for (const auto& member : sum.get<std::vector<std::string>>("of")) s.of.emplace_back(member, 1.0);
        }
        if (s.of.size() < 2) throw ConfigError(of.path(), "needs at least two densities");
        sum_blocks_.push_back(std::move(s));
    }
}

StepLimiter::~StepLimiter() = default;

void StepLimiter::bind(const VariableSet& vars, const std::vector<std::string>& names)
{
    if (!vars.contains("h")) throw ConfigError(path_, "needs the depth 'h' (a shallow water model)");
    for (const auto& [name, b] : per_variable_)
        if (std::find(names.begin(), names.end(), name) == names.end())
            throw ConfigError(path_ + ".per_variable." + name, "the bracket carries no density '" + name + "' with h");
    ih_ = vars.index("h");
    cells_ = vars.space("h");
    try {
        limiter_ = declib::FluxLimiter::create(cells_);
        upwind_ = declib::FaceValue::create(cells_);
        minimum_ = declib::NeighbourExtremum::create(cells_, declib::Extremum::Minimum);
        maximum_ = declib::NeighbourExtremum::create(cells_, declib::Extremum::Maximum);
    } catch (const declib::Error& e) {
        throw ConfigError(path_, e.what());
    }
    faces_ = limiter_->fluxes();
    d_ = declib::ExteriorDerivative::create(faces_);
    moved_ = std::make_shared<declib::Form>(faces_->zeros());
    for (auto* f : {&h0_, &h1_, &left_}) *f = std::make_shared<declib::Form>(cells_->zeros());
    for (auto* f : {&outflow_, &scratch_}) *f = std::make_unique<declib::Form>(cells_->zeros());
    densities_.clear();
    carried_.clear();
    for (const auto& name : names) {
        carried_.emplace_back(name, vars.index(name));
        Density q;
        q.bounds = default_;
        for (const auto& [other, b] : per_variable_)
            if (other == name) q.bounds = b;
        if (q.bounds.kind == Bounds::Kind::None) continue;
        if (q.bounds.given) {
            const Unit unit = Unit::value(name) / Unit::value("h");
            q.bounds.lower = vars.context().scaled(q.bounds.lower, unit);
            q.bounds.upper = vars.context().scaled(q.bounds.upper, unit);
        }
        q.index = vars.index(name);
        q.name = name;
        q.active = name == "S";
        q.theta = std::make_shared<declib::Form>(faces_->zeros());
        q.theta->fill(1);
        densities_.push_back(std::move(q));
    }
    bind_sums(vars);
}

void StepLimiter::bind_sums(const VariableSet& vars)
{
    sums_.clear();
    std::vector<bool> taken(densities_.size(), false);
    for (const auto& block : sum_blocks_) {
        const std::string path = path_ + ".sums." + block.name;
        if (vars.contains(block.name)) throw ConfigError(path, "has the name of a variable");
        Sum s;
        s.name = block.name;
        s.bounds = block.bounds;
        const Unit unit = Unit::value(block.of.front().first) / Unit::value("h");
        for (const auto& [name, weight] : block.of) {
            const auto q = std::find_if(densities_.begin(), densities_.end(), [&n = name](const Density& d) { return d.name == n; });
            if (q == densities_.end()) throw ConfigError(path + ".of", "'" + name + "' is not a density that the limiter bounds");
            // The held sides of a density with a force can differ from those of the others, and then the donor-celled sum has no bounds.
            if (q->active) throw ConfigError(path + ".of", "'" + name + "' cannot be part of a sum");
            const auto k = static_cast<std::size_t>(q - densities_.begin());
            if (taken[k]) throw ConfigError(path + ".of", "'" + name + "' is in a sum already");
            if (weight == 0) throw ConfigError(path + ".of." + name, "must not be 0");
            if (vars.context().scaled(1, Unit::value(name) / Unit::value("h")) != vars.context().scaled(1, unit))
                throw ConfigError(path + ".of", "'" + name + "' has another unit than '" + block.of.front().first + "'");
            taken[k] = true;
            s.members.emplace_back(k, weight);
        }
        if (s.bounds.given) {
            s.bounds.lower = vars.context().scaled(s.bounds.lower, unit);
            s.bounds.upper = vars.context().scaled(s.bounds.upper, unit);
        }
        s.unit = unit;
        s.theta = std::make_shared<declib::Form>(faces_->zeros());
        s.theta->fill(1);
        sums_.push_back(std::move(s));
    }
}

const StepLimiter::Density* StepLimiter::find(std::size_t index) const
{
    for (const auto& q : densities_)
        if (q.index == index) return &q;
    return nullptr;
}

bool StepLimiter::keeps_positive(std::size_t index) const
{
    const Density* q = find(index);
    // The ratios of the start of the step are not negative, whatever the bounds.
    return q && (q->bounds.kind != Bounds::Kind::Global || !q->bounds.given || q->bounds.lower >= 0);
}

void StepLimiter::initialized(const State& x)
{
    for (auto& q : densities_) {
        if (q.bounds.kind != Bounds::Kind::Global || q.bounds.given) continue;
        divide(x[q.index], x[ih_], *scratch_);
        q.bounds.lower = least(*scratch_);
        q.bounds.upper = largest(*scratch_);
    }
    for (auto& s : sums_) {
        if (s.bounds.kind != Bounds::Kind::Global || s.bounds.given) continue;
        declib::Form total = cells_->zeros();
        for (const auto& [k, weight] : s.members) total.axpy(weight, x[densities_[k].index]);
        divide(total, x[ih_], *scratch_);
        s.bounds.lower = least(*scratch_);
        s.bounds.upper = largest(*scratch_);
    }
}

std::map<std::size_t, declib::Expr> StepLimiter::ratios(StageGraph& stage, const Fluxes& f,
                                                        std::map<std::size_t, declib::Expr>* through) const
{
    using Kind = Bounds::Kind;
    const declib::ScalarExpr& dt = stage.dt();
    const Real part = 1.0 / stage.substeps();
    const declib::Expr& h0 = stage.start().at(ih_);
    const declib::Expr M = f.mass, mass_side = stage.held(M, "mass flux of the sides"), Mdt = dt * M;
    declib::Expr dM = (*d_)(Mdt), leaves, enters;
    if (f.open) {
        leaves = dt * f.open.leaves, enters = dt * f.open.enters;
        dM = dM + leaves - enters;
        stage.watch(vw::max(leaves, 0.0 * leaves), left_);
    }
    const declib::Expr h1 = h0 - dM;
    stage.watch(Mdt, moved_);
    stage.watch(h0, h0_);
    stage.watch(h1, h1_);

    declib::Form ones = cells_->zeros();
    ones.fill(1);
    const declib::Expr one = declib::Expr::constant(std::move(ones), "1");
    // a / b, and a where b is 0, as a is then.
    const auto quotient = [](const declib::Expr& a, const declib::Expr& b) { return vw::divide(a, b + vw::step(-vw::abs(b))); };
    // The unlimited ratio is the quotient of the fluxes, and where the mass flux is small, continuously, the
    // quotient for a unit flux.
    const declib::Expr MM = vw::multiply(M, M);
    const declib::ScalarExpr e2 = (small_flux * small_flux) * declib::max_of(MM) + no_flux;
    const auto extended = [](const declib::Expr& c, Real sign) { return c + (sign * slack) * vw::abs(c); };

    // What a density with the smallest and largest ratios cmin and cmax (of `local`) has to stay between, and a trace of one
    // that is not negative: c_min h_1 and c_max h_1.
    struct Range {
        declib::Expr lower, upper, trace;
    };
    const auto range = [&](const Bounds& bounds, const declib::Expr& a0, const declib::Expr& low, const declib::Expr& cmin,
                           const declib::Expr& cmax) {
        Range r;
        r.trace = vw::plus(reserve * (vw::abs(a0) + vw::abs(low)), floor_content);
        if (bounds.kind == Kind::Positive) {
            r.lower = r.trace;
            return r;
        }
        if (bounds.kind == Kind::Global) {
            r.lower = (bounds.lower - slack * std::abs(bounds.lower)) * h1;
            r.upper = (bounds.upper + slack * std::abs(bounds.upper)) * h1;
        } else {
            r.lower = vw::multiply(extended(cmin, -1), h1);
            r.upper = vw::multiply(extended(cmax, 1), h1);
        }
        const declib::Expr positive = vw::step(declib::min_of(a0) * one); // 1 if no cell is negative, else 0
        r.trace = vw::multiply(positive, r.trace);
        r.lower = vw::multiply(positive, vw::max(r.lower, r.trace)) + vw::multiply(vw::plus(-positive, 1.0), r.lower);
        return r;
    };
    // The smallest and largest of the ratios among the neighbours over the substeps.
    const auto widen = [&](const declib::Expr& c, declib::Expr& cmin, declib::Expr& cmax) {
        const declib::Expr low = (*minimum_)({c}), up = (*maximum_)({c});
        cmin = cmin ? vw::min(cmin, low) : low;
        cmax = cmax ? vw::max(cmax, up) : up;
    };

    struct Carried {
        std::vector<declib::Expr> c; // the ratios at the start of each substep
        std::vector<declib::Expr> beside; // the ratios of what enters through open faces, else those of the cell
        declib::Expr low, up, W;     // after the donor-cell step, the donor's ratio, and what the limiter lets the bracket add to it
    };
    std::vector<Carried> carried;
    for (std::size_t k = 0; k < densities_.size(); ++k) {
        const Density& q = densities_[k];
        const declib::Expr& a0 = stage.start().at(q.index);
        declib::Form unit = faces_->zeros();
        unit.fill(1);
        const declib::Expr high = vw::divide(e2 * quotient(f.units.at(k), f.unit) + vw::multiply(f.flux.at(k), M),
                                             MM + e2 * declib::Expr::constant(std::move(unit), "1"));

        // The ratio of the donor cell, or its mean over the substeps, and the ratios that bound the result.
        const declib::Expr& sides = q.active ? mass_side : M;
        declib::Expr cmin, cmax, a = a0, h = h0, brought, own;
        if (f.open) brought = dt * f.open.carried.at(q.index);
        Carried m;
        for (int l = 0; l < stage.substeps(); ++l) {
            m.c.push_back(vw::divide(a, h));
            if (q.bounds.kind == Kind::Local) widen(m.c.back(), cmin, cmax);
            if (f.open) {
                const declib::Expr some = vw::plus(-vw::step(-enters), 1.0); // 1 where mass enters
                m.beside.push_back(vw::multiply(some, quotient(brought, enters)) + vw::multiply(vw::plus(-some, 1.0), m.c.back()));
                if (cmin) cmin = vw::min(cmin, m.beside.back()), cmax = vw::max(cmax, m.beside.back());
                own = own ? own + part * m.c.back() : part * m.c.back();
            }
            const declib::Expr side = (*upwind_)({m.c.back(), sides});
            m.up = m.up ? m.up + part * side : part * side;
            if (l + 1 == stage.substeps()) break;
            a = a - part * (*d_)(vw::multiply(side, Mdt));
            if (f.open) a = a + part * (brought - vw::multiply(m.c.back(), leaves));
            h = h - part * dM;
        }
        m.low = a0 - (*d_)(vw::multiply(m.up, Mdt));
        if (f.open) m.low = m.low + brought - vw::multiply(own, leaves);
        const Range r = range(q.bounds, a0, m.low, cmin, cmax);
        stage.withhold(q.index, r.trace);
        const bool member = std::any_of(sums_.begin(), sums_.end(), [k](const Sum& s) {
            return std::any_of(s.members.begin(), s.members.end(), [k](const auto& e) { return e.first == k; });
        });
        if (f.open) {
            declib::Expr rate = f.open.carried.at(q.index) - vw::multiply(own, f.open.leaves);
            if (!member) {
                // What leaves with a ratio other than the cell's, no more than its bounds leave after the donor-cell step.
                const declib::Expr at_faces = vw::plus(-vw::multiply(vw::step(leaves), vw::step(-leaves)), 1.0);
                declib::Expr more = f.open.left.at(q.index) - vw::multiply(own, f.open.leaves);
                more = vw::min(more, (1.0 / dt) * (m.low - r.lower));
                if (r.upper) more = vw::max(more, (1.0 / dt) * (m.low - r.upper));
                more = vw::multiply(at_faces, more);
                m.low = m.low - dt * more;
                rate = rate - more;
            }
            if (through) (*through)[q.index] = rate;
        }

        const declib::Expr A = high - m.up, flux = vw::multiply(A, Mdt);
        const declib::Expr theta = stage.decreasing(faces_, "limiter of " + q.name, [&](const declib::Expr& most) {
            return limiter_->factors(m.low, r.lower, r.upper, flux, most).frozen();
        });
        stage.watch(theta, q.theta);
        m.W = vw::multiply(theta, A);
        carried.push_back(std::move(m));
    }

    for (const auto& s : sums_) {
        const auto total = [&s](const auto& of) {
            declib::Expr sum;
            for (const auto& [k, weight] : s.members) {
                const declib::Expr part_k = weight * of(k);
                sum = sum ? sum + part_k : part_k;
            }
            return sum;
        };
        declib::Expr cmin, cmax;
        for (std::size_t l = 0; l < static_cast<std::size_t>(stage.substeps()) && s.bounds.kind == Kind::Local; ++l) {
            widen(total([&](std::size_t k) { return carried[k].c[l]; }), cmin, cmax);
            if (!f.open) continue;
            const declib::Expr beside = total([&](std::size_t k) { return carried[k].beside[l]; });
            cmin = vw::min(cmin, beside), cmax = vw::max(cmax, beside);
        }
        const declib::Expr start = total([&](std::size_t k) { return stage.start().at(densities_[k].index); }),
                           low = total([&](std::size_t k) { return carried[k].low; }), A = total([&](std::size_t k) { return carried[k].W; });
        const Range r = range(s.bounds, start, low, cmin, cmax);
        const declib::Expr theta = stage.decreasing(faces_, "limiter of " + s.name, [&](const declib::Expr& most) {
            return limiter_->factors(low, r.lower, r.upper, vw::multiply(A, Mdt), most).frozen();
        });
        stage.watch(theta, s.theta);
        // What the sum has too much comes from the members that move with it, by what each moves. A common factor for all
        // would take the whole flux of members that cancel in the sum.
        const declib::Expr excess = vw::multiply(vw::plus(-theta, 1.0), vw::abs(A));
        std::vector<declib::Expr> with;
        declib::Expr P;
        for (const auto& [k, weight] : s.members) {
            const declib::Expr W = weight * carried[k].W, same = vw::plus(-vw::step(-vw::multiply(vw::sign(A), W)), 1.0);
            with.push_back(vw::multiply(same, carried[k].W));
            P = P ? P + vw::abs(weight * with.back()) : vw::abs(weight * with.back());
        }
        for (std::size_t j = 0; j < s.members.size(); ++j) {
            declib::Expr& W = carried[s.members[j].first].W;
            W = W - vw::multiply(quotient(with[j], P), excess);
        }
    }

    std::map<std::size_t, declib::Expr> out;
    for (std::size_t k = 0; k < densities_.size(); ++k) out[densities_[k].index] = carried[k].up + carried[k].W;
    return out;
}

int StepLimiter::substeps_needed() const
{
    // The mass moves in a straight line from h_0 to h_1, so no cell holds less than the smaller of the two.
    if (!(least(*h1_) > 0)) {
        std::ostringstream msg;
        msg << path_ << ": a sweep of the step takes the last of h out of a cell (h / h_0 down to ";
        divide(*h1_, *h0_, *scratch_);
        msg << least(*scratch_) << "); reduce the time step";
        throw Error(msg.str());
    }
    limiter_->outflow(*moved_, *outflow_);
    outflow_->axpy(1, *left_);
    divide(*outflow_, *h0_, *scratch_);
    outflow_number_ = largest(*scratch_);
    if (!(outflow_number_ > 1)) return 1;
    check(VecPointwiseMin(scratch_->global_vec(), h0_->global_vec(), h1_->global_vec()));
    divide(*outflow_, *scratch_, *scratch_);
    const Real needed = std::ceil(largest(*scratch_));
    if (needed > max_substeps) {
        std::ostringstream msg;
        msg << path_ << ": the step moves " << needed << " times the mass of a cell; reduce the time step";
        throw Error(msg.str());
    }
    return static_cast<int>(needed);
}

void StepLimiter::statistics(const State& x, StatsRow& row) const
{
    row.add("max_outflow_number", outflow_number_, Unit::one());
    const auto mean = [&row](const std::string& name, const declib::Form& theta) {
        PetscScalar sum = 0;
        check(VecSum(theta.global_vec(), &sum));
        row.add("mean_limiter_theta_" + name, PetscRealPart(sum) / static_cast<Real>(theta.space().global_size()), Unit::one());
    };
    for (const auto& q : densities_) mean(q.name, *q.theta);
    for (const auto& s : sums_) mean(s.name, *s.theta);
    const auto extremes = [&](const std::string& name, const Unit& unit, const std::function<declib::Expr(const StateExprs&)>& ratio) {
        row.add("min_ratio_" + name, stats_(x, "min ratio " + name, [&](const StateExprs& v) { return declib::min_of(ratio(v)); }), unit);
        row.add("max_ratio_" + name, stats_(x, "max ratio " + name, [&](const StateExprs& v) { return declib::max_of(ratio(v)); }), unit);
    };
    for (const auto& [name, index] : carried_) {
        extremes(name, Unit::value(name) / Unit::value("h"),
                 [this, i = index](const StateExprs& v) { return vw::divide(v.at(i), v.at(ih_)); });
    }
    for (const auto& s : sums_)
        extremes(s.name, s.unit, [&](const StateExprs& v) {
            declib::Expr sum;
            for (const auto& [k, weight] : s.members) {
                const declib::Expr a = weight * v.at(densities_[k].index);
                sum = sum ? sum + a : a;
            }
            return vw::divide(sum, v.at(ih_));
        });
}

} // namespace gemina
