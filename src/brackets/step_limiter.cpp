#include "gemina/brackets/step_limiter.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <tuple>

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

void copy(const declib::Form& from, declib::Form& to) { check(VecCopy(from.global_vec(), to.global_vec())); }
void multiply(const declib::Form& a, const declib::Form& b, declib::Form& out)
{
    check(VecPointwiseMult(out.global_vec(), a.global_vec(), b.global_vec()));
}
/// a / b, and 0 where b is 0.
void divide(const declib::Form& a, const declib::Form& b, declib::Form& out)
{
    check(VecPointwiseDivide(out.global_vec(), a.global_vec(), b.global_vec()));
}

StepLimiter::Bounds read_bounds(const Config& block)
{
    StepLimiter::Bounds b;
    block.expect_keys({"bounds", "lower", "upper"});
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

struct StepLimiter::Work {
    declib::Form h0, h1, dM, out, h, a, c, low, lower, upper, cmin, cmax, scratch; // cells
    declib::Form Mdt, cup, up, high, den, A, face;                                  // faces
    Work(const declib::SpacePtr& C, const declib::SpacePtr& F)
        : h0(C->zeros()), h1(C->zeros()), dM(C->zeros()), out(C->zeros()), h(C->zeros()), a(C->zeros()), c(C->zeros()),
          low(C->zeros()), lower(C->zeros()), upper(C->zeros()), cmin(C->zeros()), cmax(C->zeros()), scratch(C->zeros()),
          Mdt(F->zeros()), cup(F->zeros()), up(F->zeros()), high(F->zeros()), den(F->zeros()), A(F->zeros()), face(F->zeros())
    {
    }
};

StepLimiter::StepLimiter(const Config& block) : path_(block.path())
{
    block.expect_keys({"default", "per_variable", "equilibrium"});
    const auto equilibrium = block.get<std::string>("equilibrium", "cap");
    if (equilibrium != "cap" && equilibrium != "none") throw ConfigError(block.path() + ".equilibrium", "must be cap or none");
    caps_sources_ = equilibrium == "cap";
    if (block.has("default")) default_ = read_bounds(block.child("default"));
    const Config each = block.child_or_empty("per_variable");
    if (each.is_null()) return;
    for (const auto& name : each.keys()) per_variable_.emplace_back(name, read_bounds(each.child(name)));
}

StepLimiter::~StepLimiter() = default;

void StepLimiter::bind(const VariableSet& vars, const std::vector<std::string>& names, const declib::SpacePtr& side)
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
    side_ = std::make_shared<declib::Form>(side->zeros());
    mass_side_ = std::make_unique<declib::Form>(faces_->zeros());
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
        q.sigma = std::make_shared<declib::Form>(faces_->zeros());
        q.theta = std::make_unique<declib::Form>(faces_->zeros());
        q.trace = std::make_unique<declib::Form>(cells_->zeros());
        q.a0 = std::make_unique<declib::Form>(cells_->zeros());
        q.c0 = std::make_unique<declib::Form>(cells_->zeros());
        densities_.push_back(std::move(q));
    }
    w_ = std::make_unique<Work>(cells_, faces_);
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

declib::Expr StepLimiter::free(const declib::SpacePtr& space) const
{
    for (const auto& [V, f] : free_)
        if (V->same_type_as(*space)) return declib::Expr::parameter(std::shared_ptr<const declib::Form>(f), "outside a step");
    auto f = std::make_shared<declib::Form>(space->zeros());
    f->fill(in_step() ? 0 : 1);
    free_.emplace_back(space, f);
    return declib::Expr::parameter(std::shared_ptr<const declib::Form>(f), "outside a step");
}

declib::Expr StepLimiter::ratio(const Density& q) const
{
    return declib::Expr::parameter(std::shared_ptr<const declib::Form>(q.sigma), "limited ratio of " + q.name);
}

declib::Expr StepLimiter::side(const declib::Expr& u) const
{
    return vw::multiply(free(side_->space_ptr()), u) +
           declib::Expr::parameter(std::shared_ptr<const declib::Form>(side_), "upwind side");
}

void StepLimiter::initialized(const State& x)
{
    for (auto& q : densities_) {
        if (q.bounds.kind != Bounds::Kind::Global || q.bounds.given) continue;
        divide(x[q.index], x[ih_], w_->c);
        q.bounds.lower = least(w_->c);
        q.bounds.upper = largest(w_->c);
    }
}

void StepLimiter::step_sweep(int sweep, Real dt, const State& x0) const
{
    if (sweep < 0) {
        if (sweep_ < 0) return;
        for (auto& [V, f] : free_) f->fill(1);
        for (auto& q : densities_) q.sigma->fill(0);
        side_->fill(0);
        sweep_ = -1;
        return;
    }
    sweep_ = sweep;
    dt_ = dt;
    if (sweep > 0) return;
    for (auto& [V, f] : free_) f->fill(0);
    copy(x0[ih_], w_->h0);
    for (auto& q : densities_) {
        copy(x0[q.index], *q.a0);
        divide(*q.a0, w_->h0, *q.c0);
    }
    substeps_ = 1;
}

void StepLimiter::follow(const declib::Form& u) const
{
    if (sweep_ < settle_sweep) copy(u, *side_);
}

void StepLimiter::bounds_of(const Density& q, const declib::Form& c, bool widen) const
{
    using Kind = Bounds::Kind;
    Work& w = *w_;
    if (q.bounds.kind == Kind::Global && !widen) {
        w.cmin.fill(q.bounds.lower);
        w.cmax.fill(q.bounds.upper);
    }
    if (q.bounds.kind != Kind::Local) return;
    const auto take = [&](const declib::StencilOperator& extremum, declib::Form& into, auto combine) {
        extremum.apply({&c}, widen ? w.scratch : into);
        if (widen) check(combine(into.global_vec(), into.global_vec(), w.scratch.global_vec()));
    };
    take(*minimum_, w.cmin, VecPointwiseMin);
    take(*maximum_, w.cmax, VecPointwiseMax);
}

void StepLimiter::limit(const declib::ComposedOperator& G, const State& Y, const declib::Form& u,
                        std::vector<declib::Form>& fluxes) const
{
    std::vector<const declib::Form*> in;
    for (std::size_t i = 0; i < Y.size(); ++i) in.push_back(&Y[i]);
    in.push_back(&u);
    std::vector<declib::Form*> out;
    for (auto& f : fluxes) out.push_back(&f);
    G.apply(in, out);
    const std::span<const declib::Form> all(fluxes);
    const std::size_t n = densities_.size();
    limit(all[0], all[n + 1], all.subspan(1, n), all.subspan(n + 2, n));
}

void StepLimiter::limit(const declib::Form& M, const declib::Form& unit, std::span<const declib::Form> fluxes,
                        std::span<const declib::Form> units) const
{
    Work& w = *w_;
    if (sweep_ < settle_sweep) copy(M, *mass_side_);
    w.Mdt.fill(0).axpy(dt_, M);

    // The outflow number, and the donor-cell substeps that keep it below 1 in each: the mass moves in a straight
    // line from h0 to h1, so no cell holds less than the smaller of the two.
    d_->apply(w.Mdt, w.dM);
    copy(w.h0, w.h1);
    w.h1.axpy(-1, w.dM);
    if (!(least(w.h1) > 0)) {
        std::ostringstream msg;
        msg << path_ << ": a sweep of the step takes the last of h out of a cell (h / h_0 down to ";
        divide(w.h1, w.h0, w.scratch);
        msg << least(w.scratch) << "); reduce the time step";
        throw Error(msg.str());
    }
    limiter_->outflow(w.Mdt, w.out);
    divide(w.out, w.h0, w.scratch);
    outflow_number_ = largest(w.scratch);
    if (outflow_number_ > 1) {
        check(VecPointwiseMin(w.scratch.global_vec(), w.h0.global_vec(), w.h1.global_vec()));
        divide(w.out, w.scratch, w.scratch);
        const Real needed = std::ceil(largest(w.scratch));
        if (needed > max_substeps) {
            std::ostringstream msg;
            msg << path_ << ": the step moves " << needed << " times the mass of a cell; reduce the time step";
            throw Error(msg.str());
        }
        substeps_ = std::max(substeps_, static_cast<int>(needed));
    }

    // The unlimited ratio is the quotient of the fluxes, and where the mass flux is small, continuously, the
    // quotient for a unit flux.
    PetscReal scale = 0;
    check(VecNorm(M.global_vec(), NORM_INFINITY, &scale));
    const Real e2 = scale > 0 ? small_flux * small_flux * scale * scale : 1;
    multiply(M, M, w.den);
    check(VecShift(w.den.global_vec(), e2));

    for (std::size_t k = 0; k < densities_.size(); ++k) {
        Density& q = densities_[k];
        divide(units[k], unit, w.high);
        multiply(fluxes[k], M, w.face);
        w.high.scale(e2);
        w.high.axpy(1, w.face);
        divide(w.high, w.den, w.high);

        // The ratio of the donor cell, or its mean over the substeps, and the ratios that bound the result.
        const declib::Form& sides = q.active ? *mass_side_ : M;
        w.cup.fill(0);
        copy(*q.a0, w.a);
        copy(*q.c0, w.c);
        copy(w.h0, w.h);
        for (int l = 0; l < substeps_; ++l) {
            bounds_of(q, w.c, l > 0);
            upwind_->apply({&w.c, &sides}, w.up);
            w.cup.axpy(1.0 / substeps_, w.up);
            if (l + 1 == substeps_) break;
            multiply(w.up, w.Mdt, w.face);
            d_->apply(w.face, w.scratch);
            w.a.axpy(-1.0 / substeps_, w.scratch);
            w.h.axpy(-1.0 / substeps_, w.dM);
            divide(w.a, w.h, w.c);
        }
        multiply(w.cup, w.Mdt, w.face);
        d_->apply(w.face, w.low);
        w.low.scale(-1);
        w.low.axpy(1, *q.a0);

        // c_min h_1 and c_max h_1, and a trace of a density that is not negative.
        const bool positive = q.bounds.kind == Bounds::Kind::Positive;
        if (!positive) {
            for (const auto& [c, bound, sign] : {std::tuple{&w.cmin, &w.lower, -1.0}, std::tuple{&w.cmax, &w.upper, 1.0}}) {
                copy(*c, w.scratch);
                check(VecAbs(w.scratch.global_vec()));
                c->axpy(sign * slack, w.scratch);
                multiply(*c, w.h1, *bound);
            }
        }
        if (positive || least(*q.a0) >= 0) {
            q.trace->fill(floor_content);
            for (const declib::Form* content : {static_cast<const declib::Form*>(q.a0.get()), static_cast<const declib::Form*>(&w.low)}) {
                copy(*content, w.scratch);
                check(VecAbs(w.scratch.global_vec()));
                q.trace->axpy(reserve, w.scratch);
            }
            if (positive) copy(*q.trace, w.lower);
            else check(VecPointwiseMax(w.lower.global_vec(), w.lower.global_vec(), q.trace->global_vec()));
        } else {
            q.trace->fill(0);
        }
        copy(w.high, w.A);
        w.A.axpy(-1, w.cup);
        multiply(w.A, w.Mdt, w.face);
        if (sweep_ < settle_sweep) q.theta->fill(1);
        limiter_->factors(w.low, &w.lower, positive ? nullptr : &w.upper, w.face, *q.theta);
        multiply(*q.theta, w.A, *q.sigma);
        q.sigma->axpy(1, w.cup);
        PetscScalar sum = 0;
        check(VecSum(q.theta->global_vec(), &sum));
        q.mean_theta = PetscRealPart(sum) / static_cast<Real>(q.theta->space().global_size());
    }
}

void StepLimiter::withhold(State& budget) const
{
    for (const auto& q : densities_) budget[q.index].axpy(-1, *q.trace);
}

void StepLimiter::statistics(const State& x, StatsRow& row) const
{
    row.add("max_outflow_number", outflow_number_, Unit::one());
    for (const auto& q : densities_) row.add("mean_limiter_theta_" + q.name, q.mean_theta, Unit::one());
    for (const auto& [name, index] : carried_) {
        const Unit unit = Unit::value(name) / Unit::value("h");
        const auto ratio = [this, i = index](const StateExprs& v) { return vw::divide(v.at(i), v.at(ih_)); };
        row.add("min_ratio_" + name, stats_(x, "min ratio " + name, [&](const StateExprs& v) { return declib::min_of(ratio(v)); }),
                unit);
        row.add("max_ratio_" + name, stats_(x, "max ratio " + name, [&](const StateExprs& v) { return declib::max_of(ratio(v)); }),
                unit);
    }
}

} // namespace gemina
