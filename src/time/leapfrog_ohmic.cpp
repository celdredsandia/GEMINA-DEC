#include "gemina/time/leapfrog_ohmic.hpp"

#include <algorithm>
#include <petscvec.h>

#include "gemina/brackets/born_infeld.hpp"
#include "gemina/brackets/dissipative_em.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/metriplectic.hpp"

namespace gemina {

namespace {

/// The partitioned model behind @p system with dissipative-em as its only metric bracket, with open faces, or both; or why there is none.
struct Target {
    const MetriplecticSystem* system = nullptr;
    std::vector<bool> terms;
    const DissipativeEM* bracket = nullptr; // null without a conductor
    const AbsorbingBoundary* open = nullptr; // null without open faces
    std::size_t iD = 0, iB = 0, gD = 0, gB = 0; // the variables and their groups
    bool magnetic = false; // the losses are those of B, so that D takes the half steps
    bool forced = false;
    std::string obstacle;
};

Target conductor(const System& system)
{
    Target c;
    auto of = metriplectic_target(system);
    c.obstacle = "leapfrog-ohmic advances the maxwell model with its metric bracket dissipative-em: put both in one group, with "
                 "terms: [model, dissipative-em]; without a metric bracket it needs open boundaries";
    if (!of.system || !of.terms.at(0) || !of.system->brackets_partitioned()) return c;
    const auto brackets = of.system->metric_brackets(of.terms);
    if (const auto* fields = dynamic_cast<const BornInfeldBracket*>(of.system->poisson_brackets().front().get())) c.open = fields->open_faces();
    if (brackets.size() > 1 || (brackets.empty() && !c.open)) return c;
    if (!brackets.empty()) {
        c.bracket = dynamic_cast<const DissipativeEM*>(brackets[0]);
        if (!c.bracket) return c;
    }
    c.system = of.system;
    c.terms = std::move(of.terms);
    c.forced = !of.brackets_only;
    if (c.forced && !c.system->forcings_staggered(c.terms)) {
        c.obstacle = "leapfrog-ohmic takes forcings that depend on the time alone; put the others in a split group of their own";
        return c;
    }
    const auto& vars = c.system->variables();
    c.iD = vars.index("D");
    c.iB = vars.index("B");
    const auto& first = c.system->group(0);
    c.gD = std::find(first.begin(), first.end(), c.iD) != first.end() ? 0 : 1;
    c.gB = 1 - c.gD;
    c.magnetic = c.bracket && c.bracket->relaxes_polarization();
    c.obstacle.clear();
    return c;
}

} // namespace

LeapfrogOhmic::LeapfrogOhmic(const Config& block)
{
    block.expect_keys({"conduction"});
    const auto how = block.get<std::string>("conduction", "midpoint");
    if (how != "midpoint" && how != "exact") throw ConfigError(block.child("conduction").path(), "must be midpoint or exact");
    how_ = how == "exact" ? Conduction::Exact : Conduction::Midpoint;
}

void LeapfrogOhmic::check(const System& system, const std::string& path) const
{
    const Target c = conductor(system);
    if (!c.obstacle.empty()) throw ConfigError(path, c.obstacle);
    const std::string why = c.bracket ? c.bracket->step_obstacle(how_, c.open != nullptr)
                                      : ElectricStep::obstacle(dynamic_cast<const MaxwellHamiltonian&>(c.system->hamiltonian()), how_, true, true);
    if (!why.empty()) throw ConfigError(path, "leapfrog-ohmic: " + why);
}

void LeapfrogOhmic::step(const System& system, State& x, Real t, Real dt)
{
    const Target c = conductor(system);
    if (!c.obstacle.empty()) throw Error(c.obstacle);
    const auto& sys = *c.system;
    if (!fB_ || !fB_->space().same_type_as(x.space())) {
        fB_ = std::make_unique<State>(x.space_ptr()->zeros());
        fD_ = std::make_unique<State>(x.space_ptr()->zeros());
        valid_ = false;
    }
    if (c.magnetic) {
        // Half steps of D, with the forcings at the middle of each, around the step of B.
        const auto kick = [&](Real start, bool known) {
            if (!known) sys.group_tendency(c.gD, x, *fD_);
            const State before = x.copy();
            x[c.iD].axpy(dt / 2, (*fD_)[c.iD]);
            if (c.forced) sys.forcing_substep(c.gD, start + dt / 4, dt / 2, before, x, c.terms);
        };
        kick(t, valid_ && key_.matches_state(system, x));
        sys.group_tendency(c.gB, x, *fB_);
        c.bracket->advance_magnetic(x, (*fB_)[c.iB], dt);
        kick(t + dt / 2, false);
        valid_ = true; // D does not enter its own tendency
        key_.record(system, x, t + dt, dt);
        return;
    }
    if (!valid_ || !key_.matches_state(system, x)) sys.group_tendency(c.gB, x, *fB_);
    x[c.iB].axpy(dt / 2, (*fB_)[c.iB]);

    sys.group_tendency(c.gD, x, *fD_);
    declib::Form& a = (*fD_)[c.iD];
    const Real middle = t + dt / 2;
    if (c.open && c.open->incoming()) {
        sys.update_inflow(middle);
        a.axpy(1, *c.open->incoming());
    }
    const auto solve = [&] {
        if (c.bracket) c.bracket->advance_electric(x, &a, dt, how_, c.open);
        else radiate(c.system->variables().context(), dynamic_cast<const MaxwellHamiltonian&>(sys.hamiltonian()), *c.open, a, dt, x[c.iD]);
    };
    if (!c.forced) {
        solve();
    } else {
        // The forcings join the source; then their accumulators follow, from a D that lacks only their part.
        State r = x.space_ptr()->zeros();
        const State before = x.copy();
        sys.forcing_derivative(middle, 0, r, c.terms);
        a.axpy(1, r[c.iD]);
        solve();
        const declib::Form D = x[c.iD].copy();
        x[c.iD].axpy(-dt, r[c.iD]);
        sys.forcing_substep(c.gD, middle, dt, before, x, c.terms);
        if (VecCopy(D.global_vec(), x[c.iD].global_vec())) throw Error("leapfrog-ohmic: PETSc error");
    }

    sys.group_tendency(c.gB, x, *fB_);
    x[c.iB].axpy(dt / 2, (*fB_)[c.iB]);
    valid_ = true; // B does not enter its own tendency
    key_.record(system, x, t + dt, dt);
}

void LeapfrogOhmic::radiate(const DecContext& ctx, const MaxwellHamiltonian& H, const AbsorbingBoundary& open, const declib::Form& a, Real dt, declib::Form& D)
{
    using declib::Expr;
    if (!field_ || field_->open() != &open) {
        field_ = std::make_unique<ElectricStep>(ctx, H, how_, std::nullopt, &open);
        graph_.reset();
    }
    if (field_->prepare(dt) || !graph_) {
        std::vector<Expr> args{Expr::argument(D.space_ptr(), "D"), Expr::argument(D.space_ptr(), "h a")};
        const Expr next = field_->expressions(args[0], args[1], args).D;
        graph_ = declib::ComposedOperator::create({next}, args, "step of D with open boundaries");
    }
    declib::Form impulse = a.copy(), out = D.copy();
    impulse.scale(dt);
    std::vector<const declib::Form*> in{&D, &impulse};
    field_->append(in);
    graph_->apply(in, {&out});
    if (VecCopy(out.global_vec(), D.global_vec())) throw Error("leapfrog-ohmic: PETSc error");
}

void LeapfrogOhmic::state_statistics(const System& system, const State& x, Real, Real dt, StatsRow& row) const
{
    const Target c = conductor(system);
    if (!c.obstacle.empty() || c.forced || how_ != Conduction::Midpoint) return;
    // <B^(n+1/2), B^(n-1/2)> = <B, B> - dt^2/4 <B', B'>, or the same for D where it takes the half steps.
    State f = x.space_ptr()->zeros();
    c.system->group_tendency(c.magnetic ? c.gD : c.gB, x, f);
    Gradient dH = c.system->variables().make_gradient();
    c.system->energy_gradient(f, dH);
    State only = x.space_ptr()->zeros();
    const std::size_t i = c.magnetic ? c.iD : c.iB;
    only[i].axpy(1, f[i]);
    row.add("shadow_energy", c.system->energy(x) - dt * dt / 8 * c.system->pair(only, dH), Unit::energy());
}

void register_leapfrog_ohmic()
{
    IntegratorRegistry::instance().add(
        "leapfrog-ohmic", [](const Config& block) { return std::make_unique<LeapfrogOhmic>(block); },
        "Störmer-Verlet for maxwell with the losses of dissipative-em solved in the step of the field, for coefficients of any size; "
        "key conduction (midpoint | exact); stable for omega dt < 2");
}

} // namespace gemina
