#include "gemina/time/butcher_rk.hpp"

#include <algorithm>
#include <petscvec.h>

#include "gemina/core/errors.hpp"
#include "gemina/functionals/thermodynamics.hpp"
#include "gemina/system/metriplectic.hpp"

namespace gemina {

namespace {

/// y = x (same space).
void assign(State& y, const State& x) { VecCopy(x.global_vec(), y.global_vec()); }

/// y += a x.
void axpy(State& y, Real a, const State& x) { VecAXPY(y.global_vec(), a, x.global_vec()); }

} // namespace

ButcherRK::ButcherRK(Tableau tableau) : tableau_(std::move(tableau)) {}

ButcherRK::ButcherRK(Tableau tableau, Options options) : tableau_(std::move(tableau)), opt_(options) {}

ButcherRK::Options butcher_rk_options(const Config& block)
{
    ButcherRK::Options o;
    if (block.is_null()) return o;
    const auto coords = block.get<std::string>("coordinates", "state");
    if (coords == "energy") o.energy_coordinates = true;
    else if (coords != "state")
        throw ConfigError(block.child("coordinates").path(), "unknown coordinates '" + coords + "' (known: state, energy)");
    const auto floor = block.get<std::string>("entropy_floor", "none");
    if (floor == "local") o.floor = ButcherRK::Floor::Local;
    else if (floor == "global") o.floor = ButcherRK::Floor::Global;
    else if (floor != "none")
        throw ConfigError(block.child("entropy_floor").path(),
                          "unknown entropy floor '" + floor + "' (known: none, local, global)");
    if (o.floor != ButcherRK::Floor::None && !o.energy_coordinates)
        throw ConfigError(block.child("entropy_floor").path(), "needs coordinates: energy");
    return o;
}

namespace {

const EnergyCoordinates* energy_coordinates_of(const System& system)
{
    const auto target = metriplectic_target(system);
    if (!target.system) return nullptr;
    return dynamic_cast<const EnergyCoordinates*>(&target.system->hamiltonian());
}

} // namespace

void ButcherRK::check(const System& system, const std::string& path) const
{
    if (opt_.energy_coordinates && !energy_coordinates_of(system))
        throw ConfigError(path, "coordinates: energy needs a fluid Hamiltonian with energy coordinates (compressible-euler)");
}

void ButcherRK::statistics(StatsRow& row) const
{
    if (!opt_.energy_coordinates) return;
    row.add("entropy_floor_cells", static_cast<Real>(floored_));
    row.add("entropy_floor_energy", floor_energy_);
}

Real ButcherRK::recover(State& y, const std::vector<const std::vector<Real>*>& bounds)
{
    if (opt_.floor == Floor::None) {
        coords_->from_energy(y, nullptr);
        return 0;
    }
    floor_ = *bounds.front();
    for (std::size_t j = 1; j < bounds.size(); ++j)
        for (std::size_t c = 0; c < floor_.size(); ++c) floor_[c] = std::min(floor_[c], (*bounds[j])[c]);
    const auto [n, added] = coords_->from_energy(y, &floor_);
    Real loc[2] = {static_cast<Real>(n), added}, glob[2];
    MPI_Allreduce(loc, glob, 2, MPIU_REAL, MPI_SUM, comm_);
    floored_ += static_cast<std::size_t>(glob[0]);
    return glob[1];
}

void ButcherRK::step_energy_shu_osher(const System& system, State& x, Real t, Real dt)
{
    // u^(i) = sum_k alpha_ik u^(k) + dt beta_ik F(u^(k)), formed in energy coordinates; each term
    // with alpha_ik > 0 is a forward Euler step of u^(k), so the floor bound of u^(i) is the
    // smallest bound of those u^(k).
    const auto& so = *tableau_.shu_osher;
    const int s = tableau_.stages;
    std::vector<Real> added(static_cast<std::size_t>(s + 1), 0);
    assign(u_[0], x);
    for (int i = 1; i <= s; ++i) {
        system.rhs(t + tableau_.c[i - 1] * dt, u_[i - 1], k_[i - 1]);
        coords_->energy_rate(u_[i - 1], k_[i - 1]);
        assign(e_[i - 1], u_[i - 1]);
        coords_->to_energy(e_[i - 1]);
        if (opt_.floor != Floor::None)
            coords_->specific_entropy_bound(u_[i - 1], opt_.floor == Floor::Local, bound_[i - 1]);
        VecZeroEntries(u_[i].global_vec());
        std::vector<const std::vector<Real>*> bounds;
        for (int k = 0; k < i; ++k) {
            if (so.alpha[i - 1][k] != 0) {
                axpy(u_[i], so.alpha[i - 1][k], e_[k]);
                bounds.push_back(&bound_[k]);
            }
            if (so.beta[i - 1][k] != 0) axpy(u_[i], dt * so.beta[i - 1][k], k_[k]);
        }
        if (bounds.empty()) bounds.push_back(&bound_[0]);
        added[i] = recover(u_[i], bounds);
    }
    assign(x, u_[s]);
    // The energy a floor adds to u^(i) reaches x with the weight w_i of u^(i) in the alpha
    // combinations (the beta terms carry tendencies whose energy rates sum to zero).
    std::vector<Real> w(static_cast<std::size_t>(s + 1), 0);
    w[s] = 1;
    for (int k = s - 1; k >= 1; --k)
        for (int i = k + 1; i <= s; ++i) w[k] += w[i] * so.alpha[i - 1][k];
    for (int i = 1; i <= s; ++i) floor_energy_ += w[i] * added[i];
}

void ButcherRK::step_energy_butcher(const System& system, State& x, Real t, Real dt)
{
    const int s = tableau_.stages;
    assign(e_[0], x);
    coords_->to_energy(e_[0]);
    if (opt_.floor != Floor::None) coords_->specific_entropy_bound(x, opt_.floor == Floor::Local, bound_[0]);
    const std::vector<const std::vector<Real>*> bounds{&bound_[0]};
    for (int i = 0; i < s; ++i) {
        assign(*y_, e_[0]);
        for (int j = 0; j < i; ++j)
            if (tableau_.A[i][j] != 0) axpy(*y_, dt * tableau_.A[i][j], k_[j]);
        recover(*y_, bounds); // a stage floor changes the tendencies, not the energy of x
        system.rhs(t + tableau_.c[i] * dt, *y_, k_[i]);
        coords_->energy_rate(*y_, k_[i]);
    }
    assign(x, e_[0]);
    for (int i = 0; i < s; ++i)
        if (tableau_.b[i] != 0) axpy(x, dt * tableau_.b[i], k_[i]);
    floor_energy_ += recover(x, bounds);
}

void ButcherRK::allocate(const State& x)
{
    if (!k_.empty() && k_[0].space().same_type_as(x.space())) return;
    k_.clear();
    u_.clear();
    const int s = tableau_.stages;
    for (int i = 0; i < s; ++i) k_.push_back(x.space_ptr()->zeros());
    if (tableau_.shu_osher)
        for (int i = 0; i <= s; ++i) u_.push_back(x.space_ptr()->zeros());
    y_ = std::make_unique<State>(x.space_ptr()->zeros());
    e_.clear();
    if (opt_.energy_coordinates) {
        for (int i = 0; i <= s; ++i) e_.push_back(x.space_ptr()->zeros());
        bound_.assign(static_cast<std::size_t>(s + 1), {});
        PetscObjectGetComm(reinterpret_cast<PetscObject>(x.global_vec()), &comm_);
    }
}

void ButcherRK::step(const System& system, State& x, Real t, Real dt)
{
    allocate(x);
    if (opt_.energy_coordinates) {
        coords_ = energy_coordinates_of(system);
        if (!coords_) throw Error("ButcherRK: energy coordinates need a fluid Hamiltonian (compressible-euler)");
        floored_ = 0;
        if (tableau_.shu_osher) step_energy_shu_osher(system, x, t, dt);
        else step_energy_butcher(system, x, t, dt);
        return;
    }
    if (tableau_.shu_osher) step_shu_osher(system, x, t, dt);
    else step_butcher(system, x, t, dt);
}

void ButcherRK::step_butcher(const System& system, State& x, Real t, Real dt)
{
    const int s = tableau_.stages;
    for (int i = 0; i < s; ++i) {
        assign(*y_, x);
        for (int j = 0; j < i; ++j)
            if (tableau_.A[i][j] != 0) axpy(*y_, dt * tableau_.A[i][j], k_[j]);
        system.rhs(t + tableau_.c[i] * dt, *y_, k_[i]);
    }
    for (int i = 0; i < s; ++i)
        if (tableau_.b[i] != 0) axpy(x, dt * tableau_.b[i], k_[i]);
}

void ButcherRK::step_shu_osher(const System& system, State& x, Real t, Real dt)
{
    const auto& so = *tableau_.shu_osher;
    const int s = tableau_.stages;
    assign(u_[0], x);
    for (int i = 1; i <= s; ++i) {
        // F(u^(i-1)) is needed from here on; earlier ones are stored.
        system.rhs(t + tableau_.c[i - 1] * dt, u_[i - 1], k_[i - 1]);
        VecZeroEntries(u_[i].global_vec());
        for (int k = 0; k < i; ++k) {
            if (so.alpha[i - 1][k] != 0) axpy(u_[i], so.alpha[i - 1][k], u_[k]);
            if (so.beta[i - 1][k] != 0) axpy(u_[i], dt * so.beta[i - 1][k], k_[k]);
        }
    }
    assign(x, u_[s]);
}

} // namespace gemina
