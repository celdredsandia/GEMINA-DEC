#include "gemina/core/scales.hpp"

#include <cmath>

#include "gemina/core/errors.hpp"
#include "gemina/functionals/equation_of_state.hpp"

namespace gemina {

namespace {

Real positive(const Config& block, const std::string& key)
{
    const Real v = block.get<Real>(key);
    if (!(v > 0) || !std::isfinite(v)) throw ConfigError(block.child(key).path(), "must be positive");
    return v;
}

bool given(const Config& block, const char* key) { return block.has(key) && !block.child(key).is_null(); }

/// The Rossby number, when a bracket has a constant Coriolis parameter, from the rate U / L.
void add_rossby(const Config& model, Real rate, std::vector<std::pair<std::string, Real>>& summary)
{
    const Config brackets = model.child_or_empty("poisson_brackets");
    for (std::size_t i = 0; brackets.is_sequence() && i < brackets.size(); ++i) {
        const Config c = brackets.at(i).child_or_empty("coriolis");
        if (c.is_null() || !c.node().IsScalar()) continue;
        if (const Real f = std::abs(c.as<Real>()); f > 0) summary.emplace_back("rossby", rate / f);
    }
}

} // namespace

Unit Unit::one() { return Unit(std::vector<std::pair<std::string, Real>>{}); }
Unit Unit::length(Real p) { return Unit({{"length", p}}); }
Unit Unit::time() { return Unit({{"time", 1}}); }
Unit Unit::velocity() { return Unit({{"velocity", 1}}); }
Unit Unit::temperature() { return Unit({{"temperature", 1}}); }
Unit Unit::energy() { return Unit({{"energy", 1}}); }
Unit Unit::value(const std::string& name) { return Unit({{"value " + name, 1}}); }

Unit operator*(const Unit& a, const Unit& b)
{
    if (!a.known_ || !b.known_) return {};
    Unit out = a;
    out.factors_.insert(out.factors_.end(), b.factors_.begin(), b.factors_.end());
    return out;
}

Unit operator/(const Unit& a, const Unit& b)
{
    if (!a.known_ || !b.known_) return {};
    Unit out = a;
    for (const auto& [name, p] : b.factors_) out.factors_.emplace_back(name, -p);
    return out;
}

std::shared_ptr<const Scales> Scales::create(const Config& block, const Config& model, int dim)
{
    const Config hamiltonian = model.child_or_empty("hamiltonian");
    const std::string type = hamiltonian.is_map() ? hamiltonian.get<std::string>("type") : std::string();
    if (type == "compressible-euler") return euler(block, model, dim);
    if (type == "maxwell") return maxwell(block, model);
    const bool moist = type == "moist-thermal-shallow-water";
    if (moist || type == "thermal-shallow-water") return shallow_water(block, model, dim, moist);
    throw ConfigError(block.path(), "scaled variables need model.hamiltonian.type: thermal-shallow-water, "
                                    "moist-thermal-shallow-water, compressible-euler or maxwell" +
                                        (type.empty() ? std::string() : ", not '" + type + "'"));
}

std::shared_ptr<const Scales> Scales::shallow_water(const Config& block, const Config& model, int dim, bool moist)
{
    if (!block.is_map()) throw ConfigError(block.path(), "expected {length, depth, buoyancy}");
    block.expect_keys({"length", "depth", "buoyancy", "velocity", "froude", "mixing_ratio"});
    if (!moist && block.has("mixing_ratio")) throw ConfigError(block.child("mixing_ratio").path(), "is for the moist Hamiltonian");
    const Real L = positive(block, "length"), H0 = positive(block, "depth"), g0 = positive(block, "buoyancy");
    if (given(block, "velocity") && given(block, "froude")) throw ConfigError(block.path(), "give at most one of velocity and froude");
    const Real wave = std::sqrt(g0 * H0);
    auto s = std::shared_ptr<Scales>(new Scales());
    Real U = wave;
    if (given(block, "velocity")) {
        U = positive(block, "velocity");
        s->potential_factor_ = g0 * H0 / (U * U);
    } else if (given(block, "froude")) {
        const Real Fr = positive(block, "froude");
        U = Fr * wave;
        s->potential_factor_ = 1 / (Fr * Fr);
    } else {
        block.note_default("velocity", wave);
    }
    const Real T = L / U;
    s->units_ = {{"length", L},    {"time", T},          {"velocity", U},   {"energy", H0 * U * U * std::pow(L, dim)},
                 {"value h", H0},  {"value S", H0 * g0}, {"value b", H0},   {"value u", U},
                 {"value v", U},   {"value v_wall", U},  {"value m", H0 * U}};
    s->summary_ = {{"length", L}, {"depth", H0}, {"buoyancy", g0}, {"velocity", U}, {"time", T}, {"froude", U / wave}};
    if (moist) {
        // The waters over their mixing ratio at saturation.
        const Config entropy = model.child_or_empty("entropy");
        Real q0 = entropy.is_map() ? entropy.get<Real>("q0", 0.002) : 0.002;
        if (given(block, "mixing_ratio")) q0 = positive(block, "mixing_ratio");
        else block.note_default("mixing_ratio", q0);
        for (const char* q : {"Qv", "Qc", "Qr"}) s->units_.emplace_back(std::string("value ") + q, H0 * q0);
        s->summary_.emplace_back("mixing_ratio", q0);
    }
    add_rossby(model, U / L, s->summary_);
    return s;
}

std::shared_ptr<const Scales> Scales::euler(const Config& block, const Config& model, int dim)
{
    if (!block.is_map()) throw ConfigError(block.path(), "expected {length, density, pressure}");
    block.expect_keys({"length", "density", "pressure", "velocity", "mach", "temperature"});
    const Real L = positive(block, "length"), rho0 = positive(block, "density"), p0 = positive(block, "pressure");
    if (given(block, "velocity") && given(block, "mach")) throw ConfigError(block.path(), "give at most one of velocity and mach");
    const auto eos = EquationOfState::of_hamiltonian(model.child("hamiltonian"));
    // The sound speed at the density and pressure given, if the equation of state has that state.
    Real eta = 0, c2 = 0, cv = 0, pT = 0;
    const bool state = eos->entropy(rho0, p0, eta);
    if (state) eos->response(rho0, eta, c2, cv, pT);
    Real U = std::sqrt(p0 / rho0);
    if (given(block, "velocity")) {
        U = positive(block, "velocity");
    } else if (given(block, "mach")) {
        U = positive(block, "mach") * std::sqrt(c2);
        if (!(U > 0))
            throw ConfigError(block.child("mach").path(), "the " + eos->type() + " equation of state has no sound speed at the "
                                                          "density and pressure of the scales: give the velocity");
    } else {
        block.note_default("velocity", U);
    }
    Real T0 = U * U / eos->specific_heat();
    if (given(block, "temperature")) T0 = positive(block, "temperature");
    else block.note_default("temperature", T0);
    const Real T = L / U, p = rho0 * U * U;
    auto s = std::shared_ptr<Scales>(new Scales());
    s->units_ = {{"length", L}, {"time", T}, {"velocity", U}, {"temperature", T0}, {"energy", p * std::pow(L, dim)},
                 {"value rho", rho0}, {"value m", rho0 * U}, {"value u", U}, {"value p", p}, {"value s", p / T0}};
    s->summary_ = {{"length", L}, {"density", rho0}, {"pressure", p0}, {"velocity", U}, {"time", T}, {"temperature", T0},
                   {"euler", p0 / p}};
    if (c2 > 0) s->summary_.emplace_back("mach", U / std::sqrt(c2));
    add_rossby(model, U / L, s->summary_);
    return s;
}

std::shared_ptr<const Scales> Scales::maxwell(const Config& block, const Config& model)
{
    if (!block.is_map()) throw ConfigError(block.path(), "expected {length}");
    block.expect_keys({"length", "permittivity", "permeability", "electric_field", "velocity", "temperature"});
    const Config hamiltonian = model.child("hamiltonian");
    // The medium's own number, when it is uniform.
    const auto coefficient = [&](const char* key, const char* of) {
        if (given(block, key)) return positive(block, key);
        if (hamiltonian.has(of) && hamiltonian.child(of).is_map())
            throw ConfigError(block.path() + "." + key, std::string("is required where model.hamiltonian.") + of + " is a profile");
        const Real v = hamiltonian.has(of) ? positive(hamiltonian, of) : 1;
        block.note_default(key, v);
        return v;
    };
    const auto optional = [&block](const char* key, Real fallback) {
        if (given(block, key)) return positive(block, key);
        block.note_default(key, fallback);
        return fallback;
    };
    const Real L = positive(block, "length"), eps0 = coefficient("permittivity", "epsilon"), mu0 = coefficient("permeability", "mu");
    const Real E0 = optional("electric_field", 1), light = 1 / std::sqrt(eps0 * mu0), U = optional("velocity", light);
    const bool thermal = hamiltonian.has("internal_energy");
    if (!thermal && given(block, "temperature"))
        throw ConfigError(block.child("temperature").path(), "is for a Hamiltonian with internal_energy");
    const Real T0 = thermal ? optional("temperature", hamiltonian.child("internal_energy").get<Real>("reference_temperature", 1)) : 1;
    // B_t = -dE and D_t = dH keep their form with B over E0 / U and H over D0 U.
    const Real T = L / U, D0 = eps0 * E0, u = D0 * E0;
    auto s = std::shared_ptr<Scales>(new Scales());
    s->units_ = {{"length", L}, {"time", T}, {"velocity", U}, {"temperature", T0}, {"energy", u * L * L * L},
                 {"value D", D0}, {"value B", E0 / U}, {"value E", E0}, {"value H", D0 * U}, {"value phi", E0 * L},
                 {"value T", T0}, {"value s", u / T0},
                 {"value Q_J", D0}, {"value W_J", u * L}, {"value Q_w", u}}; // W_J and Q_w hold an energy per dof of a 2- and a 3-form
    s->summary_ = {{"length", L}, {"permittivity", eps0}, {"permeability", mu0}, {"electric_field", E0}, {"velocity", U}, {"time", T}};
    if (thermal) s->summary_.emplace_back("temperature", T0);
    s->summary_.emplace_back("beta", light / U);
    return s;
}

Real Scales::named(const std::string& name) const
{
    for (const auto& [k, v] : units_)
        if (k == name) return v;
    return 1; // a tracer
}

Real Scales::size(const Unit& unit) const
{
    if (!unit.known()) throw Error("scales: a quantity without a unit");
    Real s = 1;
    for (const auto& [name, p] : unit.factors()) {
        const Real v = named(name);
        if (p == 1) s *= v;
        else if (p == -1) s /= v;
        else s *= std::pow(v, p);
    }
    return s;
}

std::vector<std::pair<std::string, Real>> Scales::summary() const { return summary_; }

} // namespace gemina
