#include "gemina/core/scales.hpp"

#include <cmath>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

Real positive(const Config& block, const std::string& key)
{
    const Real v = block.get<Real>(key);
    if (!(v > 0) || !std::isfinite(v)) throw ConfigError(block.child(key).path(), "must be positive");
    return v;
}

} // namespace

Unit Unit::one() { return Unit(std::vector<std::pair<std::string, Real>>{}); }
Unit Unit::length(Real p) { return Unit({{"length", p}}); }
Unit Unit::time() { return Unit({{"time", 1}}); }
Unit Unit::velocity() { return Unit({{"velocity", 1}}); }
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
    const bool moist = type == "moist-thermal-shallow-water";
    if (!moist && type != "thermal-shallow-water")
        throw ConfigError(block.path(), "scaled variables need model.hamiltonian.type: thermal-shallow-water or "
                                        "moist-thermal-shallow-water" +
                                            (type.empty() ? std::string() : ", not '" + type + "'"));
    if (!block.is_map()) throw ConfigError(block.path(), "expected {length, depth, buoyancy}");
    block.expect_keys({"length", "depth", "buoyancy", "velocity", "froude", "mixing_ratio"});
    if (!moist && block.has("mixing_ratio")) throw ConfigError(block.child("mixing_ratio").path(), "is for the moist Hamiltonian");
    const Real L = positive(block, "length"), H0 = positive(block, "depth"), g0 = positive(block, "buoyancy");
    const auto given = [&block](const char* key) { return block.has(key) && !block.child(key).is_null(); };
    if (given("velocity") && given("froude")) throw ConfigError(block.path(), "give at most one of velocity and froude");
    const Real wave = std::sqrt(g0 * H0);
    auto s = std::shared_ptr<Scales>(new Scales());
    Real U = wave;
    if (given("velocity")) {
        U = positive(block, "velocity");
        s->potential_factor_ = g0 * H0 / (U * U);
    } else if (given("froude")) {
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
        if (given("mixing_ratio")) q0 = positive(block, "mixing_ratio");
        else block.note_default("mixing_ratio", q0);
        for (const char* q : {"Qv", "Qc", "Qr"}) s->units_.emplace_back(std::string("value ") + q, H0 * q0);
        s->summary_.emplace_back("mixing_ratio", q0);
    }
    // The Rossby number, when a bracket has a constant Coriolis parameter.
    const Config brackets = model.child_or_empty("poisson_brackets");
    for (std::size_t i = 0; brackets.is_sequence() && i < brackets.size(); ++i) {
        const Config c = brackets.at(i).child_or_empty("coriolis");
        if (c.is_null() || !c.node().IsScalar()) continue;
        if (const Real f = std::abs(c.as<Real>()); f > 0) s->summary_.emplace_back("rossby", U / (f * L));
    }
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
