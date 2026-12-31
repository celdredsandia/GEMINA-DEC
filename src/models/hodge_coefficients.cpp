#include "gemina/models/hodge_coefficients.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <random>

#include <declib/io/checkpoint.hpp>

#include "gemina/core/errors.hpp"
#include "gemina/discrete/hodge_measures.hpp"
#include "gemina/ic/layered_spectrum.hpp"

namespace gemina {

namespace {

bool same(Real a, Real b) { return std::abs(a - b) <= 1e-10 * std::max<Real>(1, std::max(std::abs(a), std::abs(b))); }

bool tensor_name(const std::string& name) noexcept
{
    return name == "conductivity" || name == "permittivity" || name == "permeability";
}

const std::vector<std::string>& all_names()
{
    static const std::vector<std::string> names{"conductivity", "density", "gauge", "permeability", "permittivity"};
    return names;
}

class ConstantField final : public ScalarField {
public:
    explicit ConstantField(Real v) : v_(v) {}
    Real operator()(std::span<const Real>) const override { return v_; }
    std::optional<ScalarJet> jet(std::span<const Real>) const override { return ScalarJet::constant(v_); }
    bool constant() const override { return true; }

private:
    Real v_;
};

// Row-major index of the entry (a, b) in the upper triangle by rows.
std::size_t triangle_index(int n, int a, int b)
{
    if (a > b) std::swap(a, b);
    return static_cast<std::size_t>(a * n - a * (a - 1) / 2 + b - a);
}

// The inverse of a symmetric n x n matrix (row-major, n = 2 or 3) by cofactors, with derivatives.
std::vector<ScalarJet> inverse(int n, const std::vector<ScalarJet>& a)
{
    const auto at = [&](int i, int j) -> const ScalarJet& { return a[static_cast<std::size_t>(i * n + j)]; };
    const ScalarJet minus = ScalarJet::constant(-1);
    std::vector<ScalarJet> c(a.size());
    ScalarJet det;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            ScalarJet& m = c[static_cast<std::size_t>(i * n + j)];
            if (n == 2) {
                m = i == j ? at(1 - i, 1 - j) : minus * at(i, j);
            } else {
                // Cyclic indices carry the sign.
                const int i1 = (i + 1) % 3, i2 = (i + 2) % 3, j1 = (j + 1) % 3, j2 = (j + 2) % 3;
                m = at(i1, j1) * at(i2, j2) + minus * at(i1, j2) * at(i2, j1);
            }
            if (i == 0) det = det + at(0, j) * m;
        }
    const ScalarJet r = reciprocal(det);
    for (ScalarJet& m : c) m = r * m;
    return c;
}

std::vector<std::string> names_of(HodgePhysics p)
{
    if (p == HodgePhysics::Diffusion) return {"conductivity", "density", "gauge"};
    if (p == HodgePhysics::Electromagnetics) return {"gauge", "permeability", "permittivity"};
    return {};
}

} // namespace

std::string to_string(HodgePhysics p)
{
    switch (p) {
    case HodgePhysics::None: return "none";
    case HodgePhysics::Diffusion: return "diffusion";
    case HodgePhysics::Electromagnetics: return "electromagnetics";
    }
    return "?";
}

HodgeSlotTable hodge_physical_slots(HodgePhysics physics, int n, int ks)
{
    using FK = declib::FieldKind;
    // A tensor reading only where the slot degree is 1 or n-1 (in n >= 2); in 1D a tensor has one component.
    auto rd = [n](int d, FK kind) -> std::optional<FK> {
        if (n == 1 || d == 1 || d == n - 1) return kind;
        return std::nullopt;
    };
    HodgeSlotTable t;
    if (physics == HodgePhysics::Diffusion) {
        if (ks == 0) {
            t.mass = HodgeSlot{"density", 1, std::nullopt};
            t.upper = HodgeSlot{"conductivity", 1, rd(1, FK::OneForm)}; // gradient
        } else if (ks == n) {
            t.lower = HodgeSlot{"conductivity", -1, rd(n - 1, FK::NMinusOneForm)}; // flux
            t.mass = HodgeSlot{"density", -1, std::nullopt};
        } else if (ks == n - 1) {
            t.lower = HodgeSlot{"gauge", 1, std::nullopt};
            t.mass = HodgeSlot{"conductivity", -1, rd(n - 1, FK::NMinusOneForm)}; // flux
            t.upper = HodgeSlot{"density", -1, std::nullopt};
        } else {
            throw Error("diffusion has no proxy for straight " + std::to_string(ks) + "-forms in " + std::to_string(n) +
                        "D; use electromagnetics");
        }
    } else if (physics == HodgePhysics::Electromagnetics) {
        if (ks == 1) {
            t.lower = HodgeSlot{"gauge", 1, std::nullopt};
            t.mass = HodgeSlot{"permittivity", 1, rd(1, FK::OneForm)}; // E
            if (n >= 2) t.upper = HodgeSlot{"permeability", -1, n == 3 ? rd(2, FK::NMinusOneForm) : std::nullopt}; // B
        } else if (ks == 2 && n == 3) {
            t.lower = HodgeSlot{"gauge", 1, std::nullopt};
            t.mass = HodgeSlot{"permeability", -1, rd(2, FK::NMinusOneForm)}; // B
        } else if (ks == 0) {
            t.upper = HodgeSlot{"permittivity", 1, rd(1, FK::OneForm)}; // E = -grad phi
        } else if (ks == n) {
            t.lower = HodgeSlot{"permittivity", -1, rd(n - 1, FK::NMinusOneForm)}; // D
        }
    }
    return t;
}

std::vector<std::string> hodge_allowed_names(HodgePhysics physics, int n, int k, declib::Orientation o)
{
    const int ks = o == declib::Orientation::Straight ? k : n - k;
    const HodgeSlotTable t = hodge_physical_slots(physics, n, ks);
    std::vector<std::string> out;
    for (const auto* s : {&t.lower, &t.mass, &t.upper})
        if (*s) out.push_back((*s)->name);
    return out;
}

// ---------------------------------------------------------------- coefficients

bool HodgeCoefficient::smooth() const
{
    if (checkpoint()) return false;
    for (const auto& f : fields)
        if (!f->jet(std::vector<Real>(3, 0.0))) return false;
    return true;
}

bool HodgeCoefficient::constant() const
{
    if (checkpoint()) return false;
    for (const auto& f : fields)
        if (!f->constant()) return false;
    return true;
}

bool HodgeCoefficient::couples_axes(int n) const
{
    if (n < 2 || components() != n * (n + 1) / 2) return false;
    for (int a = 0; a < n; ++a)
        for (int b = a + 1; b < n; ++b) {
            const ScalarField& f = *fields[triangle_index(n, a, b)];
            if (!f.constant() || f(std::vector<Real>(3, 0.0)) != 0) return true;
        }
    return false;
}

bool HodgeCoefficients::smooth() const
{
    for (const auto& [name, c] : by_name)
        if (!c.smooth()) return false;
    return true;
}

HodgeCoefficients HodgeCoefficients::read(const Config& block, const DecContext& ctx)
{
    HodgeCoefficients cs;
    if (block.is_null()) return cs;
    cs.path = block.path();
    if (!block.is_map()) throw ConfigError(block.path(), "expected a map {physics, average, <names>}");
    std::vector<std::string> keys{"physics", "average", "sampling", "allow_misaligned"};
    keys.insert(keys.end(), all_names().begin(), all_names().end());
    block.expect_keys(keys);
    const auto physics = block.get<std::string>("physics", "none");
    if (physics == "diffusion") cs.physics = HodgePhysics::Diffusion;
    else if (physics == "electromagnetics") cs.physics = HodgePhysics::Electromagnetics;
    else if (physics != "none")
        throw ConfigError(block.child("physics").path(), "must be diffusion, electromagnetics or none");
    if (block.has("average")) {
        try {
            cs.average = declib::coefficient_average_from_string(block.get<std::string>("average"));
        } catch (const std::exception&) {
            throw ConfigError(block.child("average").path(), "must be point, arithmetic, harmonic or layered");
        }
    }
    const auto sampling = block.get<std::string>("sampling", "cells");
    if (sampling != "cells" && sampling != "points")
        throw ConfigError(block.child("sampling").path(), "must be cells or points");
    const bool misaligned = block.get<bool>("allow_misaligned", false);
    const int n = ctx.dim();
    const auto allowed = names_of(cs.physics);
    for (const auto& name : all_names()) {
        if (!block.has(name)) continue;
        const Config c = block.child(name);
        if (std::find(allowed.begin(), allowed.end(), name) == allowed.end())
            throw ConfigError(c.path(), "'" + name + "' is not a coefficient of physics " + to_string(cs.physics) +
                                            (allowed.empty() ? " (set coefficients.physics)" : ""));
        HodgeCoefficient h;
        h.name = name;
        h.path = c.path();
        h.cells = sampling == "cells";
        auto one = [&](const Config& v, bool positive = true) -> std::shared_ptr<const ScalarField> {
            if (v.is_map()) {
                auto f = make_scalar_field(v, ctx);
                if (f->piecewise_constant() && !misaligned) {
                    // Interfaces on primal grid planes, where the layered average is exact.
                    const auto planes = f->interfaces();
                    for (int a = 0; a < n && a < static_cast<int>(planes.size()); ++a)
                        for (Real x : planes[static_cast<std::size_t>(a)]) {
                            const auto grid = ctx.vertex_planes(a);
                            const bool on_plane = std::any_of(grid.begin(), grid.end(), [&](Real v) {
                                return std::abs(x - v) <= 1e-9 * std::max(ctx.lengths()[static_cast<std::size_t>(a)], std::abs(x));
                            });
                            const auto type = ctx.geometry().type;
                            const bool bent = type == MeshGeometry::Type::Wavy || type == MeshGeometry::Type::Sheared ||
                                              type == MeshGeometry::Type::Rough;
                            if (bent || !on_plane)
                                throw ConfigError(v.path(), "the interface " + std::to_string(x) + " along axis " +
                                                                std::to_string(a) +
                                                                " is not on a grid plane (set "
                                                                "coefficients.allow_misaligned to accept it)");
                        }
                }
                return f;
            }
            const Real value = v.as<Real>();
            if (positive && !(value > 0)) throw ConfigError(v.path(), "must be positive");
            return std::make_shared<ConstantField>(value);
        };
        if (c.is_map() && c.has("checkpoint")) {
            c.expect_keys({"checkpoint", "dataset"});
            h.file = c.get<std::string>("checkpoint");
            h.dataset = c.get<std::string>("dataset");
        } else if (c.is_sequence()) {
            if (!tensor_name(name))
                throw ConfigError(c.path(), "'" + name + "' is a scalar; only conductivity, permittivity and "
                                                         "permeability may be tensors");
            const int size = static_cast<int>(c.size()), full = n * (n + 1) / 2;
            if (size != n && size != full)
                throw ConfigError(c.path(), "a diagonal tensor needs " + std::to_string(n) + " entries, one per axis" +
                                                (n > 1 ? ", and a symmetric one " + std::to_string(full) +
                                                             ", its upper triangle by rows"
                                                       : std::string()));
            if (size == n) {
                for (std::size_t i = 0; i < c.size(); ++i) h.fields.push_back(one(c.at(i)));
            } else {
                for (int a = 0; a < n; ++a)
                    for (int b = a; b < n; ++b) h.fields.push_back(one(c.at(triangle_index(n, a, b)), a == b));
                if (h.constant()) {
                    std::vector<Real> K;
                    for (int a = 0; a < n; ++a)
                        for (int b = 0; b < n; ++b) K.push_back((*h.fields[triangle_index(n, a, b)])(std::vector<Real>(3, 0.0)));
                    if (!(symmetric_eigen(n, K).first.front() > 0)) throw ConfigError(c.path(), "must be positive definite");
                }
            }
        } else {
            h.fields.push_back(one(c));
        }
        cs.by_name[name] = std::move(h);
    }
    return cs;
}

declib::MaterialPtr coefficient_material(const HodgeCoefficient& c, const DecContext& ctx,
                                         const declib::MaterialOptions& options)
{
    const auto& G = ctx.manifold().geometry_ptr();
    if (c.checkpoint()) {
        auto file = declib::CheckpointFile::open(ctx.comm(), c.file, declib::FileMode::Read);
        auto m = declib::Material::from_checkpoint(G, *file, c.dataset, options);
        file->close();
        return m;
    }
    if (c.components() == 1 && c.constant()) return declib::Material::constant(G, (*c.fields[0])(std::vector<Real>(3, 0.0)));
    bool cells = c.cells;
    for (const auto& f : c.fields) cells = cells && (f->piecewise_constant() || f->constant());
    const auto fields = c.fields;
    auto f = [fields](std::span<const Real> x, std::span<Real> v) {
        for (std::size_t i = 0; i < fields.size(); ++i) v[i] = (*fields[i])(x);
    };
    return cells ? declib::Material::from_cells(G, f, c.components(), options)
                 : declib::Material::from_function(G, f, c.components(), options);
}

// ---------------------------------------------------------------- weights

HodgeWeights HodgeWeights::build(const HodgeCoefficients& cs, int n, const declib::FormType& problem_type,
                                 const declib::FormType& solved)
{
    HodgeWeights W;
    if (cs.empty()) return W;
    W.n_ = n;
    W.average_ = cs.average;
    const int ks = problem_type.orientation == declib::Orientation::Straight ? problem_type.degree
                                                                               : n - problem_type.degree;
    HodgeSlotTable t;
    try {
        t = hodge_physical_slots(cs.physics, n, ks);
    } catch (const Error& e) {
        throw ConfigError(cs.path + ".physics", e.what());
    }
    std::map<int, HodgeSlot> slots; // straight slots by straight degree
    if (t.lower) slots[ks - 1] = *t.lower;
    if (t.mass) slots[ks] = *t.mass;
    if (t.upper) slots[ks + 1] = *t.upper;
    for (const auto& [name, c] : cs.by_name) {
        bool found = false;
        for (const auto& [d, s] : slots)
            if (s.name == name) {
                found = true;
                if (c.components() > 1 && !s.reading)
                    throw ConfigError(c.path, "must be a scalar here (it weights " + std::to_string(d) + "-forms in " +
                                                  std::to_string(n) + "D)");
            }
        if (!found) {
            std::string allowed;
            for (const auto& [d, s] : slots) allowed += (allowed.empty() ? "" : ", ") + s.name;
            throw ConfigError(c.path, "does not enter this " + to_string(cs.physics) + " problem of straight " +
                                          std::to_string(ks) + "-forms" +
                                          (allowed.empty() ? std::string(" (no coefficient does)")
                                                           : " (allowed: " + allowed + ")"));
        }
    }
    const bool straight = solved.orientation == declib::Orientation::Straight;
    for (int d = solved.degree - 1; d <= solved.degree + 1; ++d) {
        if (d < 0 || d > n) continue;
        const int sd = straight ? d : n - d;
        const auto it = slots.find(sd);
        if (it == slots.end()) continue;
        const auto c = cs.by_name.find(it->second.name);
        if (c == cs.by_name.end()) continue;
        Entry e;
        e.coef = c->second;
        e.power = straight ? it->second.power : -it->second.power;
        e.straight_power = it->second.power;
        e.complement = !straight;
        e.reading = it->second.reading.value_or(declib::FieldKind::OneForm);
        W.entries_[static_cast<std::size_t>(d)] = std::move(e);
        W.active_ = true;
    }
    return W;
}

bool HodgeWeights::has(int j) const noexcept { return j >= 0 && j < 4 && entries_[static_cast<std::size_t>(j)].has_value(); }

const std::string& HodgeWeights::name(int j) const noexcept
{
    static const std::string none;
    return has(j) ? entries_[static_cast<std::size_t>(j)]->coef.name : none;
}

bool HodgeWeights::constant(int j) const { return !has(j) || entries_[static_cast<std::size_t>(j)]->coef.constant(); }

bool HodgeWeights::scalar_constant() const
{
    for (const auto& e : entries_)
        if (e && (e->coef.components() != 1 || !e->coef.constant())) return false;
    return true;
}

bool HodgeWeights::smooth() const
{
    for (const auto& e : entries_)
        if (e && !e->coef.smooth()) return false;
    return true;
}

Real HodgeWeights::constant_value(int j) const
{
    if (!has(j)) return 1;
    const Entry& e = *entries_[static_cast<std::size_t>(j)];
    if (e.coef.components() != 1 || !e.coef.constant())
        throw Error("HodgeWeights::constant_value: w_" + std::to_string(j) + " is not a scalar constant");
    const Real v = (*e.coef.fields[0])(std::vector<Real>(3, 0.0));
    return e.power > 0 ? v : 1 / v;
}

ScalarJet HodgeWeights::factor(int j, unsigned mask, const Real* x) const
{
    if (!has(j)) return ScalarJet::constant(1);
    const Entry& e = *entries_[static_cast<std::size_t>(j)];
    const unsigned all = (1u << n_) - 1u;
    if (full_tensor(j)) throw Error("HodgeWeights::factor: a full tensor couples the components (matrix())");
    const unsigned A = e.complement ? (all & ~mask) : mask;
    std::size_t comp = 0;
    if (e.coef.components() > 1) {
        const unsigned m = e.reading == declib::FieldKind::OneForm ? A : (all & ~A);
        if (std::popcount(m) != 1) throw Error("HodgeWeights::factor: a tensor on a component with no axis");
        comp = static_cast<std::size_t>(std::countr_zero(m));
    }
    const auto c = e.coef.fields.at(comp)->jet(std::span<const Real>(x, static_cast<std::size_t>(n_)));
    if (!c) throw Error("hodge-laplacian: coefficient '" + e.coef.name + "' has no derivatives (not constant or sine)");
    return e.power > 0 ? *c : reciprocal(*c);
}

bool HodgeWeights::full_tensor(int j) const
{
    return has(j) && n_ > 1 && entries_[static_cast<std::size_t>(j)]->coef.components() == n_ * (n_ + 1) / 2;
}

std::vector<ScalarJet> HodgeWeights::matrix_of(const Entry& e, int j, const std::vector<ScalarJet>& fields) const
{
    const auto masks = basis_masks(n_, j);
    const std::size_t m = masks.size(), un = static_cast<std::size_t>(n_);
    std::vector<ScalarJet> out(m * m);
    if (fields.size() == 1) {
        for (std::size_t i = 0; i < m; ++i) out[i * m + i] = e.power > 0 ? fields[0] : reciprocal(fields[0]);
        return out;
    }
    std::vector<ScalarJet> K(un * un);
    if (fields.size() == un) {
        for (std::size_t a = 0; a < un; ++a) K[a * un + a] = e.power > 0 ? fields[a] : reciprocal(fields[a]);
    } else {
        for (int a = 0; a < n_; ++a)
            for (int b = 0; b < n_; ++b)
                K[static_cast<std::size_t>(a) * un + static_cast<std::size_t>(b)] = fields[triangle_index(n_, a, b)];
        if (e.power < 0) K = inverse(n_, K);
    }
    // The axis of the proxy of each basis form, and the sign that the Hodge star gives it.
    const unsigned all = (1u << n_) - 1u;
    std::vector<std::size_t> axis(m);
    std::vector<int> sign(m, 1);
    for (std::size_t i = 0; i < m; ++i) {
        unsigned A = masks[i];
        const auto star = [&] {
            sign[i] *= star_sign(n_, A);
            A = all & ~A;
        };
        if (e.complement) star();
        if (e.reading == declib::FieldKind::NMinusOneForm) star();
        if (std::popcount(A) != 1) throw Error("HodgeWeights: a tensor on a component with no axis");
        axis[i] = static_cast<std::size_t>(std::countr_zero(A));
    }
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t l = 0; l < m; ++l) out[i * m + l] = ScalarJet::constant(sign[i] * sign[l]) * K[axis[i] * un + axis[l]];
    return out;
}

std::vector<ScalarJet> HodgeWeights::matrix(int j, const Real* x) const
{
    if (!has(j)) return matrix_of(Entry{}, j, {ScalarJet::constant(1)});
    const Entry& e = *entries_[static_cast<std::size_t>(j)];
    std::vector<ScalarJet> f;
    for (const auto& field : e.coef.fields) {
        const auto c = field->jet(std::span<const Real>(x, static_cast<std::size_t>(n_)));
        if (!c) throw Error("hodge-laplacian: coefficient '" + e.coef.name + "' has no derivatives (not constant or sine)");
        f.push_back(*c);
    }
    return matrix_of(e, j, f);
}

std::vector<Real> HodgeWeights::values(int j, const Real* x) const
{
    std::vector<ScalarJet> f{ScalarJet::constant(1)};
    Entry unit;
    const Entry& e = has(j) ? *entries_[static_cast<std::size_t>(j)] : unit;
    if (has(j)) {
        f.clear();
        for (const auto& field : e.coef.fields)
            f.push_back(ScalarJet::constant((*field)(std::span<const Real>(x, static_cast<std::size_t>(n_)))));
    }
    std::vector<Real> out;
    for (const ScalarJet& v : matrix_of(e, j, f)) out.push_back(v.v);
    return out;
}

std::vector<Real> HodgeWeights::exact_spectrum(const BoxDomain& box, int degree, int count) const
{
    // The one axis along which the weights jump.
    int axis = -1;
    bool diagonal = true;
    for (int j = std::max(0, degree - 1); j <= std::min(n_, degree + 1); ++j) {
        if (!has(j)) continue;
        const HodgeCoefficient& c = entries_[static_cast<std::size_t>(j)]->coef;
        if (c.checkpoint()) return {};
        diagonal = diagonal && !c.couples_axes(n_);
        for (const auto& f : c.fields) {
            if (f->constant()) continue;
            const auto planes = f->interfaces();
            int jumps = 0;
            for (std::size_t a = 0; a < planes.size(); ++a) {
                if (planes[a].empty()) continue;
                ++jumps;
                if (axis >= 0 && axis != static_cast<int>(a)) return {};
                axis = static_cast<int>(a);
            }
            if (jumps != 1) return {}; // a smooth profile, or one with interfaces of another shape
        }
    }
    std::vector<Real> origin = box.origin;
    origin.resize(3, 0);
    if (!diagonal) {
        const bool periodic = std::all_of(box.boundary.begin(), box.boundary.end(), [](const AxisBoundary& b) { return b.periodic(); });
        if (axis >= 0 || !periodic) return {};
        return plane_wave_spectrum(box, degree, count, [&](int j) { return values(j, origin.data()); });
    }
    if (axis < 0) {
        // Constant diagonal tensors separate along every axis whose two others are alike.
        for (int a = n_ - 1; a >= 0; --a) {
            const auto out = layered_spectrum(box, degree, count, a, {box.lengths[static_cast<std::size_t>(a)]},
                                              [&](int j, unsigned mask, std::size_t) {
                                                  const auto i = static_cast<std::size_t>(component_index(n_, mask));
                                                  return values(j, origin.data())[i * static_cast<std::size_t>(binomial(n_, j)) + i];
                                              });
            if (!out.empty()) return out;
        }
        return {};
    }
    const auto ua = static_cast<std::size_t>(axis);
    const Real low = box.origin[ua], L = box.lengths[ua];
    const bool periodic = box.boundary[ua].periodic();
    std::vector<Real> cuts{0, L};
    for (const auto& e : entries_) {
        if (!e) continue;
        for (const auto& f : e->coef.fields) {
            const auto planes = f->interfaces();
            if (planes.size() <= ua) continue;
            for (const Real z : planes[ua]) {
                const Real d = periodic ? z - low - L * std::floor((z - low) / L) : z - low;
                if (d > 0 && d < L) cuts.push_back(d);
            }
        }
    }
    std::sort(cuts.begin(), cuts.end());
    std::vector<Real> heights;
    std::vector<std::array<std::vector<Real>, 4>> w;
    for (std::size_t i = 0; i + 1 < cuts.size(); ++i) {
        if (cuts[i + 1] - cuts[i] <= 1e-12 * L) continue; // the same interface of two weights
        heights.push_back(cuts[i + 1] - cuts[i]);
        std::vector<Real> x = origin;
        x[ua] = low + (cuts[i] + cuts[i + 1]) / 2;
        w.emplace_back();
        for (int j = std::max(0, degree - 1); j <= std::min(n_, degree + 1); ++j) w.back()[static_cast<std::size_t>(j)] = values(j, x.data());
    }
    return layered_spectrum(box, degree, count, axis, heights, [&](int j, unsigned mask, std::size_t layer) {
        const auto i = static_cast<std::size_t>(component_index(n_, mask));
        return w[layer][static_cast<std::size_t>(j)][i * static_cast<std::size_t>(binomial(n_, j)) + i];
    });
}

declib::MaterialSet HodgeWeights::materials(const DecContext& ctx) const
{
    declib::MaterialSet out;
    if (!active_) return out;
    for (int j = 0; j < 4; ++j) {
        if (!has(j)) continue;
        const Entry& e = *entries_[static_cast<std::size_t>(j)];
        declib::Material::Options opt;
        opt.average = average_;
        opt.reading = e.reading;
        // A coefficient that enters through its reciprocal maps the twisted intensity to the straight flux:
        // layered averages in series along the twisted member.
        opt.series = e.straight_power > 0 ? declib::MaterialSeries::Straight : declib::MaterialSeries::Twisted;
        const declib::MaterialPtr m = coefficient_material(e.coef, ctx, opt);
        out.set(j, e.power > 0 ? m : m->reciprocal());
    }
    return out;
}

// ---------------------------------------------------------------- weighted manufactured forms

namespace {

// Per-component jets of a form of degree k.
struct FormJet {
    int n = 0;
    int k = 0;
    std::vector<ScalarJet> c;
};

ScalarJet trig_jet(const TrigTerm& t, int n, const Real* y)
{
    ScalarJet j;
    j.v = t(n, y);
    for (int b = 0; b < n; ++b) {
        const TrigTerm tb = t.derivative(b);
        j.g[static_cast<std::size_t>(b)] = tb(n, y);
        for (int c = 0; c < n; ++c) j.H[static_cast<std::size_t>(b)][static_cast<std::size_t>(c)] = tb.derivative(c)(n, y);
    }
    return j;
}

FormJet jet_of(const ManufacturedForm& u, const Real* x)
{
    const int n = u.dimension();
    std::array<Real, 3> y{};
    for (int j = 0; j < n; ++j) y[static_cast<std::size_t>(j)] = x[j] - u.origin()[static_cast<std::size_t>(j)];
    FormJet f{n, u.degree(), std::vector<ScalarJet>(static_cast<std::size_t>(binomial(n, u.degree())))};
    for (std::size_t i = 0; i < f.c.size(); ++i)
        for (const auto& t : u.terms(static_cast<int>(i))) f.c[i] = f.c[i] + trig_jet(t, n, y.data());
    return f;
}

// Multiply by the weight of degree f.k (or its inverse).
FormJet scale(const HodgeWeights& W, const FormJet& f, const Real* x, bool divide)
{
    FormJet r = f;
    if (W.full_tensor(f.k)) {
        const std::size_t m = f.c.size();
        std::vector<ScalarJet> w = W.matrix(f.k, x);
        if (divide) w = inverse(f.n, w);
        for (std::size_t i = 0; i < m; ++i) {
            r.c[i] = ScalarJet{};
            for (std::size_t l = 0; l < m; ++l) r.c[i] = r.c[i] + w[i * m + l] * f.c[l];
        }
        return r;
    }
    const auto masks = basis_masks(f.n, f.k);
    for (std::size_t i = 0; i < masks.size(); ++i) {
        const ScalarJet w = W.factor(f.k, masks[i], x);
        r.c[i] = f.c[i] * (divide ? reciprocal(w) : w);
    }
    return r;
}

// d: value from gradients, gradient from Hessians (the result's Hessian is not available).
FormJet d_of(const FormJet& f)
{
    FormJet r{f.n, f.k + 1, std::vector<ScalarJet>(static_cast<std::size_t>(binomial(f.n, f.k + 1)))};
    const auto masks = basis_masks(f.n, f.k);
    for (std::size_t i = 0; i < masks.size(); ++i)
        for (int b = 0; b < f.n; ++b) {
            const int s = wedge_sign(b, masks[i]);
            if (!s) continue;
            ScalarJet& o = r.c[static_cast<std::size_t>(component_index(f.n, masks[i] | (1u << b)))];
            o.v += s * f.c[i].g[static_cast<std::size_t>(b)];
            for (std::size_t e = 0; e < 3; ++e) o.g[e] += s * f.c[i].H[static_cast<std::size_t>(b)][e];
        }
    return r;
}

// delta = -sum_b i_{e_b} d_b, as ManufacturedForm::codifferential().
FormJet delta_of(const FormJet& f)
{
    FormJet r{f.n, f.k - 1, std::vector<ScalarJet>(static_cast<std::size_t>(binomial(f.n, f.k - 1)))};
    const auto masks = basis_masks(f.n, f.k);
    for (std::size_t i = 0; i < masks.size(); ++i)
        for (int b = 0; b < f.n; ++b) {
            if (!has_axis(masks[i], b)) continue;
            const unsigned rest = masks[i] & ~(1u << b);
            const int s = -wedge_sign(b, rest);
            ScalarJet& o = r.c[static_cast<std::size_t>(component_index(f.n, rest))];
            o.v += s * f.c[i].g[static_cast<std::size_t>(b)];
            for (std::size_t e = 0; e < 3; ++e) o.g[e] += s * f.c[i].H[static_cast<std::size_t>(b)][e];
        }
    return r;
}

void star_values(const FormJet& f, std::span<Scalar> out)
{
    const unsigned all = (1u << f.n) - 1u;
    const auto masks = basis_masks(f.n, f.k);
    for (std::size_t i = 0; i < masks.size(); ++i)
        out[static_cast<std::size_t>(component_index(f.n, all & ~masks[i]))] = star_sign(f.n, masks[i]) * f.c[i].v;
}

void values(const FormJet& f, std::span<Scalar> out)
{
    for (std::size_t i = 0; i < f.c.size(); ++i) out[i] = f.c[i].v;
}

} // namespace

WeightedForm::WeightedForm(ManufacturedForm u, std::shared_ptr<const HodgeWeights> weights)
    : u_(std::move(u)), w_(weights ? std::move(weights) : std::make_shared<const HodgeWeights>())
{
}

declib::FormFunction WeightedForm::codifferential() const
{
    if (!w_->active()) return u_.codifferential().function();
    return [u = u_, W = w_](std::span<const Real> x, std::span<Scalar> v) {
        values(scale(*W, delta_of(scale(*W, jet_of(u, x.data()), x.data(), false)), x.data(), true), v);
    };
}

declib::FormFunction WeightedForm::star() const
{
    if (!w_->active()) return u_.star().function();
    return [u = u_, W = w_](std::span<const Real> x, std::span<Scalar> v) {
        star_values(scale(*W, jet_of(u, x.data()), x.data(), false), v);
    };
}

declib::FormFunction WeightedForm::star_d() const
{
    if (!w_->active()) return u_.d().star().function();
    return [u = u_, W = w_](std::span<const Real> x, std::span<Scalar> v) {
        star_values(scale(*W, d_of(jet_of(u, x.data())), x.data(), false), v);
    };
}

declib::FormFunction WeightedForm::derivative() const { return u_.d().function(); }

declib::FormFunction WeightedForm::d_codifferential() const
{
    if (!w_->active()) return u_.codifferential().d().function();
    return [u = u_, W = w_](std::span<const Real> x, std::span<Scalar> v) {
        values(d_of(scale(*W, delta_of(scale(*W, jet_of(u, x.data()), x.data(), false)), x.data(), true)), v);
    };
}

declib::FormFunction WeightedForm::laplacian() const
{
    if (!w_->active()) return u_.laplacian().function();
    return [u = u_, W = w_](std::span<const Real> x, std::span<Scalar> v) {
        const int n = u.dimension(), k = u.degree();
        const FormJet uj = jet_of(u, x.data());
        std::fill(v.begin(), v.end(), Scalar(0));
        if (k < n) {
            // w_k^{-1} delta(w_{k+1} du)
            const FormJet t = scale(*W, delta_of(scale(*W, d_of(uj), x.data(), false)), x.data(), true);
            for (std::size_t i = 0; i < t.c.size(); ++i) v[i] += t.c[i].v;
        }
        if (k > 0) {
            // d(w_{k-1}^{-1} delta(w_k u))
            const FormJet t = d_of(scale(*W, delta_of(scale(*W, uj, x.data(), false)), x.data(), true));
            for (std::size_t i = 0; i < t.c.size(); ++i) v[i] += t.c[i].v;
        }
    };
}

// ---------------------------------------------------------------- weighted spectra

std::vector<ExactMode> weighted_exact_modes(const BoxDomain& box, int degree, int count, Real w_lower, Real w_mass,
                                            Real w_upper)
{
    if (count <= 0) return {};
    const int n = box.dim;
    const int k = degree;
    const Real se = w_mass / w_lower, sc = w_upper / w_mass;
    Real smin = std::numeric_limits<Real>::max();
    if (k > 0) smin = std::min(smin, se);
    if (k < n) smin = std::min(smin, sc);
    // Sample points for the independence test (fixed, so every rank agrees).
    std::mt19937 gen(12345);
    std::vector<std::array<Real, 3>> pts(24);
    for (auto& x : pts)
        for (int a = 0; a < n; ++a)
            x[static_cast<std::size_t>(a)] =
                box.origin[static_cast<std::size_t>(a)] +
                std::uniform_real_distribution<Real>(0, box.lengths[static_cast<std::size_t>(a)])(gen);
    const auto nc = static_cast<std::size_t>(binomial(n, k));
    auto samples = [&](const ManufacturedForm& f) {
        std::vector<Real> v(pts.size() * nc);
        std::vector<Scalar> c(nc);
        for (std::size_t p = 0; p < pts.size(); ++p) {
            f.evaluate(pts[p].data(), c.data());
            for (std::size_t i = 0; i < nc; ++i) v[p * nc + i] = PetscRealPart(c[i]);
        }
        return v;
    };
    // The forms of fs that are independent (Gram-Schmidt on samples).
    auto independent = [&](const std::vector<ManufacturedForm>& fs) {
        std::vector<std::vector<Real>> basis;
        std::vector<ManufacturedForm> out;
        for (const auto& f : fs) {
            std::vector<Real> v = samples(f);
            Real n0 = 0;
            for (Real x : v) n0 += x * x;
            if (n0 == 0) continue;
            for (const auto& b : basis) {
                Real d = 0;
                for (std::size_t i = 0; i < v.size(); ++i) d += v[i] * b[i];
                for (std::size_t i = 0; i < v.size(); ++i) v[i] -= d * b[i];
            }
            Real n1 = 0;
            for (Real x : v) n1 += x * x;
            if (n1 <= 1e-16 * n0) continue;
            for (Real& x : v) x /= std::sqrt(n1);
            basis.push_back(std::move(v));
            out.push_back(f);
        }
        return out;
    };
    for (int c = count;; c *= 2) {
        const auto modes = exact_modes(box, k, c);
        const Real top = modes.back().lambda;
        std::vector<Real> lambdas;
        for (const auto& m : modes) lambdas.push_back(m.lambda);
        std::vector<ExactMode> cand;
        for (auto [first, last] : eigenspaces(lambdas)) {
            const Real lambda = lambdas[static_cast<std::size_t>(first)];
            if (lambda <= 1e-12) {
                for (int i = first; i < last; ++i) cand.push_back(modes[static_cast<std::size_t>(i)]);
                continue;
            }
            std::vector<ManufacturedForm> ex, co;
            const ManufacturedForm zero(n, k, box.origin);
            for (int i = first; i < last; ++i) {
                const auto& f = modes[static_cast<std::size_t>(i)].form;
                if (k > 0) ex.push_back(f.codifferential().d().combine(1 / lambda, zero, 0));
                if (k < n) co.push_back(f.d().codifferential().combine(1 / lambda, zero, 0));
            }
            for (auto& f : independent(ex)) cand.push_back(ExactMode{lambda * se, std::move(f)});
            for (auto& f : independent(co)) cand.push_back(ExactMode{lambda * sc, std::move(f)});
        }
        std::stable_sort(cand.begin(), cand.end(), [](const ExactMode& a, const ExactMode& b) { return a.lambda < b.lambda; });
        // Complete below top * smin: higher unweighted eigenspaces scale above it.
        const Real bound = top * smin * (1 + 1e-12);
        auto end = static_cast<std::size_t>(count);
        if (cand.size() < end || cand[end - 1].lambda > bound) continue;
        while (end < cand.size() && same(cand[end].lambda, cand[end - 1].lambda)) ++end;
        if (cand[end - 1].lambda > bound) continue;
        cand.resize(end);
        return cand;
    }
}

} // namespace gemina
