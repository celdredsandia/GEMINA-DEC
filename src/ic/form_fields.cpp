#include "gemina/ic/form_fields.hpp"

#include <bit>

namespace gemina {

std::vector<std::vector<int>> index_sets(int n, int k)
{
    std::vector<std::vector<int>> out;
    for (unsigned mask = 0; mask < (1u << n); ++mask) {
        if (std::popcount(mask) != k) continue;
        std::vector<int> I;
        for (int a = 0; a < n; ++a)
            if (mask >> a & 1u) I.push_back(a);
        out.push_back(I);
    }
    // For n <= 3, increasing masks give the index sets in lexicographic order.
    return out;
}

std::vector<Real> FormProfile::coefficients(std::size_t c, int dim, int degree, const std::string& path) const
{
    const std::size_t count = index_sets(dim, degree).size();
    std::vector<Real> a = parts.at(c).components;
    if (a.empty()) a.assign(count, 1.0);
    if (a.size() != count)
        throw ConfigError(path, "a " + std::to_string(degree) + "-form in " + std::to_string(dim) + "D has " +
                                    std::to_string(count) + " component(s), not " + std::to_string(a.size()));
    return a;
}

declib::FormFunction FormProfile::function(const declib::FormType& type, int dim, const std::string& path) const
{
    const int r = type.bundle.rank();
    if (static_cast<int>(parts.size()) != r)
        throw ConfigError(path, declib::to_string(type) + "s have " + std::to_string(r) + " fiber component(s); the profile gives " +
                                    std::to_string(parts.size()) + (r > 1 ? " (give one per component under 'fiber')" : ""));
    std::vector<std::vector<Real>> coef;
    for (std::size_t c = 0; c < parts.size(); ++c) coef.push_back(coefficients(c, dim, type.degree, path));
    std::vector<std::shared_ptr<const ScalarField>> shapes;
    for (const auto& p : parts) shapes.push_back(p.shape);
    return [shapes, coef, r](std::span<const Real> x, std::span<Scalar> v) {
        for (int c = 0; c < r; ++c) {
            const Real fx = (*shapes[c])(x);
            const auto& a = coef[c];
            for (std::size_t I = 0; I < a.size(); ++I) v[I * r + c] = a[I] * fx;
        }
    };
}

declib::FieldKind components_kind(const declib::FormType& type, int dim)
{
    return type.degree == 1 && dim == 2 ? declib::FieldKind::OneForm : declib::FieldKind::Components;
}

void discretize_form(const FormProfile& profile, declib::Form& form, const std::string& path)
{
    const int n = form.space().manifold().dimension();
    discretize_function([&](const declib::FormType& type) { return profile.function(type, n, path); }, profile.potential, form,
                        declib::Quadrature{6});
}

void discretize_function(const FormFunctionOfType& f, bool potential, declib::Form& form, declib::Quadrature quad)
{
    const declib::FormType& type = form.type();
    const int n = form.space().manifold().dimension();
    if (!potential) {
        const declib::Form g = form.space().from_function(f(type), components_kind(type, n), quad);
        form.fill(0).axpy(1, g);
        return;
    }
    if (type.degree == 0 || !type.bundle.is_trivial())
        throw declib::TypeError("a potential gives scalar forms or forms in a trivial bundle of degree 1 or more, not " +
                                declib::to_string(type));
    declib::FormType below = type;
    below.degree -= 1;
    const auto space = form.space().manifold().space(below);
    const auto psi = f(below);
    declib::Form g = space->from_function(psi, components_kind(below, n), quad);
    // A structured grid has more vertices than cells unless every axis is periodic.
    const auto& topology = space->manifold().topology();
    const bool walls = topology.num_global({declib::Complex::Primal, 0}) > topology.num_global({declib::Complex::Primal, n});
    if (walls && space->cells().complex == declib::Complex::Dual)
        g.set_boundary_values(declib::BoundaryRegion::all(), psi, components_kind(below, n), quad);
    const auto d = declib::ExteriorDerivative::create(space);
    declib::Form dg = d->range()->zeros();
    d->apply(g, dg);
    form.fill(0).axpy(1, dg);
}

namespace {

FormProfile::Part read_part(const Config& spec, const DecContext& ctx)
{
    FormProfile::Part part;
    part.shape = make_scalar_field(spec, ctx, {"components"});
    if (spec.has("components")) {
        const Config c = spec.child("components");
        if (!c.is_sequence() || c.size() == 0) throw ConfigError(c.path(), "expected a non-empty list of numbers");
        for (std::size_t i = 0; i < c.size(); ++i) part.components.push_back(c.at(i).as<Real>());
    }
    return part;
}

} // namespace

FormFields::FormFields(std::shared_ptr<const DecContext> ctx, const Config& params)
{
    if (params.is_null() || !params.is_map())
        throw ConfigError(params.path(), "form-fields needs one profile per field (or 'default')");
    for (const auto& name : params.keys()) {
        Config spec = params.child(name);
        FormProfile profile;
        if (spec.has("potential")) {
            spec.expect_keys({"potential"});
            spec = spec.child("potential");
            profile.potential = true;
        }
        if (spec.has("fiber")) {
            spec.expect_keys({"fiber"});
            const Config fiber = spec.child("fiber");
            if (!fiber.is_sequence() || fiber.size() == 0)
                throw ConfigError(fiber.path(), "expected one profile per fiber component");
            for (std::size_t c = 0; c < fiber.size(); ++c) profile.parts.push_back(read_part(fiber.at(c), *ctx));
            plain_[name] = false;
        } else {
            profile.parts.push_back(read_part(spec, *ctx));
            plain_[name] = !profile.potential && profile.parts[0].components.empty();
        }
        forms_[name] = std::move(profile);
    }
}

const FormProfile* FormFields::find(const std::string& name) const
{
    auto it = forms_.find(name);
    if (it != forms_.end()) return &it->second;
    it = forms_.find("default");
    return it != forms_.end() ? &it->second : nullptr;
}

const FormProfile* FormFields::form(const std::string& name) const { return find(name); }

const ScalarField* FormFields::scalar(const std::string& name) const
{
    const FormProfile* p = find(name);
    if (!p) return nullptr;
    const std::string key = forms_.count(name) ? name : "default";
    return plain_.at(key) ? p->parts[0].shape.get() : nullptr;
}

} // namespace gemina
