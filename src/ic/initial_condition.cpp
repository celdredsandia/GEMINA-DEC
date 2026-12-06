#include "gemina/ic/initial_condition.hpp"

namespace gemina {

TracerFields::TracerFields(std::shared_ptr<const DecContext> ctx, const Config& params)
{
    if (params.is_null()) throw ConfigError(params.path(), "tracer-fields needs one profile per field (or 'default')");
    for (const auto& name : params.keys()) fields_[name] = make_scalar_field(params.child(name), *ctx);
}

const ScalarField* TracerFields::scalar(const std::string& name) const
{
    auto it = fields_.find(name);
    if (it != fields_.end()) return it->second.get();
    it = fields_.find("default");
    return it != fields_.end() ? it->second.get() : nullptr;
}

void discretize_scalar(const ScalarField& f, declib::Form& form, const std::string& path)
{
    const int k = form.type().degree;
    const int n = form.space().manifold().dimension();
    if (k != 0 && k != n)
        throw ConfigError(path, "a scalar profile can only set 0-forms and " + std::to_string(n) + "-forms, not " +
                                    declib::to_string(form.type()) + "s");
    declib::Form g = form.space().from_function([&f](std::span<const Real> x, std::span<Scalar> v) { v[0] = f(x); });
    form.fill(0).axpy(1, g);
}

} // namespace gemina
