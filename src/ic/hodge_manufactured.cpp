#include "gemina/ic/hodge_manufactured.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

#include "gemina/ic/scalar_field.hpp"

namespace gemina {

struct HodgeManufactured::Field final : ScalarField {
    const ManufacturedForm* form = nullptr;
    Real operator()(std::span<const Real> x) const override
    {
        Scalar v;
        form->evaluate(x.data(), &v);
        return v;
    }
};

HodgeManufactured::HodgeManufactured(std::shared_ptr<const DecContext> ctx, const Config& params)
    : ctx_(std::move(ctx)), path_(params.path())
{
    params.expect_keys({"family", "modes", "phases", "amplitude", "boundary_data", "mode"});
    const int n = ctx_->dim();
    const auto family = params.get<std::string>("family", "product");
    if (family != "product" && family != "trig" && family != "mode")
        throw ConfigError(params.child("family").path(), "must be product, trig or mode");
    product_ = family == "product";
    mode_family_ = family == "mode";
    for (const char* key : {"modes", "phases"})
        if (!product_ && params.has(key))
            throw ConfigError(params.child(key).path(), "belongs to family: product");
    if (family == "trig" && params.has("amplitude"))
        throw ConfigError(params.child("amplitude").path(), "belongs to family: product or mode");
    if (family != "trig" && params.has("boundary_data"))
        throw ConfigError(params.child("boundary_data").path(), "belongs to family: trig");
    if (!mode_family_ && params.has("mode")) throw ConfigError(params.child("mode").path(), "belongs to family: mode");

    if (mode_family_ && !ctx_->keeps_box())
        throw ConfigError(params.child("family").path(), "mode: the modes are known on the box and on the maps that keep it, not on a " +
                                                             ctx_->geometry().name + " mesh");
    if (product_ && !ctx_->keeps_box() && ctx_->geometry().type == MeshGeometry::Type::Sheared)
        throw ConfigError(params.path(), "family: product is not periodic on a mesh sheared by a fraction of the box; use family: trig");

    if (product_) {
        auto per_axis = [&](const char* key, Real fallback) {
            std::vector<Real> v(static_cast<std::size_t>(n), fallback);
            if (!params.has(key)) return v;
            const Config c = params.child(key);
            if (!c.is_sequence() || static_cast<int>(c.size()) != n)
                throw ConfigError(c.path(), "expected " + std::to_string(n) + " numbers, one per axis");
            for (int a = 0; a < n; ++a) v[static_cast<std::size_t>(a)] = c.at(static_cast<std::size_t>(a)).as<Real>();
            return v;
        };
        std::vector<Real> modes = per_axis("modes", 1);
        if (!params.has("modes"))
            for (int a = 0; a < n; ++a)
                if (ctx_->periodic()[static_cast<std::size_t>(a)]) modes[static_cast<std::size_t>(a)] = 2;
        const std::vector<Real> phase = per_axis("phases", 0);
        TrigTerm t;
        t.amplitude = params.get<Real>("amplitude", 1.0);
        for (int a = 0; a < n; ++a) {
            const auto i = static_cast<std::size_t>(a);
            const Real m = modes[i];
            if (ctx_->periodic()[i] && (m != std::round(m) || std::lround(m) % 2 != 0))
                throw ConfigError(params.path() + ".modes",
                                  "axis " + std::to_string(a) + " is periodic: its mode must be an even integer");
            t.omega[i] = std::numbers::pi * m / ctx_->lengths()[i];
            t.phase[i] = phase[i] + std::numbers::pi / 2; // cos(z) = sin(z + pi/2)
        }
        u0_ = ManufacturedForm(n, 0, ctx_->origin());
        u0_.add(0, t);
    } else {
        if (!mode_family_) {
            const auto data = params.get<std::string>("boundary_data", "inhomogeneous");
            if (data != "inhomogeneous" && data != "homogeneous")
                throw ConfigError(params.child("boundary_data").path(), "must be inhomogeneous or homogeneous");
            inhomogeneous_ = data == "inhomogeneous";
            const auto& periodic = ctx_->periodic();
            if (!inhomogeneous_ && !ctx_->keeps_box() && !std::all_of(periodic.begin(), periodic.end(), [](bool p) { return p; }))
                throw ConfigError(params.child("boundary_data").path(), "homogeneous needs walls that are those of the box, not a " +
                                                                            ctx_->geometry().name + " mesh");
        } else {
            mode_ = params.get<int>("mode", 0);
            if (mode_ < 0) throw ConfigError(params.child("mode").path(), "must be 0 or more");
            amplitude_ = params.get<Real>("amplitude", 1.0);
        }
        for (int a = 0; a < n; ++a)
            for (int side = 0; side < 2; ++side) {
                const BoundaryType b = ctx_->boundary(a, side);
                if (b != BoundaryType::Periodic && b != BoundaryType::Essential && b != BoundaryType::Natural)
                    throw ConfigError(params.path(), "family: " + family + " needs essential or natural faces (" +
                                                         DecContext::face_name(a, side) + " is " + to_string(b) + ")");
            }
        u0_ = mode_family_ ? mode(0).form : ManufacturedForm::exact_solution(*ctx_, 0, inhomogeneous_);
    }
    f0_ = u0_.laplacian();
    du0_ = u0_.d();
    u_ = std::make_unique<Field>();
    u_->form = &u0_;
    f_ = std::make_unique<Field>();
    f_->form = &f0_;
}

HodgeManufactured::~HodgeManufactured() = default;

ExactMode HodgeManufactured::mode(int degree) const
{
    const std::vector<ExactMode> modes = exact_modes(BoxDomain::of(*ctx_), degree, mode_ + 1);
    ExactMode m = modes.at(static_cast<std::size_t>(mode_));
    m.form = m.form.combine(amplitude_, ManufacturedForm(m.form.dimension(), m.form.degree(), m.form.origin()), 0);
    return m;
}

std::optional<Real> HodgeManufactured::manufactured_eigenvalue(int degree) const
{
    if (!mode_family_) return std::nullopt;
    return mode(degree).lambda;
}

std::optional<ManufacturedForm> HodgeManufactured::manufactured_form(int degree) const
{
    if (mode_family_) return mode(degree).form;
    if (degree == 0) return u0_;
    if (product_)
        throw ConfigError(path_ + ".family", "family: product gives 0-forms; use family: trig for a " +
                                                 std::to_string(degree) + "-form");
    return ManufacturedForm::exact_solution(*ctx_, degree, inhomogeneous_);
}

Real HodgeManufactured::value(std::span<const Real> x) const { return (*u_)(x); }

void HodgeManufactured::gradient(std::span<const Real> x, std::span<Scalar> g) const { du0_.evaluate(x.data(), g.data()); }

const ScalarField* HodgeManufactured::scalar(const std::string& name) const
{
    if (name == "u") return u_.get();
    if (name == "source") return f_.get();
    return nullptr;
}

bool HodgeManufactured::scalar_at(const std::string& name, Real t, ScalarFunction& f) const
{
    (void)t;
    const ScalarField* s = scalar(name);
    if (!s) return false;
    f = [s](std::span<const Real> x) { return (*s)(x); };
    return true;
}

bool HodgeManufactured::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    (void)t;
    if (name != "grad_u") return false;
    f = [this](std::span<const Real> x, std::span<Scalar> g) { gradient(x, g); };
    return true;
}

} // namespace gemina
