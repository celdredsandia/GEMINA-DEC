#include "gemina/functionals/heat_walls.hpp"

#include <array>

#include "gemina/core/errors.hpp"
#include "gemina/discrete/grid_jacobian.hpp"
#include "gemina/ic/scaled_fields.hpp"

namespace gemina {

HeatWalls::HeatWalls(std::shared_ptr<const DecContext> ctx, const Config& block) : ctx_(std::move(ctx)), path_(block.path())
{
    std::vector<std::string> names;
    for (int a = 0; a < ctx_->dim(); ++a)
        for (int side = 0; side < 2; ++side) names.push_back(DecContext::face_name(a, side));
    block.expect_keys(names);
    const Unit flux = Unit::energy() / (Unit::length(2) * Unit::time());
    for (int a = 0; a < ctx_->dim(); ++a)
        for (int side = 0; side < 2; ++side) {
            const std::string name = DecContext::face_name(a, side);
            if (!block.has(name)) continue;
            const Config f = block.child(name);
            if (ctx_->periodic()[static_cast<std::size_t>(a)]) throw ConfigError(f.path(), "the axis is periodic, it has no wall");
            f.expect_keys({"temperature", "heat_flux", "transfer"});
            const auto field = [&](const char* key, const Unit& unit) -> std::shared_ptr<const ScalarField> {
                if (!f.has(key)) return nullptr;
                const Config v = f.child(key);
                if (v.is_map()) return make_coefficient_field(v, *ctx_, unit);
                Config number = Config::load_string("{shape: constant}");
                number.set("value", v.dump());
                (void)v.as<Real>(); // names the key if it is no number
                return make_coefficient_field(number, *ctx_, unit);
            };
            const Face face{a, side, field("temperature", Unit::temperature()), field("heat_flux", flux), field("transfer", flux / Unit::temperature())};
            if (!face.temperature == !face.flux || (face.transfer && !face.temperature))
                throw ConfigError(f.path(), "needs one of temperature, heat_flux, or temperature with transfer");
            fixed_ = fixed_ || (face.temperature && !face.transfer);
            faces_.push_back(face);
        }
    if (faces_.empty()) throw ConfigError(path_, "names no face");
}

void HeatWalls::bind(const declib::SpacePtr& vertices)
{
    namespace vw = declib::valuewise;
    const auto make = [&](Real value) {
        auto f = std::make_unique<declib::Form>(vertices->zeros());
        f->fill(value);
        return f;
    };
    load_ = make(0);
    exchange_ = make(0);
    free_ = make(1);
    temperature_ = make(1);
    declib::HodgeOptions star(ctx_->orthogonal() ? declib::HodgeScheme::Diagonal : declib::HodgeScheme::Galerkin);
    star.sparse_from.fill(declib::Complex::Primal);
    const auto positive = [this](const ScalarField& f, std::span<const Real> x, const char* what, bool zero) {
        const Real v = f(x);
        if (!(v > 0 || (zero && v == 0))) throw ConfigError(path_, std::string(what) + (zero ? " must be nonnegative" : " must be positive"));
        return v;
    };
    for (const Face& f : faces_) {
        const auto region = declib::BoundaryRegion::face(f.axis, f.side == 0 ? declib::Side::Low : declib::Side::High);
        // The integrals of W_i g over the face, as the flux of g n.
        const auto integral = [&](auto g) {
            return declib::natural_load(vertices, region, [this, &f, g](std::span<const Real> x, std::span<Scalar> v) {
                const std::array<Real, 3> n = face_normal(*ctx_, f.axis, f.side, x);
                const Real value = g(x);
                for (int a = 0; a < 3; ++a) v[a] = value * n[a];
            }, declib::FieldKind::NMinusOneForm, star);
        };
        if (f.flux) {
            load_->axpy(1, integral([&](std::span<const Real> x) { return (*f.flux)(x); }));
        } else if (f.transfer) {
            exchange_->axpy(1, integral([&](std::span<const Real> x) { return positive(*f.transfer, x, "transfer", true); }));
            load_->axpy(1, integral([&](std::span<const Real> x) { return positive(*f.transfer, x, "transfer", true) * positive(*f.temperature, x, "temperature", false); }));
        } else {
            declib::Form one = vertices->zeros(), keep = vertices->zeros();
            one.fill(1);
            declib::boundary_projection(vertices, {region})->apply(one, keep);
            const declib::Form T = vertices->from_function([&](std::span<const Real> x, std::span<Scalar> v) { v[0] = (*f.temperature)(x); });
            // A later face keeps the temperature of an earlier one at their common edge.
            const declib::Form here = vw::multiply(*free_, one - keep);
            *temperature_ = vw::multiply(*temperature_, one - here) + vw::multiply(here, T);
            *free_ = vw::multiply(*free_, keep);
        }
    }
    *load_ = vw::multiply(*load_, *free_);
    *exchange_ = vw::multiply(*exchange_, *free_);
    PetscReal low = 0;
    PetscCallAbort(PETSC_COMM_WORLD, VecMin(temperature_->global_vec(), nullptr, &low));
    if (!(low > 0)) throw ConfigError(path_, "temperature must be positive");
}

} // namespace gemina
