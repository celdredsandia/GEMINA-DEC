#include "balanced_coriolis.hpp"

#include <array>
#include <vector>

#include "../discrete/entry_formulas.hpp"
#include "gemina/core/errors.hpp"

namespace gemina::detail {

namespace {

constexpr unsigned cell = 3; // the cells of a 2D grid, and the faces across an axis: the edges along the other one
constexpr unsigned face(int axis) { return cell ^ (1u << static_cast<unsigned>(axis)); }

std::array<int, 3> along(int axis, int steps)
{
    std::array<int, 3> at{0, 0, 0};
    at[static_cast<std::size_t>(axis)] = steps;
    return at;
}

} // namespace

BalancedCoriolis::BalancedCoriolis(const declib::SpacePtr& U, const declib::SpacePtr& M, const declib::SpacePtr& C,
                                   const declib::Form& f, const std::array<bool, 2>& periodic)
{
    using declib::Stencil, declib::StencilValue;
    const auto F = declib::InteriorProduct::create(U, C, declib::ExtrusionScheme::upwind())->range();
    // The fluxes of the unit vectors, zero on the walls.
    std::vector<std::shared_ptr<const declib::Form>> area, inside;
    std::vector<declib::BoundaryRegion> walls;
    for (int a = 0; a < 2; ++a) {
        if (periodic[static_cast<std::size_t>(a)]) continue;
        for (const auto side : {declib::Side::Low, declib::Side::High}) walls.push_back(declib::BoundaryRegion::face(a, side));
    }
    const auto P = walls.empty() ? nullptr : declib::boundary_projection(F, walls);
    for (const declib::Form& e : unit_fluxes(*F, 2)) {
        area.push_back(std::make_shared<const declib::Form>(e.copy()));
        auto open = std::make_shared<declib::Form>(e.copy());
        if (P) P->apply(e, *open);
        inside.push_back(std::move(open));
    }
    // a_1 a_2' - a_2 a_1' of the two unit vectors: the area of the cell, with the sign of the faces' orientations.
    const auto measure = declib::StencilOperator::create(
        {F, F}, C,
        [](Stencil& s) {
            const auto a = [&s](int input, int axis) {
                return 0.5 * (s.read(input, face(axis)) + s.read(input, face(axis), along(axis, 1)));
            };
            s.assign(cell, a(0, 0) * a(1, 1) - a(1, 0) * a(0, 1));
        },
        "area of a cell from its faces");
    const auto per_area = std::make_shared<declib::Form>(C->zeros());
    measure->apply({area[0].get(), area[1].get()}, *per_area);
    if (VecPointwiseDivide(per_area->global_vec(), f.global_vec(), per_area->global_vec()) != PETSC_SUCCESS)
        throw Error("balanced Coriolis force: PETSc error");

    flux_ = declib::StencilOperator::create(
        {U}, F,
        [](Stencil& s) {
            for (int a = 0; a < 2; ++a) {
                StencilValue v = s.constant(0);
                for (int b = 0; b < 2; ++b)
                    v += 0.5 * s.coefficient(b, face(a)) * (s.read(0, cell, along(a, -1), b) + s.read(0, cell, {0, 0, 0}, b));
                s.assign(face(a), v);
            }
        },
        "flux of the mean velocity", inside);
    faces_ = declib::StencilOperator::create(
        {C, F}, F,
        [](Stencil& s) {
            for (int a = 0; a < 2; ++a) {
                const int o = 1 - a;
                const auto force = [&](int step) {
                    auto high = along(a, step);
                    ++high[static_cast<std::size_t>(o)];
                    return s.coefficient(0, cell, along(a, step)) * s.read(0, cell, along(a, step)) *
                           (0.5 * (s.read(1, face(o), along(a, step)) + s.read(1, face(o), high)));
                };
                s.assign(face(a), (a == 0 ? 0.5 : -0.5) * (force(-1) + force(0)));
            }
        },
        "Coriolis force on the faces", {per_area});
    force_ = declib::StencilOperator::create(
        {F}, M,
        [](Stencil& s) {
            for (int b = 0; b < 2; ++b) {
                StencilValue v = s.constant(0);
                for (int a = 0; a < 2; ++a)
                    for (int p : {0, 1}) v += 0.5 * s.coefficient(b, face(a), along(a, p)) * s.read(0, face(a), along(a, p));
                s.assign(cell, v, b);
            }
        },
        "Coriolis force", inside);
}

declib::Expr BalancedCoriolis::operator()(const declib::Expr& rho, const declib::Expr& u) const
{
    return (*force_)({(*faces_)({rho, (*flux_)({u})})});
}

} // namespace gemina::detail
