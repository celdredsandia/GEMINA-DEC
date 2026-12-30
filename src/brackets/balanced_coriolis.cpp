#include "balanced_coriolis.hpp"

#include <array>
#include <vector>

#include "../discrete/entry_formulas.hpp"
#include "gemina/core/errors.hpp"
#include "shallow_water_metric.hpp"

namespace gemina::detail {

namespace {

/// Where the densities' cells and their faces are in a 2D grid.
struct Layout {
    bool dual;     ///< The cells are dual cells, stored at the vertices. Their faces across an axis are stored at the edges along it.
    unsigned cell; ///< The stratum of the cells.
    int first;     ///< The steps from a cell to its first face across an axis; the second is one further.

    explicit Layout(declib::Complex host) : dual(host == declib::Complex::Dual), cell(dual ? 0u : 3u), first(dual ? -1 : 0) {}
    /// The faces across @p axis.
    [[nodiscard]] unsigned face(int axis) const { return cell ^ (1u << static_cast<unsigned>(axis)); }
};

std::array<int, 3> along(int axis, int steps)
{
    std::array<int, 3> at{0, 0, 0};
    at[static_cast<std::size_t>(axis)] = steps;
    return at;
}

} // namespace

BalancedCoriolis::BalancedCoriolis(const declib::SpacePtr& U, const declib::SpacePtr& M, const declib::SpacePtr& C,
                                   const declib::Form& f, const std::array<bool, 2>& periodic, int velocity_order)
{
    using declib::Stencil, declib::StencilValue;
    const auto F = declib::InteriorProduct::create(U, C, declib::ExtrusionScheme::upwind())->range();
    const Layout at(C->cells().complex);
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
        [at](Stencil& s) {
            const auto a = [&s, at](int input, int axis) {
                return 0.5 * (s.read(input, at.face(axis), along(axis, at.first)) + s.read(input, at.face(axis), along(axis, at.first + 1)));
            };
            s.assign(at.cell, a(0, 0) * a(1, 1) - a(1, 0) * a(0, 1));
        },
        "area of a cell from its faces");
    const auto per_area = std::make_shared<declib::Form>(C->zeros());
    measure->apply({area[0].get(), area[1].get()}, *per_area);
    if (VecPointwiseDivide(per_area->global_vec(), f.global_vec(), per_area->global_vec()) != PETSC_SUCCESS)
        throw Error("balanced Coriolis force: PETSc error");

    if (velocity_order != 2) {
        // The velocity on the faces of DecLib++'s transport, which has its own weights next to walls.
        declib::ExtrusionOptions o;
        o.reconstruction = declib::Reconstruction::Centered;
        o.velocity_order = velocity_order;
        const auto product = declib::InteriorProduct::create(U, C, declib::ExtrusionScheme::create(o));
        volume_ = std::make_unique<declib::Form>(declib::trisk_cell_measures(C)); // fix_right() holds it by reference
        const auto G = product->fix_right(*volume_);
        velocity_ = P ? P * G : G;
        velocity_transpose_ = declib::transpose(velocity_);
        to_momentum_ = declib::layout_identity(U, M);
        signs_ = declib::Expr::constant(pairing_signs(M, M), "pairing signs of m");
    }
    flux_ = declib::StencilOperator::create(
        {U}, F,
        [at](Stencil& s) {
            for (int a = 0; a < 2; ++a) {
                StencilValue v = s.constant(0);
                for (int b = 0; b < 2; ++b)
                    v += 0.5 * s.coefficient(b, at.face(a)) *
                         (s.read(0, at.cell, along(a, -at.first - 1), b) + s.read(0, at.cell, along(a, -at.first), b));
                s.assign(at.face(a), v);
            }
        },
        "flux of the mean velocity", inside);
    faces_ = declib::StencilOperator::create(
        {C, F}, F,
        [at](Stencil& s) {
            for (int a = 0; a < 2; ++a) {
                const int o = 1 - a;
                const auto force = [&](int step) { // in the cell at @p step
                    auto low = along(a, step), high = low;
                    low[static_cast<std::size_t>(o)] += at.first;
                    high[static_cast<std::size_t>(o)] += at.first + 1;
                    return s.coefficient(0, at.cell, along(a, step)) * s.read(0, at.cell, along(a, step)) *
                           (0.5 * (s.read(1, at.face(o), low) + s.read(1, at.face(o), high)));
                };
                s.assign(at.face(a), (a == 0 ? 0.5 : -0.5) * (force(-at.first - 1) + force(-at.first)));
            }
        },
        "Coriolis force on the faces", {per_area});
    force_ = declib::StencilOperator::create(
        {F}, M,
        [at](Stencil& s) {
            for (int b = 0; b < 2; ++b) {
                StencilValue v = s.constant(0);
                for (int a = 0; a < 2; ++a)
                    for (int p : {at.first, at.first + 1}) v += 0.5 * s.coefficient(b, at.face(a), along(a, p)) * s.read(0, at.face(a), along(a, p));
                s.assign(at.cell, v, b);
            }
        },
        "Coriolis force", inside);
}

declib::Expr BalancedCoriolis::operator()(const declib::Expr& rho, const declib::Expr& u) const
{
    if (!velocity_) return (*force_)({(*faces_)({rho, (*flux_)({u})})});
    const declib::Expr force = (*velocity_transpose_)((*faces_)({rho, (*velocity_)(u)}));
    return declib::valuewise::multiply((*to_momentum_)(force), signs_);
}

} // namespace gemina::detail
