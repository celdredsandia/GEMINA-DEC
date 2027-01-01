#include "gemina/discrete/form_measures.hpp"

#include <algorithm>
#include <cmath>
#include <memory>

#include <petscdm.h>
#include <petscvec.h>

#include "gemina/core/errors.hpp"

#include "entry_formulas.hpp"

#define GEMINA_PETSC(call) PetscCallAbort(PETSC_COMM_WORLD, (call))

namespace gemina {

namespace {

/// R(sum_I dx^I) in @p space: every cell spans one index set, so this is its measure with its orientation sign.
declib::Form unit_cochain(const declib::FormSpace& space)
{
    const int n = space.manifold().dimension();
    const int k = space.type().degree;
    std::size_t count = static_cast<std::size_t>(space.type().bundle.rank());
    // n choose k basis forms.
    std::size_t binom = 1;
    for (int i = 0; i < k; ++i) binom = binom * static_cast<std::size_t>(n - i) / static_cast<std::size_t>(i + 1);
    count *= binom;
    const auto kind = k == 1 && n == 2 ? declib::FieldKind::OneForm : declib::FieldKind::Components;
    return space.from_function(
        [count](std::span<const Real>, std::span<Scalar> v) {
            for (std::size_t I = 0; I < count; ++I) v[I] = 1;
        },
        kind);
}

declib::Form times(const declib::Form& a, const declib::Form& b) { return entrywise_product(a, b); }

/// 1 on the values of fiber component c and 0 on the others, for every c; none for a scalar form.
std::vector<declib::Form> fiber_indicators(const declib::SpacePtr& space)
{
    std::vector<declib::Form> on;
    const int r = space->type().bundle.rank();
    if (r == 1) return on;
    for (int c = 0; c < r; ++c) {
        on.push_back(space->zeros());
        declib::StencilOperator::create(
            {}, space,
            [c](declib::Stencil& s) {
                for (const unsigned at : s.range_strata()) s.assign(at, s.constant(1), c);
            },
            "values of a fiber component", {}, detail::at_setup())
            ->apply({}, on.back());
    }
    return on;
}

/// The sum of the values of each fiber component.
std::vector<Real> fiber_sum(const declib::Form& f, const std::vector<declib::Form>& on)
{
    std::vector<PetscScalar> sum(std::max<std::size_t>(on.size(), 1));
    if (on.empty()) {
        GEMINA_PETSC(VecSum(f.global_vec(), sum.data()));
    } else {
        std::vector<Vec> v;
        for (const auto& c : on) v.push_back(c.global_vec());
        GEMINA_PETSC(VecMDot(f.global_vec(), static_cast<PetscInt>(v.size()), v.data(), sum.data()));
    }
    std::vector<Real> out;
    for (const auto s : sum) out.push_back(PetscRealPart(s));
    return out;
}

/// The largest value of each fiber component.
std::vector<Real> fiber_max(const declib::Form& f, const std::vector<declib::Form>& on)
{
    std::vector<Real> out(std::max<std::size_t>(on.size(), 1));
    if (on.empty()) GEMINA_PETSC(VecMax(f.global_vec(), nullptr, &out[0]));
    for (std::size_t c = 0; c < on.size(); ++c) {
        // f on the component, the smallest number on the others.
        declib::Form g = times(f, on[c]), least = on[c].copy();
        least.scale(PETSC_MAX_REAL);
        GEMINA_PETSC(VecShift(least.global_vec(), -PETSC_MAX_REAL));
        g.axpy(1, least);
        GEMINA_PETSC(VecMax(g.global_vec(), nullptr, &out[c]));
    }
    return out;
}

Real dot(const declib::Form& a, const declib::Form& b)
{
    PetscScalar d = 0;
    GEMINA_PETSC(VecDot(a.global_vec(), b.global_vec(), &d));
    return PetscRealPart(d);
}

/// The measures of the cells of @p space in its geometry, one per fiber component.
declib::Form cell_measure(const declib::SpacePtr& space)
{
    const auto one = space->manifold_ptr()->space({space->type().degree, space->type().orientation, declib::Bundle::scalar()});
    auto measure = std::make_shared<declib::Form>(one->zeros());
    const Vec local = space->manifold().geometry().measure(space->cells()).local_vec();
    DM dm = nullptr;
    GEMINA_PETSC(VecGetDM(local, &dm));
    PetscInt cells = 0, values = 0;
    Vec layout = nullptr;
    GEMINA_PETSC(DMGetGlobalVector(dm, &layout));
    GEMINA_PETSC(VecGetLocalSize(layout, &cells));
    GEMINA_PETSC(DMRestoreGlobalVector(dm, &layout));
    GEMINA_PETSC(VecGetLocalSize(measure->global_vec(), &values));
    if (cells != values) throw Error("FormMeasures: the measures of the cells are laid out differently from the forms");
    GEMINA_PETSC(DMLocalToGlobal(dm, local, INSERT_VALUES, measure->global_vec()));
    if (space->type().bundle.rank() == 1) return std::move(*measure);
    declib::Form out = space->zeros();
    declib::StencilOperator::create(
        {}, space,
        [](declib::Stencil& s) {
            for (const unsigned at : s.range_strata())
                for (int c = 0; c < s.range_components(); ++c) s.assign(at, s.coefficient(0, at), c);
        },
        "measures of the cells", {measure}, detail::at_setup())
        ->apply({}, out);
    return out;
}

bool rectilinear(const declib::FormSpace& space)
{
    return dynamic_cast<const declib::MappedGeometry*>(&space.manifold().geometry()) == nullptr;
}

} // namespace

FormMeasures::FormMeasures(declib::SpacePtr space)
    : space_(std::move(space)), rank_(space_->type().bundle.rank()), measure_(unit_cochain(*space_)),
      abs_measure_(measure_.copy()), dual_measure_(space_->zeros()), weight_(space_->zeros()),
      on_component_(fiber_indicators(space_))
{
    const bool box = rectilinear(*space_);
    const int k = space_->type().degree, n = space_->manifold().dimension();
    if (!box) {
        abs_measure_ = cell_measure(space_);
        if (k == 0 || k == n) {
            // The orientation signs of the de Rham map, on the measures of the geometry.
            GEMINA_PETSC(VecAbs(measure_.global_vec()));
            const declib::Form size = measure_.copy(), signs = unit_cochain(*space_);
            GEMINA_PETSC(VecPointwiseDivide(measure_.global_vec(), signs.global_vec(), size.global_vec()));
            GEMINA_PETSC(VecPointwiseMult(measure_.global_vec(), measure_.global_vec(), abs_measure_.global_vec()));
        } else {
            measure_ = abs_measure_.copy();
        }
    }
    GEMINA_PETSC(VecAbs(abs_measure_.global_vec()));
    // A dual cell is stored on the stratum of the primal cell it crosses, so the dual space has the layout
    // of the space.
    const auto dual = space_->dual_space();
    if (dual->global_size() != space_->global_size() || dual->local_size() != space_->local_size())
        throw Error("FormMeasures: the dual space's layout differs from the space's");
    const declib::Form w = box ? unit_cochain(*dual) : cell_measure(dual);
    GEMINA_PETSC(VecCopy(w.global_vec(), dual_measure_.global_vec()));
    GEMINA_PETSC(VecAbs(dual_measure_.global_vec()));
    GEMINA_PETSC(VecPointwiseDivide(weight_.global_vec(), dual_measure_.global_vec(), abs_measure_.global_vec()));
}

declib::Form entrywise_product(const declib::Form& a, const declib::Form& b)
{
    declib::Form c = a.copy();
    GEMINA_PETSC(VecPointwiseMult(c.global_vec(), a.global_vec(), b.global_vec()));
    return c;
}

declib::Form interior_mask(const declib::SpacePtr& space, const DecContext& ctx, Real layer)
{
    const int n = ctx.dim();
    declib::Form mask = space->zeros();
    // Per axis with walls, 1 at the grid cells away from them.
    std::vector<std::vector<Scalar>> inside(static_cast<std::size_t>(n));
    for (int a = 0; a < n; ++a) {
        if (ctx.periodic()[a]) continue;
        const int cells = ctx.cells()[a];
        for (int i = 0; i < cells; ++i) inside[a].push_back(std::min(i, cells - 1 - i) >= layer * cells ? 1 : 0);
    }
    declib::StencilOperator::create(
        {}, space,
        [inside](declib::Stencil& s) {
            declib::StencilValue v = s.constant(1);
            for (int a = 0; a < s.dimension(); ++a)
                if (!inside[a].empty()) v = v * s.table(a, inside[a]);
            for (const unsigned at : s.range_strata())
                for (int c = 0; c < s.range_components(); ++c) s.assign(at, v, c);
        },
        "cells away from the walls", {}, detail::at_setup())
        ->apply({}, mask);
    return mask;
}

Real FormMeasures::l1(const declib::Form& e) const
{
    const declib::Form w = times(e, dual_measure_);
    PetscReal v = 0;
    GEMINA_PETSC(VecNorm(w.global_vec(), NORM_1, &v));
    return v;
}

Real FormMeasures::l2(const declib::Form& e) const { return std::sqrt(std::max<Real>(0, dot(e, times(e, weight_)))); }

Real FormMeasures::energy(const declib::Form& u) const { return 0.5 * std::max<Real>(0, dot(u, times(u, weight_))); }

Real FormMeasures::linf(const declib::Form& e) const
{
    declib::Form d = e.copy();
    GEMINA_PETSC(VecPointwiseDivide(d.global_vec(), e.global_vec(), abs_measure_.global_vec()));
    PetscReal v = 0;
    GEMINA_PETSC(VecNorm(d.global_vec(), NORM_INFINITY, &v));
    return v;
}

std::vector<Real> FormMeasures::fiber_l1(const declib::Form& e) const
{
    declib::Form w = times(e, dual_measure_);
    GEMINA_PETSC(VecAbs(w.global_vec()));
    return fiber_sum(w, on_component_);
}

std::vector<Real> FormMeasures::fiber_l2(const declib::Form& e) const
{
    const declib::Form w = times(e, times(e, weight_));
    auto out = fiber_sum(w, on_component_);
    for (auto& v : out) v = std::sqrt(std::max<Real>(0, v));
    return out;
}

std::vector<Real> FormMeasures::fiber_linf(const declib::Form& e) const
{
    declib::Form d = e.copy();
    GEMINA_PETSC(VecPointwiseDivide(d.global_vec(), e.global_vec(), abs_measure_.global_vec()));
    GEMINA_PETSC(VecAbs(d.global_vec()));
    return fiber_max(d, on_component_);
}

declib::Form FormMeasures::density(const declib::Form& u) const
{
    declib::Form d = u.copy();
    GEMINA_PETSC(VecPointwiseDivide(d.global_vec(), u.global_vec(), measure_.global_vec()));
    return d;
}

std::vector<Real> FormMeasures::component_max(const declib::Form& f) const { return fiber_max(f, on_component_); }

std::vector<Real> FormMeasures::component_min(const declib::Form& f) const
{
    declib::Form g = f.copy();
    g.scale(-1);
    auto m = fiber_max(g, on_component_);
    for (auto& v : m) v = -v;
    return m;
}

} // namespace gemina
