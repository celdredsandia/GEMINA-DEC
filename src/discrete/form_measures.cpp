#include "gemina/discrete/form_measures.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include <petscvec.h>

#include "gemina/core/errors.hpp"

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

/// Per fiber component c (entries i with i mod r = c): the sum (max = false) or maximum of the owned entries.
std::vector<Real> by_component(const declib::Form& f, int r, bool max)
{
    std::vector<Real> out(r, max ? -std::numeric_limits<Real>::infinity() : Real(0));
    const PetscScalar* a = nullptr;
    PetscInt n = 0;
    GEMINA_PETSC(VecGetLocalSize(f.global_vec(), &n));
    GEMINA_PETSC(VecGetArrayRead(f.global_vec(), &a));
    for (PetscInt i = 0; i < n; ++i) {
        const Real v = PetscRealPart(a[i]);
        Real& o = out[i % r];
        o = max ? std::max(o, v) : o + v;
    }
    GEMINA_PETSC(VecRestoreArrayRead(f.global_vec(), &a));
    MPI_Comm comm = PetscObjectComm(reinterpret_cast<PetscObject>(f.global_vec()));
    MPI_Allreduce(MPI_IN_PLACE, out.data(), r, MPIU_REAL, max ? MPI_MAX : MPI_SUM, comm);
    return out;
}

Real dot(const declib::Form& a, const declib::Form& b)
{
    PetscScalar d = 0;
    GEMINA_PETSC(VecDot(a.global_vec(), b.global_vec(), &d));
    return PetscRealPart(d);
}

/// a * b entrywise, in a new form.
declib::Form times(const declib::Form& a, const declib::Form& b)
{
    declib::Form c = a.copy();
    GEMINA_PETSC(VecPointwiseMult(c.global_vec(), a.global_vec(), b.global_vec()));
    return c;
}

} // namespace

FormMeasures::FormMeasures(declib::SpacePtr space)
    : space_(std::move(space)), rank_(space_->type().bundle.rank()), measure_(unit_cochain(*space_)),
      abs_measure_(measure_.copy()), dual_measure_(space_->zeros()), weight_(space_->zeros())
{
    GEMINA_PETSC(VecAbs(abs_measure_.global_vec()));
    // A dual cell is stored on the stratum of the primal cell it crosses, so the dual space has the layout
    // of the space.
    const auto dual = space_->dual_space();
    if (dual->global_size() != space_->global_size() || dual->local_size() != space_->local_size())
        throw Error("FormMeasures: the dual space's layout differs from the space's");
    const declib::Form w = unit_cochain(*dual);
    GEMINA_PETSC(VecCopy(w.global_vec(), dual_measure_.global_vec()));
    GEMINA_PETSC(VecAbs(dual_measure_.global_vec()));
    GEMINA_PETSC(VecPointwiseDivide(weight_.global_vec(), dual_measure_.global_vec(), abs_measure_.global_vec()));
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
    return by_component(w, rank_, false);
}

std::vector<Real> FormMeasures::fiber_l2(const declib::Form& e) const
{
    const declib::Form w = times(e, times(e, weight_));
    auto out = by_component(w, rank_, false);
    for (auto& v : out) v = std::sqrt(std::max<Real>(0, v));
    return out;
}

std::vector<Real> FormMeasures::fiber_linf(const declib::Form& e) const
{
    declib::Form d = e.copy();
    GEMINA_PETSC(VecPointwiseDivide(d.global_vec(), e.global_vec(), abs_measure_.global_vec()));
    GEMINA_PETSC(VecAbs(d.global_vec()));
    return by_component(d, rank_, true);
}

declib::Form FormMeasures::density(const declib::Form& u) const
{
    declib::Form d = u.copy();
    GEMINA_PETSC(VecPointwiseDivide(d.global_vec(), u.global_vec(), measure_.global_vec()));
    return d;
}

std::vector<Real> FormMeasures::component_max(const declib::Form& f) const { return by_component(f, rank_, true); }

std::vector<Real> FormMeasures::component_min(const declib::Form& f) const
{
    declib::Form g = f.copy();
    g.scale(-1);
    auto m = by_component(g, rank_, true);
    for (auto& v : m) v = -v;
    return m;
}

} // namespace gemina
