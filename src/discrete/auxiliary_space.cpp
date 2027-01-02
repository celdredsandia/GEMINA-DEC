#include "gemina/discrete/auxiliary_space.hpp"

#include <algorithm>
#include <array>
#include <memory>
#include <span>
#include <utility>
#include <vector>

#include <declib/manifold/discrete_manifold.hpp>
#include <declib/operators/exterior_derivative.hpp>

#include "gemina/core/errors.hpp"
#include "gemina/core/types.hpp"

namespace gemina {

bool auxiliary_space_available() noexcept
{
#if defined(PETSC_HAVE_HYPRE)
    return true;
#else
    return false;
#endif
}

namespace {

void check(PetscErrorCode ierr, const char* what)
{
    if (ierr) throw Error(std::string("auxiliary-space preconditioner: PETSc error in ") + what);
}

/// Hand @p x, which hypre reads in the set-up, to @p pc.
template <class T>
void keep(PC pc, const std::string& key, T x)
{
    auto object = reinterpret_cast<PetscObject>(x);
    check(PetscObjectCompose(reinterpret_cast<PetscObject>(pc), key.c_str(), object), "PetscObjectCompose");
    check(PetscObjectDereference(object), "PetscObjectDereference");
}

void set_default(const std::string& prefix, const char* name, const char* value)
{
    const std::string key = "-" + prefix + name;
    PetscBool set = PETSC_FALSE;
    check(PetscOptionsHasName(nullptr, nullptr, key.c_str(), &set), "PetscOptionsHasName");
    if (!set) check(PetscOptionsSetValue(nullptr, key.c_str(), value), "PetscOptionsSetValue");
}

} // namespace

void set_auxiliary_space_pc(PC pc, const declib::SpacePtr& space, int degree, const std::string& prefix)
{
    const auto& manifold = space->manifold();
    const int n = manifold.dimension();
    if (degree == n || !auxiliary_space_available()) {
        check(PCSetType(pc, PCJACOBI), "PCSetType");
        return;
    }
#if defined(PETSC_HAVE_HYPRE)
    const declib::Orientation o = space->type().orientation;
    check(PCSetType(pc, PCHYPRE), "PCSetType");
    check(PCHYPRESetType(pc, degree == 0 ? "boomeramg" : degree == 1 ? "ams" : "ads"), "PCHYPRESetType");
    if (degree == 0) {
        set_default(prefix, "pc_hypre_boomeramg_strong_threshold", n == 3 ? "0.5" : "0.25");
        set_default(prefix, "pc_hypre_boomeramg_relax_type_all", "symmetric-SOR/Jacobi");
        return;
    }
    const auto derivative = [&](int j) -> Mat {
        Mat d = declib::ExteriorDerivative::create(manifold.space(j, o))->assemble(MATAIJ);
        keep(pc, "gemina_derivative_" + std::to_string(j), d);
        return d;
    };
    check(PCHYPRESetDiscreteGradient(pc, derivative(0)), "PCHYPRESetDiscreteGradient");
    if (degree == 1) {
        // The constant fields along the axes, as 1-forms.
        std::array<Vec, 3> e{};
        for (int a = 0; a < n; ++a) {
            const declib::Form f = manifold.space(1, o)->from_function(
                [a](std::span<const Real>, std::span<Real> v) {
                    std::ranges::fill(v, 0);
                    v[static_cast<std::size_t>(a)] = 1;
                },
                declib::FieldKind::OneForm);
            Vec& v = e[static_cast<std::size_t>(a)];
            check(VecDuplicate(f.global_vec(), &v), "VecDuplicate");
            check(VecCopy(f.global_vec(), v), "VecCopy");
            keep(pc, "gemina_edges_" + std::to_string(a), v);
        }
        check(PCHYPRESetEdgeConstantVectors(pc, e[0], e[1], e[2]), "PCHYPRESetEdgeConstantVectors");
        return;
    }
    check(PCHYPRESetDiscreteCurl(pc, derivative(1)), "PCHYPRESetDiscreteCurl");
    // The vertices, as the array of a vector with one block per vertex.
    std::vector<PetscScalar> x;
    PetscInt local = 0;
    Vec all = nullptr;
    for (int a = 0; a < n; ++a) {
        const declib::Form f = manifold.space(0, o)->from_function(
            [a](std::span<const Real> q, std::span<Real> v) { v[0] = q[static_cast<std::size_t>(a)]; });
        if (!all) {
            check(VecGetLocalSize(f.global_vec(), &local), "VecGetLocalSize");
            x.resize(static_cast<std::size_t>(local * n));
            check(VecCreateMPIWithArray(PetscObjectComm(reinterpret_cast<PetscObject>(pc)), n, local * n, PETSC_DETERMINE, x.data(), &all),
                  "VecCreateMPIWithArray");
        }
        check(VecStrideScatter(f.global_vec(), a, all, INSERT_VALUES), "VecStrideScatter");
    }
    check(VecDestroy(&all), "VecDestroy");
    check(PCSetCoordinates(pc, n, local, x.data()), "PCSetCoordinates");
#else
    (void)prefix;
#endif
}

namespace {

/// max_i diag(a)_i / diag(b)_i
Real largest_ratio(Mat a, const declib::OpPtr& b)
{
    Mat m = b->assemble(MATAIJ);
    Vec x = nullptr, y = nullptr;
    check(MatCreateVecs(a, &x, &y), "MatCreateVecs");
    check(MatGetDiagonal(a, x), "MatGetDiagonal");
    check(MatGetDiagonal(m, y), "MatGetDiagonal");
    check(VecPointwiseDivide(x, x, y), "VecPointwiseDivide");
    PetscReal r = 0;
    check(VecMax(x, nullptr, &r), "VecMax");
    check(VecDestroy(&x), "VecDestroy");
    check(VecDestroy(&y), "VecDestroy");
    check(MatDestroy(&m), "MatDestroy");
    return r;
}

class AuxiliarySpaceInverse final : public declib::LinearOperator {
public:
    AuxiliarySpaceInverse(const declib::OpPtr& A, const std::string& prefix, const declib::OpPtr& mass) : space_(A->domain())
    {
        const MPI_Comm comm = PetscObjectComm(reinterpret_cast<PetscObject>(space_->zeros().global_vec()));
        Mat m = A->assemble(MATAIJ);
        check(MatSetOption(m, MAT_SPD, PETSC_TRUE), "MatSetOption");
        check(PCCreate(comm, &pc_), "PCCreate");
        check(PCSetOptionsPrefix(pc_, prefix.c_str()), "PCSetOptionsPrefix");
        check(PCSetOperators(pc_, m, m), "PCSetOperators");
        if (mass && largest_ratio(m, mass) < 100) check(PCSetType(pc_, PCJACOBI), "PCSetType");
        else set_auxiliary_space_pc(pc_, space_, space_->type().degree, prefix);
        check(MatDestroy(&m), "MatDestroy");
        check(PCSetFromOptions(pc_), "PCSetFromOptions");
        check(PCSetUp(pc_), "PCSetUp");
    }
    ~AuxiliarySpaceInverse() override { (void)PCDestroy(&pc_); }
    AuxiliarySpaceInverse(const AuxiliarySpaceInverse&) = delete;
    AuxiliarySpaceInverse& operator=(const AuxiliarySpaceInverse&) = delete;

    [[nodiscard]] const declib::SpacePtr& domain() const override { return space_; }
    [[nodiscard]] const declib::SpacePtr& range() const override { return space_; }
    void apply(const declib::Form& x, declib::Form& y) const override { check(PCApply(pc_, x.global_vec(), y.global_vec()), "PCApply"); }
    void apply_transpose(const declib::Form& y, declib::Form& x) const override { apply(y, x); } // symmetric
    [[nodiscard]] Mat assemble(MatType) const override { throw Error("auxiliary-space preconditioner: no matrix"); }
    [[nodiscard]] std::string name() const override { return "auxiliary-space inverse"; }

private:
    declib::SpacePtr space_;
    PC pc_ = nullptr;
};

} // namespace

declib::OpPtr auxiliary_space_inverse(const declib::OpPtr& A, const std::string& prefix, const declib::OpPtr& mass)
{
    return std::make_shared<AuxiliarySpaceInverse>(A, prefix, mass);
}

} // namespace gemina
