#include "gemina/discrete/face_mean.hpp"

#include <cmath>
#include <vector>

#include <petscmat.h>

#include "gemina/core/errors.hpp"

namespace gemina {

struct FaceMean::Impl {
    bool copy = false;     // operators on the reference manifold: copy the run's forms in and out
    declib::OpPtr avg;     // Cr -> Fr: |f| x the face mean of a density
    std::unique_ptr<declib::Form> ones, vol, den, c, f;
    Mat A = nullptr;       // mapped grids: the face mean as a sparse matrix (DecLib's operator is costly there)
    ~Impl()
    {
        if (A) MatDestroy(&A);
    }
};

namespace {

/// The face mean on the reference manifold assembled as a matrix: each face's two cells are read
/// off the means of the global cell index and of its square ((a + b) / 2 and (a^2 + b^2) / 2;
/// a == b on boundary faces), then the matrix is checked against the operator on a test field.
Mat assemble_mean(const declib::LinearOperator& avg, const declib::Form& vol, const declib::Form& den, declib::Form& c,
                  declib::Form& f)
{
    PetscInt c0 = 0, c1 = 0, f0 = 0, f1 = 0;
    PetscCallAbort(PETSC_COMM_WORLD, VecGetOwnershipRange(c.global_vec(), &c0, &c1));
    PetscCallAbort(PETSC_COMM_WORLD, VecGetOwnershipRange(f.global_vec(), &f0, &f1));
    const PetscInt nc = c1 - c0, nf = f1 - f0;
    std::vector<Real> s(static_cast<std::size_t>(nf)), q(static_cast<std::size_t>(nf));
    for (int pass = 0; pass < 2; ++pass) {
        PetscScalar* x = nullptr;
        PetscCallAbort(PETSC_COMM_WORLD, VecGetArray(c.global_vec(), &x));
        for (PetscInt k = 0; k < nc; ++k) {
            const Real g = static_cast<Real>(c0 + k);
            x[k] = pass == 0 ? g : g * g;
        }
        PetscCallAbort(PETSC_COMM_WORLD, VecRestoreArray(c.global_vec(), &x));
        PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseMult(c.global_vec(), c.global_vec(), vol.global_vec()));
        avg.apply(c, f);
        PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseDivide(f.global_vec(), f.global_vec(), den.global_vec()));
        const PetscScalar* y = nullptr;
        PetscCallAbort(PETSC_COMM_WORLD, VecGetArrayRead(f.global_vec(), &y));
        for (PetscInt k = 0; k < nf; ++k) (pass == 0 ? s : q)[static_cast<std::size_t>(k)] = PetscRealPart(y[k]);
        PetscCallAbort(PETSC_COMM_WORLD, VecRestoreArrayRead(f.global_vec(), &y));
    }
    PetscInt N = 0;
    PetscCallAbort(PETSC_COMM_WORLD, VecGetSize(c.global_vec(), &N));
    Mat A = nullptr;
    // The forms' vectors are Kokkos vectors: a Kokkos matrix multiplies them without host copies.
    PetscCallAbort(PETSC_COMM_WORLD, MatCreate(PetscObjectComm(reinterpret_cast<PetscObject>(c.global_vec())), &A));
    PetscCallAbort(PETSC_COMM_WORLD, MatSetSizes(A, nf, nc, PETSC_DETERMINE, PETSC_DETERMINE));
    PetscCallAbort(PETSC_COMM_WORLD, MatSetType(A, MATAIJKOKKOS));
    PetscCallAbort(PETSC_COMM_WORLD, MatSeqAIJSetPreallocation(A, 2, nullptr));
    PetscCallAbort(PETSC_COMM_WORLD, MatMPIAIJSetPreallocation(A, 2, nullptr, 2, nullptr));
    PetscCallAbort(PETSC_COMM_WORLD, MatSetOption(A, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE));
    for (PetscInt k = 0; k < nf; ++k) {
        const Real m = s[static_cast<std::size_t>(k)];
        const Real d = std::sqrt(std::max<Real>(0, q[static_cast<std::size_t>(k)] - m * m));
        const PetscInt row = f0 + k;
        const PetscInt a = static_cast<PetscInt>(std::llround(m - d)), b = static_cast<PetscInt>(std::llround(m + d));
        if (a < 0 || b >= N) throw Error("FaceMean: could not read a face's cells off the reference face mean");
        if (a == b) {
            const PetscScalar one = 1;
            PetscCallAbort(PETSC_COMM_WORLD, MatSetValues(A, 1, &row, 1, &a, &one, INSERT_VALUES));
        } else {
            const PetscInt cols[2] = {a, b};
            const PetscScalar half[2] = {0.5, 0.5};
            PetscCallAbort(PETSC_COMM_WORLD, MatSetValues(A, 1, &row, 2, cols, half, INSERT_VALUES));
        }
    }
    PetscCallAbort(PETSC_COMM_WORLD, MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
    PetscCallAbort(PETSC_COMM_WORLD, MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));
    // Check on a field that is not linear in the index.
    {
        PetscScalar* x = nullptr;
        PetscCallAbort(PETSC_COMM_WORLD, VecGetArray(c.global_vec(), &x));
        for (PetscInt k = 0; k < nc; ++k) x[k] = std::sin(0.37 * static_cast<Real>(c0 + k)) + 2;
        PetscCallAbort(PETSC_COMM_WORLD, VecRestoreArray(c.global_vec(), &x));
        Vec g = nullptr;
        PetscCallAbort(PETSC_COMM_WORLD, VecDuplicate(f.global_vec(), &g));
        PetscCallAbort(PETSC_COMM_WORLD, MatMult(A, c.global_vec(), g));
        PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseMult(c.global_vec(), c.global_vec(), vol.global_vec()));
        avg.apply(c, f);
        PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseDivide(f.global_vec(), f.global_vec(), den.global_vec()));
        PetscCallAbort(PETSC_COMM_WORLD, VecAXPY(g, -1, f.global_vec()));
        PetscReal err = 0;
        PetscCallAbort(PETSC_COMM_WORLD, VecNorm(g, NORM_INFINITY, &err));
        PetscCallAbort(PETSC_COMM_WORLD, VecDestroy(&g));
        if (err > 1e-12) {
            PetscCallAbort(PETSC_COMM_WORLD, MatDestroy(&A));
            throw Error("FaceMean: the assembled face mean does not match the reference operator");
        }
    }
    return A;
}

} // namespace

FaceMean::FaceMean(const DecContext& ctx, const declib::SpacePtr& U, const declib::SpacePtr& C,
                   const declib::SpacePtr& face, std::shared_ptr<const declib::InteriorScheme> scheme)
    : impl_(std::make_unique<Impl>())
{
    auto& m = *impl_;
    m.copy = ctx.mapped();
    const auto& ref = ctx.reference_manifold();
    const auto Ur = m.copy ? ref.space(U->type()) : U;
    const auto Cr = m.copy ? ref.space(C->type()) : C;
    const auto ip = declib::InteriorProduct::create(Ur, Cr, std::move(scheme));
    const auto Fr = ip->range();
    if (static_cast<std::size_t>(Fr->local_size()) != face->local_size())
        throw Error("FaceMean: the reference face space does not share the layout of the run's");
    // fix_left() holds its form by reference: keep it.
    m.ones = std::make_unique<declib::Form>(Ur->zeros());
    m.ones->fill(1);
    m.avg = ip->fix_left(*m.ones);
    m.vol = std::make_unique<declib::Form>(Cr->zeros());
    if (m.copy) {
        // Reference cell volumes (any positive weights give the arithmetic mean on interior faces).
        Real V = 1;
        for (int a = 0; a < ctx.dim(); ++a) V *= ctx.spacing(a);
        m.vol->fill(V);
    } else {
        m.vol->fill(0).axpy(1, ctx.cell_volumes());
    }
    m.den = std::make_unique<declib::Form>(Fr->zeros());
    m.avg->apply(*m.vol, *m.den);
    m.c = std::make_unique<declib::Form>(Cr->zeros());
    m.f = std::make_unique<declib::Form>(Fr->zeros());
    if (m.copy) m.A = assemble_mean(*m.avg, *m.vol, *m.den, *m.c, *m.f);
}

FaceMean::~FaceMean() = default;

void FaceMean::mean(const declib::Form& cell, declib::Form& face) const
{
    auto& m = *impl_;
    if (m.A) {
        PetscCallAbort(PETSC_COMM_WORLD, MatMult(m.A, cell.global_vec(), face.global_vec()));
        return;
    }
    PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseMult(m.c->global_vec(), m.vol->global_vec(), cell.global_vec()));
    {
        m.avg->apply(*m.c, face);
        PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseDivide(face.global_vec(), face.global_vec(), m.den->global_vec()));
    }
}

Mat FaceMean::assemble(MatType type) const
{
    auto& m = *impl_;
    Mat A = nullptr;
    if (m.A) {
        PetscCallAbort(PETSC_COMM_WORLD, MatConvert(m.A, type, MAT_INITIAL_MATRIX, &A));
        return A;
    }
    // diag(1 / den) avg diag(vol).
    A = m.avg->assemble(type);
    Vec r = nullptr;
    PetscCallAbort(PETSC_COMM_WORLD, VecDuplicate(m.den->global_vec(), &r));
    PetscCallAbort(PETSC_COMM_WORLD, VecCopy(m.den->global_vec(), r));
    PetscCallAbort(PETSC_COMM_WORLD, VecReciprocal(r));
    PetscCallAbort(PETSC_COMM_WORLD, MatDiagonalScale(A, r, m.vol->global_vec()));
    PetscCallAbort(PETSC_COMM_WORLD, VecDestroy(&r));
    return A;
}

void FaceMean::mean_transpose(const declib::Form& face, declib::Form& cell) const
{
    auto& m = *impl_;
    if (m.A) {
        PetscCallAbort(PETSC_COMM_WORLD, MatMultTranspose(m.A, face.global_vec(), cell.global_vec()));
        return;
    }
    PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseDivide(m.f->global_vec(), face.global_vec(), m.den->global_vec()));
    {
        m.avg->apply_transpose(*m.f, cell);
        PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseMult(cell.global_vec(), cell.global_vec(), m.vol->global_vec()));
    }
}

namespace {

class FaceMeanOperator final : public declib::LinearOperator {
public:
    FaceMeanOperator(const FaceMean& fm, declib::SpacePtr C, declib::SpacePtr F)
        : fm_(fm), C_(std::move(C)), F_(std::move(F))
    {
    }
    [[nodiscard]] const declib::SpacePtr& domain() const override { return C_; }
    [[nodiscard]] const declib::SpacePtr& range() const override { return F_; }
    void apply(const declib::Form& x, declib::Form& y) const override { fm_.mean(x, y); }
    void apply_transpose(const declib::Form& y, declib::Form& x) const override { fm_.mean_transpose(y, x); }
    [[nodiscard]] Mat assemble(MatType type) const override { return fm_.assemble(type); }
    [[nodiscard]] std::string name() const override { return "face mean"; }

private:
    const FaceMean& fm_;
    declib::SpacePtr C_, F_;
};

} // namespace

declib::OpPtr face_mean_operator(const FaceMean& fm, declib::SpacePtr C, declib::SpacePtr F)
{
    return std::make_shared<const FaceMeanOperator>(fm, std::move(C), std::move(F));
}

} // namespace gemina
