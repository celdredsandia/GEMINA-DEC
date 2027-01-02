#include "gemina/models/hodge_preconditioner.hpp"

#include <algorithm>
#include <array>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include <declib/forms/multi_form.hpp>
#include <declib/operators/exterior_derivative.hpp>

#include "gemina/core/errors.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/discrete/hodge_options.hpp"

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

PetscErrorCode destroy(Mat* x) { return MatDestroy(x); }
PetscErrorCode destroy(Vec* x) { return VecDestroy(x); }
PetscErrorCode destroy(KSP* x) { return KSPDestroy(x); }

/// An owned PETSc object.
template <class T>
class Owned {
public:
    Owned() = default;
    explicit Owned(T x) : x_(x) {}
    ~Owned()
    {
        if (x_) (void)destroy(&x_);
    }
    Owned(Owned&& o) noexcept : x_(std::exchange(o.x_, nullptr)) {}
    Owned& operator=(Owned&& o) noexcept
    {
        std::swap(x_, o.x_);
        return *this;
    }
    operator T() const { return x_; } // NOLINT(google-explicit-constructor)
    T* out() { return &x_; }

private:
    T x_ = nullptr;
};

/// The product A x = a (first x) + b (D^T (second x)) or a (first x) + (second x): a block H of the star of the problem.
struct Block {
    Mat first = nullptr, second = nullptr, d = nullptr; // of the problem's matrix, or owned by the preconditioner
    PetscScalar a = 1, b = 1;
    Owned<Mat> shell, low;
    Owned<Vec> w, z, rhs, x;
    Owned<KSP> ksp;
};

PetscErrorCode multiply(Mat A, Vec x, Vec y)
{
    Block* h = nullptr;
    PetscFunctionBeginUser;
    PetscCall(MatShellGetContext(A, &h));
    PetscCall(MatMult(h->first, x, y));
    PetscCall(VecScale(y, h->a));
    if (h->d) {
        PetscCall(MatMult(h->second, x, h->w));
        PetscCall(MatMultTranspose(h->d, h->w, h->z));
        PetscCall(VecAXPY(y, h->b, h->z));
    } else if (h->second) {
        PetscCall(MatMult(h->second, x, h->z));
        PetscCall(VecAXPY(y, h->b, h->z));
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}

struct Preconditioner {
    std::array<Block, 2> blocks;
    std::array<IS, 2> rows{}; // of the nest
    Owned<Mat> d, mass;
    std::vector<Owned<Mat>> derivatives;
    std::vector<Owned<Vec>> edges;
};

PetscErrorCode apply(PC pc, Vec r, Vec y)
{
    Preconditioner* p = nullptr;
    PetscFunctionBeginUser;
    PetscCall(PCShellGetContext(pc, &p));
    for (std::size_t i = 0; i < 2; ++i) {
        Block& h = p->blocks[i];
        PetscCall(VecISCopy(r, p->rows[i], SCATTER_REVERSE, h.rhs));
        PetscCall(KSPSolve(h.ksp, h.rhs, h.x));
        PetscCall(VecISCopy(y, p->rows[i], SCATTER_FORWARD, h.x));
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode destroy_context(PC pc)
{
    Preconditioner* p = nullptr;
    PetscFunctionBeginUser;
    PetscCall(PCShellGetContext(pc, &p));
    delete p;
    PetscFunctionReturn(PETSC_SUCCESS);
}

/// D^T M D for a sparse M.
Owned<Mat> triple(Mat d, Mat m)
{
    Owned<Mat> out;
    check(MatPtAP(m, d, MAT_INITIAL_MATRIX, PETSC_DEFAULT, out.out()), "MatPtAP");
    return out;
}

/// min_i diag(a)_i / diag(b)_i
Real smallest_ratio(Mat a, Mat b)
{
    Owned<Vec> x, y;
    check(MatCreateVecs(a, x.out(), y.out()), "MatCreateVecs");
    check(MatGetDiagonal(a, x), "MatGetDiagonal");
    check(MatGetDiagonal(b, y), "MatGetDiagonal");
    check(VecPointwiseDivide(x, x, y), "VecPointwiseDivide");
    PetscReal r = 0;
    check(VecMin(x, nullptr, &r), "VecMin");
    return r;
}

/// The global indices of the essential values of @p space. Owned by the caller.
IS essential(const declib::SpacePtr& space) { return declib::MultiFormSpace::create({space}, {"form"})->essential_is(); }

/// Rows and columns of the essential values of @p space: those of the identity.
void eliminate(Mat A, const declib::SpacePtr& space)
{
    IS is = essential(space);
    check(MatZeroRowsColumnsIS(A, is, 1, nullptr, nullptr), "MatZeroRowsColumnsIS");
    check(ISDestroy(&is), "ISDestroy");
}

void set_default(const std::string& prefix, const char* name, const char* value)
{
    const std::string key = "-" + prefix + name;
    PetscBool set = PETSC_FALSE;
    check(PetscOptionsHasName(nullptr, nullptr, key.c_str(), &set), "PetscOptionsHasName");
    if (!set) check(PetscOptionsSetValue(nullptr, key.c_str(), value), "PetscOptionsSetValue");
}

/// The hypre method for D^T M D + M on the forms of degree @p degree.
void set_space_pc(Preconditioner& p, KSP ksp, const declib::SpacePtr& space, int degree, const std::string& prefix)
{
    const auto& manifold = space->manifold();
    const int n = manifold.dimension();
    PC pc = nullptr;
    check(KSPGetPC(ksp, &pc), "KSPGetPC");
    if (degree == n) {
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
        p.derivatives.emplace_back(declib::ExteriorDerivative::create(manifold.space(j, o))->assemble(MATAIJ));
        return p.derivatives.back();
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
            Owned<Vec> v;
            check(VecDuplicate(f.global_vec(), v.out()), "VecDuplicate");
            check(VecCopy(f.global_vec(), v), "VecCopy");
            e[static_cast<std::size_t>(a)] = v;
            p.edges.push_back(std::move(v));
        }
        check(PCHYPRESetEdgeConstantVectors(pc, e[0], e[1], e[2]), "PCHYPRESetEdgeConstantVectors");
        return;
    }
    check(PCHYPRESetDiscreteCurl(pc, derivative(1)), "PCHYPRESetDiscreteCurl");
    // The vertices, as the array of a vector with one block per vertex.
    std::vector<PetscScalar> x;
    PetscInt local = 0;
    Owned<Vec> all;
    for (int a = 0; a < n; ++a) {
        const declib::Form f = manifold.space(0, o)->from_function(
            [a](std::span<const Real> q, std::span<Real> v) { v[0] = q[static_cast<std::size_t>(a)]; });
        if (!all) {
            check(VecGetLocalSize(f.global_vec(), &local), "VecGetLocalSize");
            x.resize(static_cast<std::size_t>(local * n));
            check(VecCreateMPIWithArray(PetscObjectComm(reinterpret_cast<PetscObject>(pc)), n, local * n, PETSC_DETERMINE, x.data(), all.out()),
                  "VecCreateMPIWithArray");
        }
        check(VecStrideScatter(f.global_vec(), a, all, INSERT_VALUES), "VecStrideScatter");
    }
    check(PCSetCoordinates(pc, n, local, x.data()), "PCSetCoordinates");
#else
    (void)p, (void)prefix;
#endif
}

} // namespace

void set_auxiliary_space_preconditioner(KSP ksp, const HodgeProblem& problem, const declib::HodgeOptions& low, const std::string& uname)
{
    if (!auxiliary_space_available()) throw Error("the auxiliary-space preconditioner needs PETSc with hypre");
    const MPI_Comm comm = PetscObjectComm(reinterpret_cast<PetscObject>(ksp));
    Mat K = nullptr;
    check(KSPGetOperators(ksp, &K, nullptr), "KSPGetOperators");
    PetscInt nr = 0, nc = 0;
    Mat** k = nullptr;
    check(MatNestGetSubMats(K, &nr, &nc, &k), "MatNestGetSubMats");
    if (nr != 2 || nc != 2) throw Error("the auxiliary-space preconditioner needs the blocks of the mixed formulation");

    const int degree = problem.degree();
    const declib::MultiSpacePtr X = problem.mixed_space();
    const declib::SpacePtr &S = X->component(0), &V = X->component(1);
    auto p = std::make_unique<Preconditioner>();
    check(MatNestGetISs(K, p->rows.data(), nullptr), "MatNestGetISs");

    // The sparse blocks.
    const auto sparse_mass = [&](int j, const declib::SpacePtr& space) {
        return Owned<Mat>(mass_matrix(space, problem.on_solved_complex(low), problem.materials()[j])->assemble(MATAIJ));
    };
    const Owned<Mat> m = sparse_mass(degree, problem.plain_space());
    p->blocks[0].low = sparse_mass(degree - 1, problem.low_space());
    p->d = Owned<Mat>(declib::ExteriorDerivative::create(problem.low_space())->assemble(MATAIJ));
    Owned<Mat> low_stiffness = triple(p->d, m), stiffness;
    Real lowest = smallest_ratio(low_stiffness, p->blocks[0].low);
    if (problem.high_space()) {
        const Owned<Mat> du(declib::ExteriorDerivative::create(problem.plain_space())->assemble(MATAIJ));
        stiffness = triple(du, sparse_mass(degree + 1, problem.high_space()));
        lowest = std::min(lowest, smallest_ratio(stiffness, m));
    }
    // The diagonal ratios are about 1 / h^2, so this is about 1 / L^2, the lowest eigenvalue.
    const Real cells = static_cast<Real>(std::ranges::max(problem.context().cells()));
    const Real alpha = lowest / (cells * cells);
    check(MatAXPY(p->blocks[0].low, 1 / alpha, low_stiffness, DIFFERENT_NONZERO_PATTERN), "MatAXPY");
    check(MatDuplicate(m, MAT_COPY_VALUES, p->blocks[1].low.out()), "MatDuplicate");
    check(MatScale(p->blocks[1].low, alpha), "MatScale");
    if (stiffness) check(MatAXPY(p->blocks[1].low, 1, stiffness, DIFFERENT_NONZERO_PATTERN), "MatAXPY");
    eliminate(p->blocks[0].low, S);
    eliminate(p->blocks[1].low, V);

    // The blocks of the star itself, by products with the matrices of the system.
    p->mass = Owned<Mat>(problem.mass_operator(degree, V)->assemble(MATAIJ));
    eliminate(p->mass, V);
    {
        declib::Form left = V->zeros(), right = S->zeros();
        left.fill(1);
        right.fill(1);
        for (auto& [form, space] : {std::pair{&left, V}, std::pair{&right, S}}) {
            IS is = essential(space);
            check(VecISSet(form->global_vec(), is, 0), "VecISSet");
            check(ISDestroy(&is), "ISDestroy");
        }
        check(MatDiagonalScale(p->d, left.global_vec(), right.global_vec()), "MatDiagonalScale");
    }
    Block &h0 = p->blocks[0], &h1 = p->blocks[1];
    h0.first = k[0][0];
    h0.second = k[1][0];
    h0.d = p->d;
    h0.b = 1 / alpha;
    check(MatCreateVecs(h0.second, h0.z.out(), h0.w.out()), "MatCreateVecs");
    h1.first = p->mass;
    h1.a = alpha;
    h1.second = problem.high_space() ? k[1][1] : nullptr;
    check(MatCreateVecs(h0.second, nullptr, h1.z.out()), "MatCreateVecs");

    const char* pre = nullptr;
    check(KSPGetOptionsPrefix(ksp, &pre), "KSPGetOptionsPrefix");
    PC pc = nullptr;
    check(KSPGetPC(ksp, &pc), "KSPGetPC");
    for (int i = 0; i < 2; ++i) {
        Block& h = p->blocks[static_cast<std::size_t>(i)];
        PetscInt n = 0, N = 0;
        check(MatGetLocalSize(h.low, &n, nullptr), "MatGetLocalSize");
        check(MatGetSize(h.low, &N, nullptr), "MatGetSize");
        check(VecDuplicate(h.z, h.x.out()), "VecDuplicate");
        check(VecDuplicate(h.z, h.rhs.out()), "VecDuplicate");
        check(MatCreateShell(comm, n, n, N, N, &h, h.shell.out()), "MatCreateShell");
        check(MatShellSetOperation(h.shell, MATOP_MULT, reinterpret_cast<PetscErrorCodeFn*>(multiply)), "MatShellSetOperation");
        VecType type = nullptr; // that of the system's matrices, which may need it
        check(VecGetType(h.z, &type), "VecGetType");
        check(MatShellSetVecType(h.shell, type), "MatShellSetVecType");
        check(MatSetOption(h.low, MAT_SPD, PETSC_TRUE), "MatSetOption");
        check(KSPCreate(comm, h.ksp.out()), "KSPCreate");
        const std::string prefix = std::string(pre ? pre : "") + "space_" + (i == 0 ? std::string("sigma") : uname) + "_";
        check(KSPSetOptionsPrefix(h.ksp, prefix.c_str()), "KSPSetOptionsPrefix");
        check(KSPSetOperators(h.ksp, h.shell, h.low), "KSPSetOperators");
        check(KSPSetType(h.ksp, KSPCG), "KSPSetType");
        check(KSPSetTolerances(h.ksp, 1e-3, PETSC_DEFAULT, PETSC_DEFAULT, 1000), "KSPSetTolerances");
        set_space_pc(*p, h.ksp, i == 0 ? S : V, degree - 1 + i, prefix);
        check(KSPSetFromOptions(h.ksp), "KSPSetFromOptions");
        check(PetscObjectCompose(reinterpret_cast<PetscObject>(pc), ("gemina_block_" + std::to_string(i)).c_str(),
                                 reinterpret_cast<PetscObject>(static_cast<KSP>(h.ksp))),
              "PetscObjectCompose");
        check(KSPSetUp(h.ksp), "KSPSetUp");
    }
    check(PCSetType(pc, PCSHELL), "PCSetType");
    check(PCShellSetName(pc, "auxiliary spaces of the Hodge Laplacian"), "PCShellSetName");
    check(PCShellSetContext(pc, p.release()), "PCShellSetContext");
    check(PCShellSetApply(pc, apply), "PCShellSetApply");
    check(PCShellSetDestroy(pc, destroy_context), "PCShellSetDestroy");
}

} // namespace gemina
