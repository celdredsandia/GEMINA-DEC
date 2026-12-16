#include "gemina/system/point_nodes.hpp"

#include <petscmat.h>
#include <petscvec.h>

#include <numeric>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr, const char* what)
{
    if (ierr) throw Error(std::string("point nodes: PETSc error in ") + what);
}

struct Read {
    Vec v;
    const PetscScalar* a = nullptr;
    explicit Read(const declib::Form& f) : v(f.global_vec()) { check(VecGetArrayRead(v, &a), "VecGetArrayRead"); }
    ~Read() { VecRestoreArrayRead(v, &a); }
};

struct Write {
    Vec v;
    PetscScalar* a = nullptr;
    explicit Write(declib::Form& f) : v(f.global_vec()) { check(VecGetArray(v, &a), "VecGetArray"); }
    ~Write() { VecRestoreArray(v, &a); }
};

PetscInt local_size(const declib::Form& f)
{
    PetscInt n;
    check(VecGetLocalSize(f.global_vec(), &n), "VecGetLocalSize");
    return n;
}

/// The shared part of the nodes of one kernel: the point it last ran at, its outputs and Jacobians.
struct PointBlock {
    std::string name;
    std::vector<declib::SpacePtr> in_spaces, out_spaces;
    std::vector<int> ib, ob, ioff, ooff;
    int nin = 0, nout = 0;
    std::shared_ptr<const PointKernel> kernel;
    mutable PetscInt entries = 0;
    mutable std::vector<std::unique_ptr<declib::Form>> out;
    PointJacobians mode = PointJacobians::Cached;
    bool piecewise = false;
    // The input values at the point, entry by entry: a new vector at every new point, so that
    // derivatives taken at an earlier point keep theirs.
    mutable std::shared_ptr<const std::vector<Real>> xin;
    // Cached Jacobians, per input s: entries x nout x ib[s]; null until asked.
    mutable std::vector<std::shared_ptr<const std::vector<Real>>> jac;
    mutable std::vector<PetscObjectId> ids;
    mutable std::vector<PetscObjectState> states;
    mutable bool ready = false;

    [[nodiscard]] MPI_Comm comm() const { return PetscObjectComm(reinterpret_cast<PetscObject>(out.at(0)->global_vec())); }

    void gather(const std::vector<const declib::Form*>& x) const
    {
        entries = ib[0] > 0 ? local_size(*x[0]) / ib[0] : 0;
        auto values = std::make_shared<std::vector<Real>>(static_cast<std::size_t>(entries * nin), 0);
        auto& xv = *values;
        for (std::size_t j = 0; j < x.size(); ++j) {
            if (local_size(*x[j]) != entries * ib[j])
                throw Error(name + ": input " + std::to_string(j) + " has " + std::to_string(local_size(*x[j])) +
                            " local values, not " + std::to_string(entries * ib[j]));
            Read r(*x[j]);
            for (PetscInt e = 0; e < entries; ++e)
                for (int c = 0; c < ib[j]; ++c)
                    xv[static_cast<std::size_t>(e * nin + ioff[j] + c)] = PetscRealPart(r.a[e * ib[j] + c]);
        }
        xin = std::move(values);
    }

    void update(const std::vector<const declib::Form*>& x) const
    {
        // Decide on all ranks together: a rank-local skip would desynchronize later ghost exchanges.
        int stale = !ready || ids.size() != x.size();
        std::vector<PetscObjectId> now(x.size());
        std::vector<PetscObjectState> st(x.size());
        for (std::size_t i = 0; i < x.size(); ++i) {
            check(PetscObjectGetId(reinterpret_cast<PetscObject>(x[i]->global_vec()), &now[i]), "PetscObjectGetId");
            st[i] = x[i]->state();
            if (!stale && (now[i] != ids[i] || st[i] != states[i])) stale = 1;
        }
        MPI_Allreduce(MPI_IN_PLACE, &stale, 1, MPI_INT, MPI_LOR, comm());
        if (!stale) return;
        gather(x);
        std::vector<Real> y(static_cast<std::size_t>(nout));
        {
            std::vector<std::unique_ptr<Write>> w;
            for (auto& f : out) {
                if (local_size(*f) != entries * ob[w.size()])
                    throw Error(name + ": output " + std::to_string(w.size()) + " does not have one block per entry");
                w.push_back(std::make_unique<Write>(*f));
            }
            for (PetscInt e = 0; e < entries; ++e) {
                kernel->eval(e, &(*xin)[static_cast<std::size_t>(e * nin)], y.data());
                for (std::size_t o = 0; o < out.size(); ++o)
                    for (int r = 0; r < ob[o]; ++r) w[o]->a[e * ob[o] + r] = y[static_cast<std::size_t>(ooff[o] + r)];
            }
        }
        jac.assign(in_spaces.size(), {});
        ids = std::move(now);
        states = std::move(st);
        ready = true;
    }

    /// The Jacobian of every output in input @p s at @p x (computed once per point).
    std::shared_ptr<const std::vector<Real>> jacobian(std::size_t s, const std::vector<const declib::Form*>& x) const
    {
        update(x);
        if (jac[s]) return jac[s];
        const int m = ib[s];
        auto J = std::make_shared<std::vector<Real>>(static_cast<std::size_t>(entries * nout * m), 0);
        std::vector<Dual> in(static_cast<std::size_t>(nin)), y(static_cast<std::size_t>(nout));
        for (PetscInt e = 0; e < entries; ++e)
            for (int c = 0; c < m; ++c) {
                seed_dual(*xin, e, in, s, nullptr, c);
                kernel->eval(e, in.data(), y.data());
                for (int r = 0; r < nout; ++r)
                    (*J)[static_cast<std::size_t>((e * nout + r) * m + c)] = y[static_cast<std::size_t>(r)].d;
            }
        jac[s] = J;
        return J;
    }

    /// The Dual inputs of entry @p e at the point @p xv, with direction @p a in input @p s (the unit
    /// vector @p unit of the entry when @p a is null).
    void seed_dual(const std::vector<Real>& xv, PetscInt e, std::vector<Dual>& in, std::size_t s, const PetscScalar* a,
                   int unit) const
    {
        for (int i = 0; i < nin; ++i) in[static_cast<std::size_t>(i)] = Dual(xv[static_cast<std::size_t>(e * nin + i)]);
        if (a)
            for (int c = 0; c < ib[s]; ++c) in[static_cast<std::size_t>(ioff[s] + c)].d = PetscRealPart(a[e * ib[s] + c]);
        else
            in[static_cast<std::size_t>(ioff[s] + unit)].d = 1;
    }

    /// The HyperDual inputs of entry @p e at the point, with directions @p a (input s) and @p b (input t).
    void seed(PetscInt e, std::vector<HyperDual>& in, std::size_t s, const PetscScalar* a, std::size_t t,
              const PetscScalar* b, int unit) const
    {
        for (int i = 0; i < nin; ++i) in[static_cast<std::size_t>(i)] = HyperDual((*xin)[static_cast<std::size_t>(e * nin + i)]);
        for (int c = 0; c < ib[s]; ++c) in[static_cast<std::size_t>(ioff[s] + c)].a = PetscRealPart(a[e * ib[s] + c]);
        if (b)
            for (int c = 0; c < ib[t]; ++c) in[static_cast<std::size_t>(ioff[t] + c)].b = PetscRealPart(b[e * ib[t] + c]);
        else
            in[static_cast<std::size_t>(ioff[t] + unit)].b = 1;
    }
};

/// d(output o)/d(input s) at a point: a dense block per entry, cached at the point (shared with the
/// other outputs) or computed on the fly from the input values at the point.
class PointJacobian final : public declib::LinearOperator {
public:
    PointJacobian(std::shared_ptr<const PointBlock> b, std::size_t o, std::size_t s,
                  std::shared_ptr<const std::vector<Real>> J, std::shared_ptr<const std::vector<Real>> x)
        : b_(std::move(b)), o_(o), s_(s), entries_(b_->entries), J_(std::move(J)), x_(std::move(x))
    {
    }
    [[nodiscard]] const declib::SpacePtr& domain() const override { return b_->in_spaces[s_]; }
    [[nodiscard]] const declib::SpacePtr& range() const override { return b_->out_spaces[o_]; }
    void apply(const declib::Form& v, declib::Form& y) const override
    {
        const PointBlock& b = *b_;
        const int m = b.ib[s_], r = b.ob[o_], off = b.ooff[o_];
        Read a(v);
        Write w(y);
        if (J_) {
            const auto& J = *J_;
            for (PetscInt e = 0; e < entries_; ++e)
                for (int i = 0; i < r; ++i) {
                    Real sum = 0;
                    for (int c = 0; c < m; ++c)
                        sum += J[static_cast<std::size_t>((e * b.nout + off + i) * m + c)] * PetscRealPart(a.a[e * m + c]);
                    w.a[e * r + i] = sum;
                }
            return;
        }
        std::vector<Dual> in(static_cast<std::size_t>(b.nin)), out(static_cast<std::size_t>(b.nout));
        for (PetscInt e = 0; e < entries_; ++e) {
            b.seed_dual(*x_, e, in, s_, a.a, 0);
            b.kernel->eval(e, in.data(), out.data());
            for (int i = 0; i < r; ++i) w.a[e * r + i] = out[static_cast<std::size_t>(off + i)].d;
        }
    }
    void apply_transpose(const declib::Form& y, declib::Form& v) const override
    {
        const PointBlock& b = *b_;
        const int m = b.ib[s_], r = b.ob[o_], off = b.ooff[o_];
        Read a(y);
        Write w(v);
        std::vector<Dual> in(static_cast<std::size_t>(b.nin)), out(static_cast<std::size_t>(b.nout));
        for (PetscInt e = 0; e < entries_; ++e)
            for (int c = 0; c < m; ++c) {
                Real sum = 0;
                if (J_) {
                    for (int i = 0; i < r; ++i)
                        sum += (*J_)[static_cast<std::size_t>((e * b.nout + off + i) * m + c)] * PetscRealPart(a.a[e * r + i]);
                } else {
                    b.seed_dual(*x_, e, in, s_, nullptr, c);
                    b.kernel->eval(e, in.data(), out.data());
                    for (int i = 0; i < r; ++i) sum += out[static_cast<std::size_t>(off + i)].d * PetscRealPart(a.a[e * r + i]);
                }
                w.a[e * m + c] = sum;
            }
    }
    [[nodiscard]] std::string name() const override { return "derivative of " + b_->name; }
    /// A block diagonal matrix: entry e of the range reads entry e of the domain.
    [[nodiscard]] Mat assemble(MatType type) const override
    {
        const PointBlock& b = *b_;
        const int m = b.ib[s_], r = b.ob[o_], off = b.ooff[o_];
        Vec yv = b.out[o_]->global_vec();
        PetscInt r0 = 0, c0 = 0, nr = 0, nc = 0;
        check(VecGetOwnershipRange(yv, &r0, nullptr), "VecGetOwnershipRange");
        check(VecGetLocalSize(yv, &nr), "VecGetLocalSize");
        declib::Form probe = b.in_spaces[s_]->zeros();
        check(VecGetOwnershipRange(probe.global_vec(), &c0, nullptr), "VecGetOwnershipRange");
        check(VecGetLocalSize(probe.global_vec(), &nc), "VecGetLocalSize");
        Mat A = nullptr;
        check(MatCreate(PetscObjectComm(reinterpret_cast<PetscObject>(yv)), &A), "MatCreate");
        check(MatSetSizes(A, nr, nc, PETSC_DETERMINE, PETSC_DETERMINE), "MatSetSizes");
        check(MatSetType(A, type), "MatSetType");
        check(MatSeqAIJSetPreallocation(A, m, nullptr), "MatSeqAIJSetPreallocation");
        check(MatMPIAIJSetPreallocation(A, m, nullptr, 0, nullptr), "MatMPIAIJSetPreallocation");
        std::vector<PetscInt> cols(static_cast<std::size_t>(m));
        std::vector<PetscScalar> vals(static_cast<std::size_t>(m));
        std::vector<Dual> in(static_cast<std::size_t>(b.nin)), out(static_cast<std::size_t>(b.nout));
        std::vector<Real> block(static_cast<std::size_t>(r * m));
        for (PetscInt e = 0; e < entries_; ++e) {
            for (int c = 0; c < m; ++c) {
                if (J_) {
                    for (int i = 0; i < r; ++i)
                        block[static_cast<std::size_t>(i * m + c)] = (*J_)[static_cast<std::size_t>((e * b.nout + off + i) * m + c)];
                } else {
                    b.seed_dual(*x_, e, in, s_, nullptr, c);
                    b.kernel->eval(e, in.data(), out.data());
                    for (int i = 0; i < r; ++i) block[static_cast<std::size_t>(i * m + c)] = out[static_cast<std::size_t>(off + i)].d;
                }
                cols[static_cast<std::size_t>(c)] = c0 + e * m + c;
            }
            for (int i = 0; i < r; ++i) {
                const PetscInt row = r0 + e * r + i;
                for (int c = 0; c < m; ++c) vals[static_cast<std::size_t>(c)] = block[static_cast<std::size_t>(i * m + c)];
                check(MatSetValues(A, 1, &row, m, cols.data(), vals.data(), INSERT_VALUES), "MatSetValues");
            }
        }
        check(MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY), "MatAssemblyBegin");
        check(MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY), "MatAssemblyEnd");
        return A;
    }

private:
    std::shared_ptr<const PointBlock> b_;
    std::size_t o_, s_;
    PetscInt entries_ = 0;
    std::shared_ptr<const std::vector<Real>> J_, x_; // J_ when cached, else the input values x_
};

/// Output @c o of a PointBlock.
class PointNode final : public declib::NaryOperator {
public:
    PointNode(std::shared_ptr<const PointBlock> b, std::size_t o) : b_(std::move(b)), o_(o) {}

    [[nodiscard]] int num_inputs() const noexcept override { return static_cast<int>(b_->in_spaces.size()); }
    [[nodiscard]] const declib::SpacePtr& input(int s) const override { return b_->in_spaces.at(static_cast<std::size_t>(s)); }
    [[nodiscard]] const declib::SpacePtr& range() const noexcept override { return b_->out_spaces[o_]; }

    void apply(const std::vector<const declib::Form*>& x, declib::Form& y) const override
    {
        b_->update(x);
        check(VecCopy(b_->out[o_]->global_vec(), y.global_vec()), "VecCopy");
    }

    [[nodiscard]] bool has_exact_derivative(int) const noexcept override { return !b_->piecewise; }
    [[nodiscard]] bool has_piecewise_derivative(int) const noexcept override { return true; }
    [[nodiscard]] declib::OpPtr piecewise_derivative(int s, const std::vector<const declib::Form*>& x) const override
    {
        return jacobian(s, x);
    }
    /// The derivative of the active branch also stands for the approximate derivative.
    [[nodiscard]] declib::OpPtr approximate_derivative(int s, const std::vector<const declib::Form*>& x) const override
    {
        return jacobian(s, x);
    }
    [[nodiscard]] declib::OpPtr derivative(int s, const std::vector<const declib::Form*>& x) const override
    {
        if (b_->piecewise)
            throw declib::TypeError(name() + ": the kernel branches on its values; only the derivative of the active "
                                             "branch (Linearization::Piecewise) exists");
        return jacobian(s, x);
    }

    /// The Jacobian of the output in input @p s at @p x (exact, or of the active branch).
    [[nodiscard]] declib::OpPtr jacobian(int s, const std::vector<const declib::Form*>& x) const
    {
        const auto ss = static_cast<std::size_t>(s);
        if (b_->mode == PointJacobians::Cached)
            return std::make_shared<const PointJacobian>(b_, o_, ss, b_->jacobian(ss, x), nullptr);
        b_->update(x);
        return std::make_shared<const PointJacobian>(b_, o_, ss, nullptr, b_->xin);
    }

    [[nodiscard]] bool has_second_derivative(int, int) const noexcept override { return true; }

    void apply_second_derivative(int s, int t, const std::vector<const declib::Form*>& x, const declib::Form& v,
                                 const declib::Form& u, declib::Form& y) const override
    {
        const PointBlock& b = *b_;
        b.update(x);
        std::vector<HyperDual> in(static_cast<std::size_t>(b.nin)), out(static_cast<std::size_t>(b.nout));
        Read av(v), au(u);
        Write w(y);
        for (PetscInt e = 0; e < b.entries; ++e) {
            b.seed(e, in, static_cast<std::size_t>(s), av.a, static_cast<std::size_t>(t), au.a, 0);
            b.kernel->eval(e, in.data(), out.data());
            for (int r = 0; r < b.ob[o_]; ++r) w.a[e * b.ob[o_] + r] = out[static_cast<std::size_t>(b.ooff[o_] + r)].ab;
        }
    }

    void apply_second_derivative_transpose(int s, int t, const std::vector<const declib::Form*>& x,
                                           const declib::Form& v, const declib::Form& wt, declib::Form& z) const override
    {
        const PointBlock& b = *b_;
        b.update(x);
        const auto ts = static_cast<std::size_t>(t);
        std::vector<HyperDual> in(static_cast<std::size_t>(b.nin)), out(static_cast<std::size_t>(b.nout));
        Read av(v), aw(wt);
        Write az(z);
        for (PetscInt e = 0; e < b.entries; ++e)
            for (int c = 0; c < b.ib[ts]; ++c) {
                b.seed(e, in, static_cast<std::size_t>(s), av.a, ts, nullptr, c);
                b.kernel->eval(e, in.data(), out.data());
                Real sum = 0;
                for (int r = 0; r < b.ob[o_]; ++r)
                    sum += PetscRealPart(aw.a[e * b.ob[o_] + r]) * out[static_cast<std::size_t>(b.ooff[o_] + r)].ab;
                az.a[e * b.ib[ts] + c] = sum;
            }
    }

    [[nodiscard]] std::string name() const override
    {
        return b_->name + (b_->out.size() > 1 ? "[" + std::to_string(o_) + "]" : std::string());
    }

private:
    std::shared_ptr<const PointBlock> b_;
    std::size_t o_;
};

} // namespace

PointJacobians point_jacobians_of(const Config& block)
{
    const auto v = block.get<std::string>("point_jacobians", "cached");
    if (v == "cached") return PointJacobians::Cached;
    if (v == "on-the-fly") return PointJacobians::OnTheFly;
    throw ConfigError(block.child("point_jacobians").path(), "must be cached or on-the-fly");
}

std::vector<declib::Expr> point_nodes(std::string name, const std::vector<declib::Expr>& inputs, PointLayout layout,
                                      std::shared_ptr<const PointKernel> kernel)
{
    auto b = std::make_shared<PointBlock>();
    b->name = std::move(name);
    if (inputs.empty() || layout.out_spaces.empty()) throw Error(b->name + ": point nodes need inputs and outputs");
    if (layout.in_block.size() != inputs.size() || layout.out_block.size() != layout.out_spaces.size())
        throw Error(b->name + ": one block size per input and per output");
    for (const auto& e : inputs) {
        if (!e) throw Error(b->name + ": a point node needs every input (use zero_expr())");
        b->in_spaces.push_back(e.space());
    }
    b->ib = std::move(layout.in_block);
    b->ob = std::move(layout.out_block);
    b->out_spaces = std::move(layout.out_spaces);
    for (int v : b->ib) {
        b->ioff.push_back(b->nin);
        b->nin += v;
    }
    for (int v : b->ob) {
        b->ooff.push_back(b->nout);
        b->nout += v;
    }
    b->kernel = std::move(kernel);
    b->mode = layout.jacobians;
    b->piecewise = layout.piecewise;
    for (const auto& sp : b->out_spaces) b->out.push_back(std::make_unique<declib::Form>(sp->zeros()));
    std::vector<declib::Expr> nodes;
    for (std::size_t o = 0; o < b->out_spaces.size(); ++o)
        nodes.push_back((*std::make_shared<const PointNode>(b, o))(inputs));
    return nodes;
}

} // namespace gemina
