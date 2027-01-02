#include "gemina/system/point_nodes.hpp"

#include <petscvec.h>

#include <array>
#include <functional>
#include <map>
#include <utility>
#include <vector>

#include <declib/operators/stencil.hpp>

#include "gemina/core/errors.hpp"
#include "gemina_kernels.hpp"

namespace gemina {

namespace {

/// The most values of an entry that a kernel call keeps on the stack.
constexpr int kStack = 64;

/// @p n numbers, on the stack when there are few.
template <class S>
class Numbers {
public:
    explicit Numbers(int n)
    {
        if (n > kStack) heap_.resize(static_cast<std::size_t>(n));
        data_ = n > kStack ? heap_.data() : stack_.data();
    }
    Numbers(const Numbers&) = delete;
    Numbers& operator=(const Numbers&) = delete;
    S& operator[](int i) { return data_[i]; }
    S* data() { return data_; }

private:
    std::array<S, kStack> stack_;
    std::vector<S> heap_;
    S* data_ = nullptr;
};

/// A PointKernel as a function that generated loops call: its derivatives from dual numbers.
class CalledKernel final : public declib::PointFunction {
public:
    CalledKernel(std::string name, int nin, int nout, bool piecewise, std::shared_ptr<const PointKernel> kernel)
        : name_(std::move(name)), nin_(nin), nout_(nout), piecewise_(piecewise), kernel_(std::move(kernel))
    {
    }
    [[nodiscard]] int num_inputs() const noexcept override { return nin_; }
    [[nodiscard]] int num_outputs() const noexcept override { return nout_; }
    [[nodiscard]] std::string name() const override { return name_; }
    [[nodiscard]] bool piecewise() const noexcept override { return piecewise_; }

    void value(const Scalar* x, Scalar* y) const override { kernel_->eval(x, y); }
    void derivative(const Scalar* x, const Scalar* v, Scalar* y) const override
    {
        Numbers<Dual> in(nin_), out(nout_);
        for (int i = 0; i < nin_; ++i) in[i] = Dual(x[i], v[i]);
        kernel_->eval(in.data(), out.data());
        for (int o = 0; o < nout_; ++o) y[o] = out[o].d;
    }
    void second_derivative(const Scalar* x, const Scalar* v, const Scalar* w, Scalar* y) const override
    {
        Numbers<HyperDual> in(nin_), out(nout_);
        for (int i = 0; i < nin_; ++i) in[i] = HyperDual(x[i], v[i], w[i]);
        kernel_->eval(in.data(), out.data());
        for (int o = 0; o < nout_; ++o) y[o] = out[o].ab;
    }

private:
    std::string name_;
    int nin_, nout_;
    bool piecewise_;
    std::shared_ptr<const PointKernel> kernel_;
};

/// The Jacobian of a function as a function: entry o * num_inputs + i is d out[o] / d in[i]. It has code where the
/// function has.
class FunctionJacobian final : public declib::PointFunction {
public:
    FunctionJacobian(std::string name, std::shared_ptr<const declib::PointFunction> f) : name_(std::move(name)), f_(std::move(f))
    {
        if (!f_->code()) return;
        code_ = *f_->code();
        code_.type = "declib::kernel::JacobianOf<" + code_.type + ">";
    }
    [[nodiscard]] int num_inputs() const noexcept override { return f_->num_inputs(); }
    [[nodiscard]] int num_outputs() const noexcept override { return f_->num_inputs() * f_->num_outputs(); }
    [[nodiscard]] std::string name() const override { return name_; }
    [[nodiscard]] const declib::PointCode* code() const noexcept override { return f_->code() ? &code_ : nullptr; }
    void value(const Scalar* x, Scalar* J) const override { f_->jacobian(x, J); }
    void derivative(const Scalar*, const Scalar*, Scalar*) const override { refuse(); }
    void second_derivative(const Scalar*, const Scalar*, const Scalar*, Scalar*) const override { refuse(); }

private:
    [[noreturn]] static void refuse() { throw Error("the stored Jacobian of a point kernel is not differentiated"); }
    std::string name_;
    std::shared_ptr<const declib::PointFunction> f_;
    declib::PointCode code_;
};

/// The values of a form on one element of the grid, in the order of its global vector: stratum by stratum,
/// component by component.
struct Slot {
    unsigned stratum;
    int component;
};

std::vector<Slot> slots(const std::vector<unsigned>& strata, int components)
{
    std::vector<Slot> out;
    for (unsigned s : strata)
        for (int c = 0; c < components; ++c) out.push_back({s, c});
    return out;
}

/// The entries per element of a form with @p slots values per element and @p block values per entry.
int entries(const std::string& name, const std::string& what, std::size_t slots, int block)
{
    if (block < 1 || slots % static_cast<std::size_t>(block) != 0)
        throw Error(name + ": " + what + " has " + std::to_string(slots) + " values per element, not a multiple of " +
                    std::to_string(block));
    return static_cast<int>(slots) / block;
}

/// The graph of @p outputs as a function of @p leaves, with the forms it last ran on: the outputs are computed
/// again when an input has changed (a new vector or state, decided on all ranks together, since a rank-local
/// skip would desynchronize ghost exchanges).
class SharedGraph {
public:
    SharedGraph(const std::vector<declib::Expr>& outputs, const std::vector<declib::Expr>& leaves, const std::string& name)
        : op_(declib::ComposedOperator::create(outputs, leaves, name))
    {
        for (std::size_t o = 0; o < outputs.size(); ++o) fresh_.push_back(outputs[o].space());
    }
    /// The outputs at @p x; a change of the inputs gives new forms, so holders of the old ones keep their values.
    const std::vector<std::shared_ptr<const declib::Form>>& at(const std::vector<const declib::Form*>& x)
    {
        std::vector<std::pair<PetscObjectId, PetscObjectState>> now(x.size());
        for (std::size_t i = 0; i < x.size(); ++i) {
            PetscObjectGetId(reinterpret_cast<PetscObject>(x[i]->global_vec()), &now[i].first);
            now[i].second = x[i]->state();
        }
        int stale = now != seen_;
        MPI_Allreduce(MPI_IN_PLACE, &stale, 1, MPI_INT, MPI_LOR,
                      PetscObjectComm(reinterpret_cast<PetscObject>(x.at(0)->global_vec())));
        if (!stale) return out_;
        seen_.clear();
        std::vector<declib::Form*> y;
        std::vector<std::shared_ptr<const declib::Form>> forms;
        for (std::size_t o = 0; o < fresh_.size(); ++o) {
            // Reuse the forms that nobody else holds.
            std::shared_ptr<declib::Form> f = o < own_.size() && own_[o].use_count() == 2
                                                  ? own_[o]
                                                  : std::make_shared<declib::Form>(fresh_[o]->zeros());
            y.push_back(f.get());
            if (o < own_.size()) own_[o] = f;
            else own_.push_back(f);
            forms.push_back(std::move(f));
        }
        op_->apply(x, y);
        out_ = std::move(forms);
        seen_ = std::move(now);
        return out_;
    }

private:
    declib::ComposedPtr op_;
    std::vector<declib::SpacePtr> fresh_;
    std::vector<std::shared_ptr<declib::Form>> own_;
    std::vector<std::shared_ptr<const declib::Form>> out_;
    std::vector<std::pair<PetscObjectId, PetscObjectState>> seen_;
};

/// The nodes of one kernel. Inside a compiled graph each node lowers to its statements, whose calls DecLib++
/// shares. Where a graph is evaluated or differentiated node by node, the nodes share these graphs, so that the
/// kernel runs once per entry for all outputs.
struct PointBlock {
    std::string name;
    std::vector<declib::SpacePtr> in_spaces, out_spaces;
    std::vector<int> ib, ob, ioff;
    int nin = 0, nout = 0;
    bool piecewise = false;
    PointJacobians mode = PointJacobians::Cached;
    std::shared_ptr<const declib::PointFunction> function;
    std::vector<std::shared_ptr<const declib::StencilOperator>> ops; // one per output
    std::vector<declib::Expr> leaves;
    std::unique_ptr<SharedGraph> values;
    // The Jacobian (on the fly: for assembly only), for output o and input value i the form nin * o + i in the space of the output.
    std::unique_ptr<SharedGraph> jacobian;
    // On the fly: the tangents of all outputs along input s, and the adjoints of output o in all inputs.
    std::vector<std::unique_ptr<SharedGraph>> tangents, adjoints;
    /// The products with stored blocks, (block of the output, block of the input, spaces) by output and input.
    std::map<std::pair<std::size_t, std::size_t>, std::array<std::shared_ptr<const declib::StencilOperator>, 2>> products;

    [[nodiscard]] declib::Linearization kind() const
    {
        return piecewise ? declib::Linearization::Piecewise : declib::Linearization::Exact;
    }
    SharedGraph& the_jacobian()
    {
        if (jacobian) return *jacobian;
        const auto f = std::make_shared<const FunctionJacobian>(name + " Jacobian", function);
        std::vector<declib::Expr> J;
        int first = 0;
        for (std::size_t o = 0; o < out_spaces.size(); ++o) {
            for (int i = 0; i < nin; ++i)
                J.push_back((*call_operator(name + " Jacobian", in_spaces, ib, out_spaces[o], ob[o], f, [this, first, i](int r) {
                    return (first + r) * nin + i;
                }))(leaves));
            first += ob[o];
        }
        jacobian = std::make_unique<SharedGraph>(J, leaves, name + " Jacobian");
        return *jacobian;
    }
    /// The blocks d(output o)/d(input s) at @p x, one form per value of an entry of the input.
    std::vector<std::shared_ptr<const declib::Form>> blocks(std::size_t o, std::size_t s,
                                                            const std::vector<const declib::Form*>& x)
    {
        const auto& all = the_jacobian().at(x);
        const auto first = all.begin() + static_cast<std::ptrdiff_t>(o * static_cast<std::size_t>(nin)) + ioff[s];
        return {first, first + ib[s]};
    }
    SharedGraph& tangent(std::size_t s)
    {
        tangents.resize(in_spaces.size());
        if (!tangents[s]) {
            std::vector<declib::Expr> args = leaves, y;
            args.push_back(declib::Expr::argument(in_spaces[s], "v"));
            for (const auto& op : ops) y.push_back((*op)(leaves));
            tangents[s] = std::make_unique<SharedGraph>(declib::tangent(y, {{leaves[s], args.back()}}, kind()), args,
                                                        "tangent of " + name);
        }
        return *tangents[s];
    }
    SharedGraph& adjoint(std::size_t o)
    {
        adjoints.resize(ops.size());
        if (!adjoints[o]) {
            std::vector<declib::Expr> args = leaves;
            args.push_back(declib::Expr::argument(out_spaces[o], "w"));
            adjoints[o] = std::make_unique<SharedGraph>(
                declib::adjoint({(*ops[o])(leaves)}, {args.back()}, leaves, kind()), args, "adjoint of " + name);
        }
        return *adjoints[o];
    }
    /// y = J v and z = J^T w as stencils of (the ib[s] blocks of J in the space of output o, then v or w).
    const std::array<std::shared_ptr<const declib::StencilOperator>, 2>& product(std::size_t o, std::size_t s)
    {
        auto& P = products[{o, s}];
        if (P[0]) return P;
        const int m = ib[s], r = ob[o];
        std::vector<declib::SpacePtr> in(static_cast<std::size_t>(m), out_spaces[o]);
        in.push_back(in_spaces[s]);
        // The last input v, entry by entry; J(c) are the inputs before it.
        P[0] = declib::StencilOperator::create(in, out_spaces[o], [m, r](declib::Stencil& t) {
            const auto y = slots(t.range_strata(), t.range_components()), v = slots(t.strata(m), t.components(m));
            for (std::size_t k = 0; k < y.size(); ++k) {
                const std::size_t e = k / static_cast<std::size_t>(r);
                declib::StencilValue sum;
                for (int c = 0; c < m; ++c) {
                    const Slot& a = v[e * static_cast<std::size_t>(m) + static_cast<std::size_t>(c)];
                    const auto p = t.read(c, y[k].stratum, {0, 0, 0}, y[k].component) *
                                   t.read(m, a.stratum, {0, 0, 0}, a.component);
                    sum = c ? sum + p : p;
                }
                t.assign(y[k].stratum, sum, y[k].component);
            }
        }, "point Jacobian product");
        in.back() = out_spaces[o];
        P[1] = declib::StencilOperator::create(in, in_spaces[s], [m, r](declib::Stencil& t) {
            const auto z = slots(t.range_strata(), t.range_components()), w = slots(t.strata(m), t.components(m));
            for (std::size_t k = 0; k < z.size(); ++k) {
                const std::size_t e = k / static_cast<std::size_t>(m);
                const int c = static_cast<int>(k) % m;
                declib::StencilValue sum;
                for (int i = 0; i < r; ++i) {
                    const Slot& b = w[e * static_cast<std::size_t>(r) + static_cast<std::size_t>(i)];
                    const auto p = t.read(c, b.stratum, {0, 0, 0}, b.component) * t.read(m, b.stratum, {0, 0, 0}, b.component);
                    sum = i ? sum + p : p;
                }
                t.assign(z[k].stratum, sum, z[k].component);
            }
        }, "point Jacobian transpose product");
        return P;
    }

    /// The operator to @p range whose value r of every entry is value pick(r) of the function @p f at the entry.
    static std::shared_ptr<const declib::StencilOperator>
    call_operator(const std::string& name, const std::vector<declib::SpacePtr>& in_spaces, const std::vector<int>& in_block,
                  const declib::SpacePtr& range, int block, std::shared_ptr<const declib::PointFunction> f,
                  std::function<int(int)> pick)
    {
        auto define = [f = std::move(f), name, pick = std::move(pick), block, in_block](declib::Stencil& s) {
            const auto out = slots(s.range_strata(), s.range_components());
            const int n = entries(name, "the output", out.size(), block);
            std::vector<std::vector<Slot>> in;
            for (std::size_t j = 0; j < in_block.size(); ++j) {
                in.push_back(slots(s.strata(static_cast<int>(j)), s.components(static_cast<int>(j))));
                const std::string what = "input " + std::to_string(j);
                if (entries(name, what, in.back().size(), in_block[j]) != n)
                    throw Error(name + ": " + what + " does not have the output's " + std::to_string(n) +
                                " entries per element");
            }
            for (int e = 0; e < n; ++e) {
                std::vector<declib::StencilValue> x;
                for (std::size_t j = 0; j < in.size(); ++j)
                    for (int c = 0; c < in_block[j]; ++c) {
                        const Slot& v = in[j][static_cast<std::size_t>(e * in_block[j] + c)];
                        x.push_back(s.read(static_cast<int>(j), v.stratum, {0, 0, 0}, v.component));
                    }
                const auto y = s.call(f, x);
                for (int r = 0; r < block; ++r) {
                    const Slot& w = out[static_cast<std::size_t>(e * block + r)];
                    s.assign(w.stratum, y[static_cast<std::size_t>(pick(r))], w.component);
                }
            }
        };
        return declib::StencilOperator::create(in_spaces, range, std::move(define), name);
    }
};

/// d(output o)/d(input s) at a point, with the stored blocks of the Jacobian or, on the fly, with the point.
class PointJacobian final : public declib::LinearOperator {
public:
    using Forms = std::vector<std::shared_ptr<const declib::Form>>;
    PointJacobian(std::shared_ptr<PointBlock> b, std::size_t o, std::size_t s, Forms J, Forms x)
        : b_(std::move(b)), o_(o), s_(s), J_(std::move(J)), x_(std::move(x))
    {
    }
    [[nodiscard]] const declib::SpacePtr& domain() const override { return b_->in_spaces[s_]; }
    [[nodiscard]] const declib::SpacePtr& range() const override { return b_->out_spaces[o_]; }
    [[nodiscard]] std::string name() const override { return "derivative of " + b_->name; }
    void apply(const declib::Form& v, declib::Form& y) const override
    {
        if (!J_.empty()) return b_->product(o_, s_)[0]->apply(with(J_, v), y);
        VecCopy(b_->tangent(s_).at(with(x_, v))[o_]->global_vec(), y.global_vec());
    }
    void apply_transpose(const declib::Form& w, declib::Form& z) const override
    {
        if (!J_.empty()) return b_->product(o_, s_)[1]->apply(with(J_, w), z);
        VecCopy(b_->adjoint(o_).at(with(x_, w))[s_]->global_vec(), z.global_vec());
    }
    /// A block diagonal matrix: entry e of the range reads entry e of the domain.
    [[nodiscard]] Mat assemble(MatType type) const override
    {
        if (!J_.empty()) {
            const declib::Form v = b_->in_spaces[s_]->zeros();
            return b_->product(o_, s_)[0]->derivative(b_->ib[s_], with(J_, v))->assemble(type);
        }
        // On the fly: from the output's statements, which call the kernel's derivative once per value of the input.
        std::vector<const declib::Form*> x;
        for (const auto& f : x_) x.push_back(f.get());
        const auto& op = *b_->ops[o_];
        const auto ss = static_cast<int>(s_);
        return (b_->piecewise ? op.piecewise_derivative(ss, x) : op.derivative(ss, x))->assemble(type);
    }

private:
    static std::vector<const declib::Form*> with(const Forms& a, const declib::Form& v)
    {
        std::vector<const declib::Form*> p;
        for (const auto& f : a) p.push_back(f.get());
        p.push_back(&v);
        return p;
    }
    std::shared_ptr<PointBlock> b_;
    std::size_t o_, s_;
    Forms J_, x_;
};

/// Output @c o of a PointBlock.
class PointNode final : public declib::NaryOperator {
public:
    using Inputs = std::vector<const declib::Form*>;
    PointNode(std::shared_ptr<PointBlock> b, std::size_t o) : b_(std::move(b)), o_(o) {}

    [[nodiscard]] int num_inputs() const noexcept override { return static_cast<int>(b_->in_spaces.size()); }
    [[nodiscard]] const declib::SpacePtr& input(int s) const override { return b_->in_spaces.at(static_cast<std::size_t>(s)); }
    [[nodiscard]] const declib::SpacePtr& range() const noexcept override { return b_->out_spaces[o_]; }
    [[nodiscard]] std::string name() const override
    {
        return b_->name + (b_->ops.size() > 1 ? "[" + std::to_string(o_) + "]" : std::string());
    }
    [[nodiscard]] bool lower(declib::ir::NodeBuilder& b) const override { return b_->ops[o_]->lower(b); }

    void apply(const Inputs& x, declib::Form& y) const override
    {
        VecCopy(b_->values->at(x)[o_]->global_vec(), y.global_vec());
    }
    [[nodiscard]] bool has_exact_derivative(int) const noexcept override { return !b_->piecewise; }
    [[nodiscard]] bool has_piecewise_derivative(int) const noexcept override { return true; }
    [[nodiscard]] declib::OpPtr piecewise_derivative(int s, const Inputs& x) const override { return jacobian(s, x); }
    /// The derivative of the active branch also stands for the approximate derivative.
    [[nodiscard]] declib::OpPtr approximate_derivative(int s, const Inputs& x) const override { return jacobian(s, x); }
    [[nodiscard]] declib::OpPtr derivative(int s, const Inputs& x) const override
    {
        if (b_->piecewise)
            throw declib::TypeError(name() + ": the kernel branches on its values; only the derivative of the active "
                                             "branch (Linearization::Piecewise) exists");
        return jacobian(s, x);
    }
    [[nodiscard]] bool has_second_derivative(int, int) const noexcept override { return true; }
    void apply_second_derivative(int s, int t, const Inputs& x, const declib::Form& v, const declib::Form& u,
                                 declib::Form& y) const override
    {
        b_->ops[o_]->apply_second_derivative(s, t, x, v, u, y);
    }
    void apply_second_derivative_transpose(int s, int t, const Inputs& x, const declib::Form& v, const declib::Form& w,
                                           declib::Form& z) const override
    {
        b_->ops[o_]->apply_second_derivative_transpose(s, t, x, v, w, z);
    }

private:
    [[nodiscard]] declib::OpPtr jacobian(int s, const Inputs& x) const
    {
        const auto ss = static_cast<std::size_t>(s);
        PointJacobian::Forms J, at;
        if (b_->mode == PointJacobians::Cached) {
            J = b_->blocks(o_, ss, x);
        } else {
            for (const auto* f : x) at.push_back(std::make_shared<const declib::Form>(f->copy()));
        }
        return std::make_shared<const PointJacobian>(b_, o_, ss, std::move(J), std::move(at));
    }
    std::shared_ptr<PointBlock> b_;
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

const std::vector<declib::KernelHeader>& kernel_headers()
{
    static const std::vector<declib::KernelHeader> all{gemina_kernels::eos_header(), gemina_kernels::euler_header(),
                                                       gemina_kernels::gibbs_duhem_header(), gemina_kernels::metric_header()};
    return all;
}

std::vector<declib::Expr> point_nodes(std::string name, const std::vector<declib::Expr>& inputs, PointLayout layout,
                                      std::shared_ptr<const PointKernel> kernel)
{
    int nin = 0, nout = 0;
    for (int m : layout.in_block) nin += m;
    for (int r : layout.out_block) nout += r;
    auto f = std::make_shared<const CalledKernel>(name, nin, nout, layout.piecewise, std::move(kernel));
    return point_nodes(std::move(name), inputs, std::move(layout), std::shared_ptr<const declib::PointFunction>(std::move(f)));
}

std::vector<declib::Expr> point_nodes(std::string name, const std::vector<declib::Expr>& inputs, PointLayout layout,
                                      std::shared_ptr<const declib::PointFunction> f)
{
    if (inputs.empty() || layout.out_spaces.empty()) throw Error(name + ": point nodes need inputs and outputs");
    if (layout.in_block.size() != inputs.size() || layout.out_block.size() != layout.out_spaces.size())
        throw Error(name + ": one block size per input and per output");
    auto b = std::make_shared<PointBlock>();
    b->name = std::move(name);
    for (std::size_t j = 0; j < inputs.size(); ++j) {
        if (!inputs[j]) throw Error(b->name + ": a point node needs every input (use zero_expr())");
        b->in_spaces.push_back(inputs[j].space());
        b->leaves.push_back(declib::Expr::argument(inputs[j].space(), "x" + std::to_string(j)));
        b->ioff.push_back(b->nin);
        b->nin += layout.in_block[j];
    }
    for (int r : layout.out_block) b->nout += r;
    b->ib = std::move(layout.in_block);
    b->ob = std::move(layout.out_block);
    b->out_spaces = std::move(layout.out_spaces);
    b->piecewise = layout.piecewise || f->piecewise();
    b->mode = layout.jacobians;
    b->function = f;
    if (f->num_inputs() != b->nin || f->num_outputs() != b->nout)
        throw Error(b->name + ": the kernel maps " + std::to_string(f->num_inputs()) + " values to " +
                    std::to_string(f->num_outputs()) + ", the layout " + std::to_string(b->nin) + " to " + std::to_string(b->nout));
    std::vector<declib::Expr> values, nodes;
    int first = 0;
    for (std::size_t o = 0; o < b->out_spaces.size(); ++o) {
        b->ops.push_back(PointBlock::call_operator(b->name, b->in_spaces, b->ib, b->out_spaces[o], b->ob[o], f,
                                                   [first](int r) { return first + r; }));
        values.push_back((*b->ops.back())(b->leaves));
        first += b->ob[o];
    }
    b->values = std::make_unique<SharedGraph>(values, b->leaves, b->name);
    for (std::size_t o = 0; o < b->ops.size(); ++o) nodes.push_back((*std::make_shared<const PointNode>(b, o))(inputs));
    return nodes;
}

} // namespace gemina
