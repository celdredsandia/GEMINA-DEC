#include "gemina/system/graph.hpp"

#include <petscvec.h>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

void check_petsc(PetscErrorCode ierr, const char* what)
{
    if (ierr) throw Error(std::string("expression graph: PETSc error in ") + what);
}

/// Whether @p x differs from what @p ids and @p states recorded (decided on all ranks of @p comm); records it.
bool changed(const std::vector<const declib::Form*>& x, std::vector<PetscObjectId>& ids,
             std::vector<PetscObjectState>& states, MPI_Comm comm)
{
    int stale = ids.size() != x.size();
    std::vector<PetscObjectId> now(x.size());
    std::vector<PetscObjectState> st(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        check_petsc(PetscObjectGetId(reinterpret_cast<PetscObject>(x[i]->global_vec()), &now[i]), "PetscObjectGetId");
        st[i] = x[i]->state();
        if (!stale && (now[i] != ids[i] || st[i] != states[i])) stale = 1;
    }
    MPI_Allreduce(MPI_IN_PLACE, &stale, 1, MPI_INT, MPI_LOR, comm);
    ids = std::move(now);
    states = std::move(st);
    return stale != 0;
}

/// The shared part of the nodes of one hand-written function.
struct HandWrittenBlock {
    std::string name;
    std::vector<declib::SpacePtr> inputs;
    std::vector<declib::Form*> out;
    HandWrittenFunction f;
    std::shared_ptr<const GraphEpoch> epoch;
    mutable std::uint64_t computed = 0;
};

/// Output @c i of a hand-written block.
class HandWrittenNode final : public declib::NaryOperator {
public:
    HandWrittenNode(std::shared_ptr<HandWrittenBlock> block, std::size_t i) : block_(std::move(block)), i_(i) {}

    [[nodiscard]] int num_inputs() const noexcept override { return static_cast<int>(block_->inputs.size()); }
    [[nodiscard]] const declib::SpacePtr& input(int s) const override { return block_->inputs.at(static_cast<std::size_t>(s)); }
    [[nodiscard]] const declib::SpacePtr& range() const noexcept override { return block_->out[i_]->space_ptr(); }

    void apply(const std::vector<const declib::Form*>& x, declib::Form& y) const override
    {
        const HandWrittenBlock& b = *block_;
        if (b.computed != b.epoch->value()) {
            b.f(x, b.out);
            b.computed = b.epoch->value();
        }
        check_petsc(VecCopy(b.out[i_]->global_vec(), y.global_vec()), "VecCopy");
    }

    [[nodiscard]] bool has_exact_derivative(int) const noexcept override { return false; }

    [[nodiscard]] declib::OpPtr derivative(int, const std::vector<const declib::Form*>&) const override
    {
        throw Error(name() + " has no derivative: the component is hand-written and has no expression graph yet");
    }

    [[nodiscard]] declib::OpPtr approximate_derivative(int s, const std::vector<const declib::Form*>& x) const override
    {
        return derivative(s, x);
    }

    [[nodiscard]] std::string name() const override
    {
        return block_->name + (block_->out.size() > 1 ? "[" + std::to_string(i_) + "]" : std::string());
    }

private:
    std::shared_ptr<HandWrittenBlock> block_;
    std::size_t i_;
};

/// The shared part of the nodes of one frozen block: the function and what it last ran on.
struct FrozenBlock {
    std::string name;
    std::vector<declib::SpacePtr> inputs;
    std::vector<declib::Form*> out;
    HandWrittenFunction f;
    mutable std::vector<PetscObjectId> ids;
    mutable std::vector<PetscObjectState> states;

    void update(const std::vector<const declib::Form*>& x) const
    {
        if (HoldFrozenNodes::active() && !ids.empty()) return;
        // States are rank-local: decide together, or the outputs' next ghost exchange deadlocks.
        if (!changed(x, ids, states, PetscObjectComm(reinterpret_cast<PetscObject>(out.at(0)->global_vec())))) return;
        f(x, out);
    }
};

/// Output @c i of a frozen block.
class FrozenNode final : public declib::NaryOperator {
public:
    FrozenNode(std::shared_ptr<FrozenBlock> block, std::size_t i) : block_(std::move(block)), i_(i) {}

    [[nodiscard]] int num_inputs() const noexcept override { return static_cast<int>(block_->inputs.size()); }
    [[nodiscard]] const declib::SpacePtr& input(int s) const override { return block_->inputs.at(static_cast<std::size_t>(s)); }
    [[nodiscard]] const declib::SpacePtr& range() const noexcept override { return block_->out[i_]->space_ptr(); }

    void apply(const std::vector<const declib::Form*>& x, declib::Form& y) const override
    {
        block_->update(x);
        check_petsc(VecCopy(block_->out[i_]->global_vec(), y.global_vec()), "VecCopy");
    }

    [[nodiscard]] bool has_exact_derivative(int) const noexcept override { return false; }
    [[nodiscard]] bool has_approximate_derivative(int) const noexcept override { return false; }

    [[nodiscard]] declib::OpPtr derivative(int, const std::vector<const declib::Form*>&) const override
    {
        throw Error(name() + " is a frozen coefficient: it has no derivative");
    }

    [[nodiscard]] std::string name() const override
    {
        return block_->name + (block_->out.size() > 1 ? "[" + std::to_string(i_) + "]" : std::string());
    }

private:
    std::shared_ptr<FrozenBlock> block_;
    std::size_t i_;
};

/// The shared part of the nodes of one frozen linear block.
struct FrozenLinearBlock {
    std::string name;
    std::vector<declib::SpacePtr> inputs;
    std::size_t ncoef = 0;
    std::vector<declib::Form*> out;
    FrozenPrepare prepare;
    HandWrittenFunction apply;
    std::vector<declib::Form> zeros; // one per argument, for the derivative operators
    std::vector<declib::Form> tmp;   // their outputs
    std::shared_ptr<const GraphEpoch> epoch;
    mutable std::vector<PetscObjectId> cid, aid;
    mutable std::vector<PetscObjectState> cst, ast;
    mutable std::uint64_t prepared_at = 0, computed_at = 0;

    [[nodiscard]] MPI_Comm comm() const { return PetscObjectComm(reinterpret_cast<PetscObject>(out.at(0)->global_vec())); }
    [[nodiscard]] std::uint64_t count() const { return epoch ? epoch->value() : 0; }

    void ensure_prepared(const std::vector<const declib::Form*>& coef) const
    {
        const bool moved = changed(coef, cid, cst, comm());
        if (moved || prepared_at != count()) {
            prepare(coef);
            prepared_at = count();
            aid.clear(); // the outputs are of the old coefficients
        }
    }

    void compute(const std::vector<const declib::Form*>& x) const
    {
        const std::vector<const declib::Form*> coef(x.begin(), x.begin() + static_cast<std::ptrdiff_t>(ncoef));
        ensure_prepared(coef);
        const bool moved = changed(x, aid, ast, comm());
        if (!moved && computed_at == count()) return;
        apply(std::vector<const declib::Form*>(x.begin() + static_cast<std::ptrdiff_t>(ncoef), x.end()), out);
        computed_at = count();
    }
};

/// d y_i / d a_s: L_i applied to v in argument s and zeros elsewhere, at the coefficients of the point.
class FrozenLinearDerivative final : public declib::LinearOperator {
public:
    FrozenLinearDerivative(std::shared_ptr<FrozenLinearBlock> block, std::size_t i, std::size_t s,
                           std::vector<const declib::Form*> coef)
        : block_(std::move(block)), i_(i), s_(s), coef_(std::move(coef))
    {
    }
    [[nodiscard]] const declib::SpacePtr& domain() const override { return block_->inputs[block_->ncoef + s_]; }
    [[nodiscard]] const declib::SpacePtr& range() const override { return block_->out[i_]->space_ptr(); }
    void apply(const declib::Form& v, declib::Form& y) const override
    {
        FrozenLinearBlock& b = *block_;
        b.ensure_prepared(coef_);
        std::vector<const declib::Form*> args;
        for (std::size_t k = 0; k < b.zeros.size(); ++k) args.push_back(k == s_ ? &v : &b.zeros[k]);
        std::vector<declib::Form*> outs;
        for (auto& t : b.tmp) outs.push_back(&t);
        b.apply(args, outs);
        check_petsc(VecCopy(b.tmp[i_].global_vec(), y.global_vec()), "VecCopy");
    }
    [[nodiscard]] std::string name() const override { return "derivative of " + block_->name; }

private:
    std::shared_ptr<FrozenLinearBlock> block_;
    std::size_t i_, s_;
    std::vector<const declib::Form*> coef_;
};

/// Output @c i of a frozen linear block.
class FrozenLinearNode final : public declib::NaryOperator {
public:
    FrozenLinearNode(std::shared_ptr<FrozenLinearBlock> block, std::size_t i) : block_(std::move(block)), i_(i) {}

    [[nodiscard]] int num_inputs() const noexcept override { return static_cast<int>(block_->inputs.size()); }
    [[nodiscard]] const declib::SpacePtr& input(int s) const override { return block_->inputs.at(static_cast<std::size_t>(s)); }
    [[nodiscard]] const declib::SpacePtr& range() const noexcept override { return block_->out[i_]->space_ptr(); }

    void apply(const std::vector<const declib::Form*>& x, declib::Form& y) const override
    {
        block_->compute(x);
        check_petsc(VecCopy(block_->out[i_]->global_vec(), y.global_vec()), "VecCopy");
    }

    [[nodiscard]] bool is_linear_in(int s) const noexcept override { return argument(s); }
    [[nodiscard]] bool has_exact_derivative(int s) const noexcept override { return argument(s); }
    [[nodiscard]] bool has_approximate_derivative(int s) const noexcept override { return argument(s); }

    [[nodiscard]] declib::OpPtr derivative(int s, const std::vector<const declib::Form*>& x) const override
    {
        if (!argument(s)) throw Error(name() + ": its coefficients are frozen: it has no derivative in them");
        return std::make_shared<const FrozenLinearDerivative>(
            block_, i_, static_cast<std::size_t>(s) - block_->ncoef,
            std::vector<const declib::Form*>(x.begin(), x.begin() + static_cast<std::ptrdiff_t>(block_->ncoef)));
    }

    [[nodiscard]] std::string name() const override
    {
        return block_->name + (block_->out.size() > 1 ? "[" + std::to_string(i_) + "]" : std::string());
    }

private:
    [[nodiscard]] bool argument(int s) const noexcept { return static_cast<std::size_t>(s) >= block_->ncoef; }
    std::shared_ptr<FrozenLinearBlock> block_;
    std::size_t i_;
};

} // namespace

std::vector<declib::Expr> frozen_linear_nodes(std::string name, const std::vector<declib::Expr>& coefficients,
                                              const std::vector<declib::Expr>& arguments, std::vector<declib::Form*> out,
                                              FrozenPrepare prepare, HandWrittenFunction apply,
                                              std::shared_ptr<const GraphEpoch> epoch)
{
    auto block = std::make_shared<FrozenLinearBlock>();
    block->name = std::move(name);
    block->epoch = std::move(epoch);
    for (const auto* list : {&coefficients, &arguments})
        for (const auto& e : *list) {
            if (!e) throw Error(block->name + ": a frozen linear node needs every input (use zero_expr())");
            block->inputs.push_back(e.space());
        }
    if (out.empty()) throw Error(block->name + ": a frozen linear block needs an output");
    block->ncoef = coefficients.size();
    block->out = std::move(out);
    block->prepare = std::move(prepare);
    block->apply = std::move(apply);
    for (const auto& a : arguments) block->zeros.push_back(a.space()->zeros());
    for (const auto* f : block->out) block->tmp.push_back(f->space_ptr()->zeros());
    std::vector<declib::Expr> inputs = coefficients;
    inputs.insert(inputs.end(), arguments.begin(), arguments.end());
    std::vector<declib::Expr> nodes;
    for (std::size_t i = 0; i < block->out.size(); ++i) {
        auto node = std::make_shared<const FrozenLinearNode>(block, i);
        nodes.push_back((*node)(inputs));
    }
    return nodes;
}

namespace {
int frozen_holds = 0;
} // namespace

HoldFrozenNodes::HoldFrozenNodes() { ++frozen_holds; }
HoldFrozenNodes::~HoldFrozenNodes() { --frozen_holds; }
bool HoldFrozenNodes::active() noexcept { return frozen_holds > 0; }

std::vector<declib::Expr> frozen_nodes(std::string name, const std::vector<declib::Expr>& inputs,
                                       std::vector<declib::Form*> out, HandWrittenFunction f)
{
    auto block = std::make_shared<FrozenBlock>();
    block->name = std::move(name);
    for (const auto& e : inputs) {
        if (!e) throw Error(block->name + ": a frozen node needs every input (use zero_expr())");
        block->inputs.push_back(e.space());
    }
    if (out.empty()) throw Error(block->name + ": a frozen block needs an output");
    block->out = std::move(out);
    block->f = std::move(f);
    std::vector<declib::Expr> nodes;
    for (std::size_t i = 0; i < block->out.size(); ++i) {
        auto node = std::make_shared<const FrozenNode>(block, i);
        nodes.push_back((*node)(inputs));
    }
    return nodes;
}

std::vector<declib::Expr> frozen_values(std::string name, const std::vector<declib::Expr>& coefficients)
{
    auto kept = std::make_shared<std::vector<declib::Form>>(); // held by the block's function
    std::vector<declib::Form*> out;
    for (const auto& c : coefficients) kept->push_back(c.space()->zeros());
    for (auto& f : *kept) out.push_back(&f);
    return frozen_nodes(std::move(name), coefficients, out,
                        [kept](const std::vector<const declib::Form*>& in, const std::vector<declib::Form*>& y) {
                            for (std::size_t i = 0; i < y.size(); ++i)
                                check_petsc(VecCopy(in[i]->global_vec(), y[i]->global_vec()), "VecCopy");
                        });
}

std::vector<declib::Expr> hand_written_nodes(std::string name, const std::vector<declib::Expr>& inputs,
                                             std::vector<declib::Form*> out, HandWrittenFunction f,
                                             std::shared_ptr<const GraphEpoch> epoch)
{
    auto block = std::make_shared<HandWrittenBlock>();
    block->name = std::move(name);
    for (const auto& e : inputs) {
        if (!e) throw Error(block->name + ": a hand-written node needs every input (use zero_expr())");
        block->inputs.push_back(e.space());
    }
    block->out = std::move(out);
    block->f = std::move(f);
    block->epoch = std::move(epoch);
    std::vector<declib::Expr> nodes;
    for (std::size_t i = 0; i < block->out.size(); ++i) {
        auto node = std::make_shared<const HandWrittenNode>(block, i);
        nodes.push_back((*node)(inputs));
    }
    return nodes;
}

declib::Expr zero_expr(const declib::SpacePtr& space) { return declib::Expr::constant(space->zeros(), "0"); }

declib::Expr or_zero(const declib::Expr& e, const declib::SpacePtr& space) { return e ? e : zero_expr(space); }

declib::Expr sum_of_terms(const std::vector<declib::Expr>& terms, const declib::SpacePtr& space)
{
    declib::Expr s;
    for (const auto& t : terms) {
        if (!t) continue;
        s = s ? s + t : t;
    }
    return s ? s : zero_expr(space);
}

Real ScalarNodes::operator()(const State& x, const std::string& key,
                             const std::function<declib::ScalarExpr(const StateExprs& x)>& build) const
{
    if (!space_ || !space_->same_type_as(x.space())) {
        graphs_.clear();
        leaves_.clear();
        for (std::size_t i = 0; i < x.size(); ++i)
            leaves_.push_back(declib::Expr::argument(x.space().component(i), x.space().name(i)));
        space_ = x.space_ptr();
    }
    auto it = graphs_.find(key);
    if (it == graphs_.end()) it = graphs_.emplace(key, declib::ComposedFunctional::create(build(leaves_), leaves_, key)).first;
    return PetscRealPart(it->second->value(x));
}

const declib::MultiForm& FormNodes::operator()(const std::vector<const declib::MultiForm*>& args,
                                               const std::string& key, const Build& build) const
{
    Graph& g = graphs_[key];
    bool stale = !g.op || g.spaces.size() != args.size();
    for (std::size_t k = 0; !stale && k < args.size(); ++k) stale = !g.spaces[k]->same_type_as(args[k]->space());
    if (stale) {
        g = Graph{};
        std::vector<StateExprs> leaves(args.size());
        std::vector<declib::Expr> all;
        for (std::size_t k = 0; k < args.size(); ++k) {
            const auto& V = args[k]->space();
            for (std::size_t i = 0; i < args[k]->size(); ++i) {
                leaves[k].push_back(declib::Expr::argument(V.component(i), V.name(i)));
                all.push_back(leaves[k].back());
            }
            g.spaces.push_back(args[k]->space_ptr());
        }
        g.op = declib::ComposedOperator::create(build(leaves), all, key);
        g.x = std::make_unique<declib::MultiForm>(g.op->domains());
        g.y = std::make_unique<declib::MultiForm>(g.op->ranges());
    }
    std::size_t j = 0;
    for (const auto* a : args)
        for (std::size_t i = 0; i < a->size(); ++i, ++j) VecCopy((*a)[i].global_vec(), (*g.x)[j].global_vec());
    try {
        g.op->apply(*g.x, *g.y);
    } catch (const declib::Error& e) {
        throw Error(e.what());
    }
    return *g.y;
}

} // namespace gemina
