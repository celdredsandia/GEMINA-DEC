#include "gemina/system/graph.hpp"

#include <petscvec.h>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

void check_petsc(PetscErrorCode ierr, const char* what)
{
    if (ierr) throw Error(std::string("expression graph: PETSc error in ") + what);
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

} // namespace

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

} // namespace gemina
