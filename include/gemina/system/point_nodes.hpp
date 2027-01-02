/**
 * @file point_nodes.hpp
 * @brief Per-entry maps of forms as differentiable nodes of an expression graph: one templated
 *        kernel gives the values (Real), the Jacobian (Dual) and the second derivatives (HyperDual),
 *        and the loops that DecLib++ generates call it at every entry, or contain it (kernel_function()).
 */
#pragma once

#include <functional>
#include <memory>
#include <type_traits>
#include <string>
#include <vector>

#include <declib/operators/composed.hpp>
#include <declib/operators/kernel_function.hpp>

#include "gemina/core/config.hpp"
#include "gemina/core/dual.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/core/types.hpp"

namespace gemina {

/**
 * @brief The kernel of point_nodes(), behind a virtual interface: an entry of every input (its
 *        values side by side, input by input, each with its block size) to the entry of every output.
 *
 * The kernel sees the values only, not which entry it is at: what differs from entry to entry (a cell
 * volume) is an input. It is called from several threads at once. It may throw where it has no value;
 * the evaluation then throws the message on every rank.
 */
class PointKernel {
public:
    virtual ~PointKernel() = default;
    virtual void eval(const Real* in, Real* out) const = 0;
    virtual void eval(const Dual* in, Dual* out) const = 0;
    virtual void eval(const HyperDual* in, HyperDual* out) const = 0;
};

/// @brief A PointKernel from a callable with a templated `operator()(const S* in, S* out)`.
template <class K>
class PointKernelOf final : public PointKernel {
public:
    explicit PointKernelOf(K k) : k_(std::move(k)) {}
    void eval(const Real* in, Real* out) const override { k_(in, out); }
    void eval(const Dual* in, Dual* out) const override { k_(in, out); }
    void eval(const HyperDual* in, HyperDual* out) const override { k_(in, out); }

private:
    K k_;
};

/**
 * @brief A PointKernel without derivatives, from a callable `operator()(const Real* in, Real* out)`: an
 *        iteration whose result no graph differentiates. Its derivatives throw.
 */
template <class K>
class ValueKernelOf final : public PointKernel {
public:
    explicit ValueKernelOf(K k) : k_(std::move(k)) {}
    void eval(const Real* in, Real* out) const override { k_(in, out); }
    void eval(const Dual*, Dual*) const override { throw Error("a point kernel without derivatives"); }
    void eval(const HyperDual*, HyperDual*) const override { throw Error("a point kernel without derivatives"); }

private:
    K k_;
};

/**
 * @brief How the derivatives of point_nodes() apply their Jacobians.
 *
 * Both give the same exact derivative to round-off; they trade memory for kernel calls.
 */
enum class PointJacobians {
    /// One dense block per entry, computed once per point (one Dual kernel call per input value of the
    /// entry) and shared by every application: the most memory, the fewest kernel calls.
    Cached,
    /// No blocks: every application runs the kernel in Dual numbers (one call per entry for a product,
    /// one per input value of the entry for a transpose product), from the input values at the point.
    OnTheFly,
};

/**
 * @brief The key `point_jacobians` of a configuration block: `cached` (the default) or `on-the-fly`.
 * @throws ConfigError naming the key for any other value.
 */
[[nodiscard]] PointJacobians point_jacobians_of(const Config& block);

/// @brief The layout of point_nodes(): values per entry of every input and output.
struct PointLayout {
    std::vector<int> in_block;                ///< values per entry of each input (1, or n for a vector per cell)
    std::vector<declib::SpacePtr> out_spaces; ///< the space of each output
    std::vector<int> out_block;               ///< values per entry of each output
    PointJacobians jacobians = PointJacobians::Cached; ///< how first derivatives are applied
    /// True when the kernel branches on values where its value or its derivative jumps (a secant update
    /// that applies only where z . d > 0): the derivatives are then those of the active branch
    /// (declib::DerivativeQuality::Piecewise) rather than exact.
    bool piecewise = false;
};

/**
 * @brief The outputs of a per-entry kernel as nodes of an expression graph, with exact first and
 *        second derivatives in every input.
 *
 * Entry @c i of the map reads the owned values `in_block[j] * i .. in_block[j] * (i + 1) - 1` of every
 * input @c j (the entries are the cells or faces of the local part, in the order of the global vectors)
 * and writes as many of every output. Every input and output must have the same number of entries on
 * each rank. The kernel is called with `S = Real` for values, `S = Dual` for first derivatives (cached
 * at the point as one dense block per entry, or applied on the fly: see PointJacobians) and
 * `S = HyperDual` for second derivatives (computed when applied). The kernel must branch on value()
 * only, so that every type takes the same branch: the derivatives are then those of the active branch.
 *
 * Node @c k is output @c k; all share one block that runs the kernel again when an input changes (a
 * new vector or state, decided on all ranks). Data parts (natural boundary data, exterior values) are
 * neither read nor written.
 */
[[nodiscard]] std::vector<declib::Expr> point_nodes(std::string name, const std::vector<declib::Expr>& inputs,
                                                    PointLayout layout, std::shared_ptr<const PointKernel> kernel);

/// @brief point_nodes() of any DecLib++ point function: of a kernel_function(), whose code the loops contain.
[[nodiscard]] std::vector<declib::Expr> point_nodes(std::string name, const std::vector<declib::Expr>& inputs,
                                                    PointLayout layout, std::shared_ptr<const declib::PointFunction> function);

/// @brief The texts of the headers in `gemina/kernels`, for the kernels that DecLib++ generates.
[[nodiscard]] const std::vector<declib::KernelHeader>& kernel_headers();

/// @brief What kernel_function() needs beside its kernel.
struct KernelOptions {
    /// The message for the error number that the kernel returned at the inputs @p x.
    std::function<std::string(int error, const Real* x)> message;
    bool iterates = false; ///< it iterates until convergence: kernels for the host call it, those for a GPU contain it
    bool piecewise = false; ///< PointLayout::piecewise
    bool code = true;      ///< false for a kernel that only runs on the host: it is called everywhere
};

/// @brief A kernel of `gemina/kernels` as a point function whose code the generated loops contain.
template <class K>
[[nodiscard]] std::shared_ptr<const declib::PointFunction> kernel_function(std::string name, const K& k, KernelOptions options = {})
{
    declib::KernelFunctionOptions o;
    if (options.code) o.headers = kernel_headers();
    o.iterates = options.iterates;
    o.piecewise = options.piecewise;
    o.message = std::move(options.message);
    return std::make_shared<const declib::KernelFunction<K>>(std::move(name), k, std::move(o));
}

/// @brief point_nodes() with the kernel @p k given as a callable (see PointKernelOf).
template <class K>
    requires(!std::is_convertible_v<K, std::shared_ptr<const PointKernel>> &&
             !std::is_convertible_v<K, std::shared_ptr<const declib::PointFunction>>)
[[nodiscard]] std::vector<declib::Expr> point_nodes(std::string name, const std::vector<declib::Expr>& inputs,
                                                    PointLayout layout, K k)
{
    std::shared_ptr<const PointKernel> kernel = std::make_shared<const PointKernelOf<K>>(std::move(k));
    return point_nodes(std::move(name), inputs, std::move(layout), std::move(kernel));
}

} // namespace gemina
