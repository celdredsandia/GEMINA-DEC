/**
 * @file kernel_functions.hpp
 * @brief The kernels of `gemina/kernels` as point functions, by dimension and equation of state.
 */
#pragma once

#include <memory>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>

#include "gemina/functionals/equation_of_state.hpp"
#include "gemina/kernels/euler.hpp"
#include "gemina/kernels/gibbs_duhem.hpp"
#include "gemina/kernels/metric.hpp"
#include "gemina/system/point_nodes.hpp"

namespace gemina {

/// @brief @p f(std::integral_constant<int, n>) for the dimension @p n, 1 to 3.
template <class F>
auto with_dimension(int n, F&& f)
{
    if (n == 1) return f(std::integral_constant<int, 1>{});
    if (n == 2) return f(std::integral_constant<int, 2>{});
    if (n == 3) return f(std::integral_constant<int, 3>{});
    throw Error("point kernels have 1 to 3 dimensions, not " + std::to_string(n));
}

/// @brief The kernel @p K<n> of the metric brackets as a function of a node, with its code for generated loops.
template <template <int> class K>
[[nodiscard]] std::shared_ptr<const declib::PointFunction> kernel_function(const std::string& name, int n, KernelOptions options = {})
{
    return with_dimension(n, [&](auto d) { return kernel_function(name, K<d()>{}, std::move(options)); });
}

/// @brief The kernel @p make(e) as a function, for @p e = @p eos as a plain type if it has one (EquationOfState::kernel()),
///        else called on the host. @p eos must outlive the function.
template <class Make>
[[nodiscard]] std::shared_ptr<const declib::PointFunction> eos_kernel_function(const std::string& name, const EquationOfState& eos,
                                                                               Make&& make, KernelOptions options = {})
{
    return std::visit(
        [&]<class E>(const E& e) {
            if constexpr (std::is_same_v<E, std::monostate>) {
                options.code = false;
                return kernel_function(name, make(CalledEos{&eos}), std::move(options));
            } else {
                options.tables = eos.tables();
                return kernel_function(name, make(e), make(std::get<E>(eos.device_kernel())), std::move(options));
            }
        },
        eos.kernel());
}

/// @brief The kernel @p K<Eos, n> as a function (eos_kernel_function()).
template <template <class, int> class K>
[[nodiscard]] std::shared_ptr<const declib::PointFunction> kernel_function(const std::string& name, const EquationOfState& eos, int n,
                                                                           KernelOptions options = {})
{
    return with_dimension(n, [&]<int N>(std::integral_constant<int, N>) {
        return eos_kernel_function(name, eos, []<class E>(const E& e) { return K<E, N>{e}; }, std::move(options));
    });
}

} // namespace gemina
