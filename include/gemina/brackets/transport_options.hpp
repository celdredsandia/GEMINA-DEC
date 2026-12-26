/**
 * @file transport_options.hpp
 * @brief The transport schemes and mixing ratios of a bracket's advected quantities, as its YAML block names them.
 */
#pragma once

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "declib/declib.hpp"

#include "gemina/core/config.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/system/graph.hpp"

namespace gemina {

/// @brief A quantity that a bracket advects with DecLib++'s interior products.
struct AdvectedQuantity {
    std::size_t index = 0;                ///< in the state
    std::string name;
    bool density = false;                 ///< a twisted scalar n-form
    std::unique_ptr<declib::Form> frozen; ///< the copy that the frozen operators hold by reference
    declib::MixingRatio mixing;           ///< the density that carries it (`mixing_ratios`), or none
    std::string carrier_name;
    std::size_t carrier_index = 0;

    /// @brief "transport of 'S' carried by 'h'", for error messages.
    [[nodiscard]] std::string description() const;
    /// @brief The forms its frozen operators read, each with the expression declib::frozen_apply() copies into it.
    [[nodiscard]] std::vector<std::pair<declib::Form*, declib::Expr>> coefficients(const StateExprs& x) const;
};

/**
 * @brief The keys `transport` (a scheme block, see make_transport_scheme()), `per_variable` (a map from
 *        variables to schemes) and `mixing_ratios` (a map from densities to `{carrier, lower, upper}`) of
 *        `lie-poisson` and of `curl-form` with `transport.scheme: lie`.
 */
class TransportOptions {
public:
    TransportOptions() = default;
    /**
     * @brief Reads and checks the three keys of the bracket block @p block.
     * @param ctx The model's context: with scales, `switch_width`, `lower` and `upper` are scaled.
     * @param extra Keys of `transport` that the bracket reads itself.
     * @param mixing_ratios False leaves `mixing_ratios` to the bracket.
     * @throws ConfigError with the path of the key.
     */
    TransportOptions(const Config& block, std::shared_ptr<const DecContext> ctx, std::vector<std::string> extra = {},
                     bool mixing_ratios = true);

    /**
     * @brief From here on the variables that measured_width() names have a smooth upwind switch of width 1, for a velocity that
     *        the bracket divides by a width it measures. The other variables keep their own switch and width.
     */
    void measure_switch_width() noexcept { measured_ = true; }
    /**
     * @brief Whether variable @p name takes a measured width: after measure_switch_width(), with a smooth `upwind_switch`
     *        without `switch_width`, or without `upwind_switch` for every reconstruction but the centered ones and `upwind`.
     */
    [[nodiscard]] bool measured_width(const std::string& name) const;

    /// @brief The scheme block of variable @p name.
    [[nodiscard]] Config block(const std::string& name) const;
    /// @brief The scheme of variable @p name.
    [[nodiscard]] std::shared_ptr<const declib::ExtrusionScheme> scheme(const std::string& name) const;
    /**
     * @brief Sets AdvectedQuantity::mixing of the quantities that `mixing_ratios` names.
     * @throws ConfigError if a name is not among @p quantities or not a density, or if a density and its
     *         carrier have different schemes.
     */
    void attach_carriers(const std::vector<AdvectedQuantity*>& quantities) const;

private:
    /// make_transport_scheme() of @p block, with a measured width if @p measured.
    [[nodiscard]] std::shared_ptr<const declib::ExtrusionScheme> scheme_of(const Config& block, bool measured) const;

    bool measured_ = false;
    std::shared_ptr<const DecContext> ctx_;
    Config transport_, per_variable_, mixing_ratios_;
    std::vector<std::string> extra_;
};

} // namespace gemina
