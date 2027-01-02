/**
 * @file sampled_material.hpp
 * @brief Coefficients of a medium as weights of the Hodge stars that sample them at points.
 */
#pragma once

#include <functional>
#include <span>

#include <declib/geometry/material.hpp>

#include "gemina/discrete/dec_context.hpp"

namespace gemina {

/// @brief How a coefficient is averaged where it jumps: the arithmetic mean on edges in the interface, whose tangential
///        E is continuous, and the harmonic one on faces in it, whose normal B is.
enum class InterfaceMean { Arithmetic, Harmonic };

/**
 * @brief The function @p f of position with its jumps averaged.
 *
 * On grids that keep the box (DecContext::keeps_box()) it reads the mean of @p f over the eight points a hair away: the
 * value itself where @p f is smooth, and the mean of the two sides on an interface, where the edges and faces of a grid
 * plane have their midpoints. On the others it reads @p f itself. The arithmetic mean is linear in @p f.
 */
[[nodiscard]] std::function<Real(std::span<const Real>)> sampled_function(const DecContext& ctx, std::function<Real(std::span<const Real>)> f,
                                                                          InterfaceMean mean);

/// @brief sampled_function() as a material. What @p f refers to must live as long as the material.
[[nodiscard]] declib::MaterialPtr sampled_material(const DecContext& ctx, std::function<Real(std::span<const Real>)> f,
                                                   InterfaceMean mean);

} // namespace gemina
