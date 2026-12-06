/**
 * @file petsc_options.hpp
 * @brief The `petsc` section of the configuration.
 */
#pragma once

#include "gemina/core/config.hpp"

namespace gemina {

/**
 * @brief Insert the options of the `petsc` section into the PETSc options database.
 *
 * The section has one key, `options`, either a string of command-line style
 * options (`"-snes_rtol 1e-12 -ksp_type gmres"`) or a map from option names
 * (with or without the leading dash) to values. Command-line options given to
 * gemina-run take precedence: an option already set is left alone.
 */
void insert_petsc_options(const Config& petsc);

} // namespace gemina
