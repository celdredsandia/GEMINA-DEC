cmake_minimum_required(VERSION 3.24)
project(GEMINA_DEC VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(GEMINA_BUILD_TESTS "Build the GoogleTest suite and register CTest tests" ON)

# DecLib++ brings PETSc, Kokkos and MPI through its imported target.
find_package(DecLib 0.1 REQUIRED)
find_package(yaml-cpp 0.7 REQUIRED)
find_package(MPI REQUIRED COMPONENTS CXX)

# Statistics are written with the HDF5 C API and fields with DecLib++'s CheckpointFile, so DecLib++ must
# be built with HDF5 (it then links the HDF5 that PETSc was built with).
include(CheckCXXSourceCompiles)
set(CMAKE_REQUIRED_LIBRARIES DecLib::declib)
check_cxx_source_compiles([=[
  #include <hdf5.h>
  int main() { return H5Fis_accessible("x.h5", H5P_DEFAULT) > 1; }
]=] GEMINA_DECLIB_HAS_HDF5)
# Eigen runs need DecLib++ built with SLEPc (it then links libslepc); without it they are a ConfigError and the
# eigen tests skip.
check_cxx_source_compiles([=[
  #include <slepceps.h>
  int main() { EPS eps = nullptr; return EPSCreate(PETSC_COMM_SELF, &eps) != 0; }
]=] GEMINA_DECLIB_HAS_SLEPC)
unset(CMAKE_REQUIRED_LIBRARIES)
if(NOT GEMINA_DECLIB_HAS_HDF5)
  message(FATAL_ERROR "GEMINA-DEC needs DecLib++ built with HDF5: configure DecLib++ with -DDECLIB_ENABLE_HDF5=ON "
                      "on a PETSc with HDF5 (--download-hdf5)")
endif()

# Provenance: the git hash of this checkout, written into run-metadata.yaml.
execute_process(
  COMMAND git rev-parse --short=12 HEAD
  WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
  OUTPUT_VARIABLE GEMINA_GIT_HASH
  OUTPUT_STRIP_TRAILING_WHITESPACE
  ERROR_QUIET)
if(NOT GEMINA_GIT_HASH)
  set(GEMINA_GIT_HASH "unknown")
endif()
# DecLib++ installs no commit hash, so the build is told it (CI passes the commit of DecLib++ main it built).
set(GEMINA_DECLIB_GIT_HASH "unknown" CACHE STRING "DecLib++ commit recorded in run-metadata.yaml")
configure_file(include/gemina/core/version.hpp.in ${PROJECT_BINARY_DIR}/include/gemina/core/version.hpp @ONLY)

add_library(gemina
  src/core/config.cpp
  src/core/logging.cpp
  src/core/petsc_options.cpp
  src/core/scales.cpp
  src/discrete/auxiliary_space.cpp
  src/discrete/box_maps.cpp
  src/discrete/dec_context.cpp
  src/discrete/conduction_factors.cpp
  src/discrete/constrained_star.cpp
  src/discrete/sampled_material.cpp
  src/discrete/absorbing_boundary.cpp
  src/discrete/face_mean.cpp
  src/discrete/face_strain.cpp
  src/discrete/form_measures.cpp
  src/discrete/grid_jacobian.cpp
  src/discrete/wall_velocity.cpp
  src/discrete/hodge_measures.cpp
  src/discrete/grid_noise.cpp
  src/discrete/hodge_options.cpp
  src/discrete/form_values.cpp
  src/variables/variable_set.cpp
  src/ic/initial_condition.cpp
  src/ic/scalar_fields.cpp
  src/ic/scaled_fields.cpp
  src/ic/form_fields.cpp
  src/ic/hodge_manufactured.cpp
  src/ic/layered_spectrum.cpp
  src/ic/manufactured_form.cpp
  src/time/tableaux.cpp
  src/time/butcher_rk.cpp
  src/time/dirk.cpp
  src/time/integrator.cpp
  src/time/collocation.cpp
  src/time/staggered.cpp
  src/time/energy_conserving.cpp
  src/time/exact_ohmic.cpp
  src/time/leapfrog_ohmic.cpp
  src/time/maxwell_stage.cpp
  src/time/saturation_adjustment.cpp
  src/time/split.cpp
  src/models/prescribed_advection.cpp
  src/models/velocity_fields.cpp
  src/models/hodge_laplacian.cpp
  src/models/hodge_preconditioner.cpp
  src/models/hodge_problem.cpp
  src/models/hodge_coefficients.cpp
  src/io/output_frame.cpp
  src/io/statistics.cpp
  src/io/field_writer.cpp
  src/io/metadata.cpp
  src/system/components.cpp
  src/system/run.cpp
  src/system/simulation.cpp
  src/system/solver_cost.cpp
  src/system/steady_run.cpp
  src/system/eigen_run.cpp
  src/system/functional.cpp
  src/system/bounded_stage.cpp
  src/system/step_tape.cpp
  src/system/graph.cpp
  src/system/point_nodes.cpp
  src/system/metriplectic.cpp
  src/brackets/born_infeld.cpp
  src/brackets/dissipative_em.cpp
  src/brackets/curl_form.cpp
  src/brackets/curl_form_open.cpp
  src/brackets/step_limiter.cpp
  src/brackets/balanced_coriolis.cpp
  src/brackets/lie_poisson.cpp
  src/brackets/open_waves.cpp
  src/brackets/phase_change.cpp
  src/brackets/moist_diffusion.cpp
  src/brackets/shallow_water_metric.cpp
  src/brackets/shallow_water_viscosity.cpp
  src/brackets/transport_options.cpp
  src/brackets/curl_form_regularization.cpp
  src/brackets/fourth_order_regularization.cpp
  src/brackets/viscous_regularization.cpp
  src/brackets/viscous_target.cpp
  src/brackets/entropy_dissipation.cpp
  src/functionals/maxwell.cpp
  src/functionals/electric_step.cpp
  src/functionals/transport_coefficient.cpp
  src/functionals/hall_current.cpp
  src/functionals/heat_walls.cpp
  src/functionals/heat_step.cpp
  src/functionals/implicit_field.cpp
  src/functionals/shallow_water.cpp
  src/functionals/shallow_water_entropy.cpp
  src/functionals/moist_shallow_water.cpp
  src/functionals/compressible_euler.cpp
  src/functionals/equation_of_state.cpp
  src/forcings/current.cpp
  src/forcings/current_source.cpp
  src/forcings/rain_formation.cpp
  src/ic/shallow_water_fields.cpp
  src/ic/euler_fields.cpp
  src/ic/maxwell_fields.cpp
)
add_library(GEMINA::gemina ALIAS gemina)
target_include_directories(gemina PUBLIC
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
  $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/include>)
target_link_libraries(gemina PUBLIC DecLib::declib yaml-cpp::yaml-cpp MPI::MPI_CXX)
target_compile_definitions(gemina PUBLIC OMPI_SKIP_MPICXX MPICH_SKIP_MPICXX)
target_compile_options(gemina PRIVATE $<$<CXX_COMPILER_ID:GNU,Clang>:-Wall -Wextra>)

# The kernels that DecLib++ puts into the loops it generates, as text (kernel_headers()).
if(GEMINA_BUILD_TESTS)
  enable_testing()
endif()
declib_embed_kernel_headers(gemina NAMESPACE gemina_kernels OUTPUT gemina_kernels.hpp CHECK HEADERS
  include/gemina/kernels/eos.hpp
  include/gemina/kernels/euler.hpp
  include/gemina/kernels/gibbs_duhem.hpp
  include/gemina/kernels/metric.hpp)

add_executable(gemina-run apps/gemina_run.cpp)
target_link_libraries(gemina-run PRIVATE gemina)

if(GEMINA_BUILD_TESTS)
  add_subdirectory(tests)
endif()

install(TARGETS gemina gemina-run)
