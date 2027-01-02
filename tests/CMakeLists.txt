find_package(GTest REQUIRED)

# Extra mpiexec flags, e.g. "--oversubscribe" on small CI runners or containers.
set(GEMINA_MPIEXEC_PREFLAGS "" CACHE STRING "Extra flags placed before the executable in MPI test commands")
separate_arguments(_gemina_preflags UNIX_COMMAND "${GEMINA_MPIEXEC_PREFLAGS}")

add_executable(gemina-tests
  main.cpp
  test_config.cpp
  test_tableaux.cpp
  test_integrators.cpp
  test_scalar_fields.cpp
  test_gate.cpp
  test_advection.cpp
  test_advection_fields.cpp
  test_advection_measures.cpp
  test_advection_open.cpp
  test_advection_schemes.cpp
  test_maxwell.cpp
  test_maxwell_stars.cpp
  test_maxwell_open.cpp
  test_maxwell_implicit.cpp
  test_dissipative_em.cpp
  test_shallow_water.cpp
  test_lie_poisson_open.cpp
  test_shallow_water_dissipation.cpp
  test_moist_cross_effects.cpp
  test_scales.cpp
  test_scales_euler.cpp
  test_scales_maxwell.cpp
  test_curl_form.cpp
  test_curl_form_open.cpp
  test_curl_form_energy.cpp
  test_curl_form_options.cpp
  test_curl_form_regularization.cpp
  test_curl_form_mapped.cpp
  test_shallow_water_stars.cpp
  test_shallow_water_statistics.cpp
  test_shallow_water_study_cases.cpp
  test_step_limiter.cpp
  test_moist_shallow_water.cpp
  test_compressible_euler.cpp
  test_fourth_order.cpp
  test_fourth_order_shallow_water.cpp
  test_equation_of_state.cpp
  test_problems.cpp
  test_statistics.cpp
  test_implicit.cpp
  test_graph.cpp
  test_point_nodes.cpp
  test_face_mean.cpp
  test_run_kinds.cpp
  test_hodge_laplacian.cpp
  test_hodge_eigen.cpp
  test_hodge_coefficients.cpp
  test_hodge_heat.cpp
  test_hodge_maps.cpp
  test_hodge_measures.cpp
  test_hodge_star.cpp
  test_hodge_tensors.cpp
  test_mesh_geometry.cpp
)
target_link_libraries(gemina-tests PRIVATE gemina GTest::gtest)
target_compile_definitions(gemina-tests PRIVATE GEMINA_SOURCE_DIR="${PROJECT_SOURCE_DIR}")

set(_gemina_test_env "OMP_NUM_THREADS=1;OMP_PROC_BIND=false")

# The sources read and write vectors through DecLib++ operators and graphs only: no VecGetArray outside
# the allowlisted loops (cmake/host-loop-allowlist.txt), of which there are none.
add_test(NAME no-host-loops COMMAND ${CMAKE_COMMAND} -DSOURCE_DIR=${PROJECT_SOURCE_DIR} -P
                                    ${PROJECT_SOURCE_DIR}/cmake/check_host_loops.cmake)
set_tests_properties(no-host-loops PROPERTIES LABELS "lint")
# Only the backend layer (src/discrete/, include/gemina/discrete/) names DecLib++'s structured-grid backend.
add_test(NAME backend-rule COMMAND ${CMAKE_COMMAND} -DSOURCE_DIR=${PROJECT_SOURCE_DIR} -P
                                   ${PROJECT_SOURCE_DIR}/cmake/check_backend.cmake)
set_tests_properties(backend-rule PROPERTIES LABELS "lint")

# Each GoogleTest suite on 1, 2 and 4 ranks is its own CTest entry (unit_np<N>/<Suite>; every test is
# collective), so `ctest -j 4` runs suites side by side. The longest suites are split into several entries.
# The 1-rank entries run first: most of a suite's time is compiling its kernels, on one rank, and the 2- and
# 4-rank entries, which hold as many cores, then find them in the kernel cache.
include(${PROJECT_SOURCE_DIR}/cmake/MpiGTestSuites.cmake)
add_mpi_gtest_suites(gemina-tests PREFIX unit RANKS 1 2 4 PREFLAGS ${_gemina_preflags}
                     POSTFLAGS ${MPIEXEC_POSTFLAGS} ENVIRONMENT ${_gemina_test_env} LABELS unit
                     SHARDS StepLimiterTest=8 CompressibleEuler=6 CurlFormOpen=4 ScaledRun=4 Graph=3 AdvectionOpen=2
                            MoistCrossEffects=2
                     DEPEND_ON_FIRST_RANK)

# The driver checks read statistics.h5 with h5py (tools/check_stats.py), as do the workflow tests.
find_package(Python3 COMPONENTS Interpreter)
set(_gemina_h5py_found FALSE)
if(Python3_FOUND)
  execute_process(COMMAND ${Python3_EXECUTABLE} -c "import yaml, numpy, h5py"
                  RESULT_VARIABLE _gemina_numpy_missing OUTPUT_QUIET ERROR_QUIET)
  if(_gemina_numpy_missing EQUAL 0)
    set(_gemina_h5py_found TRUE)
  endif()
endif()
if(NOT _gemina_h5py_found)
  message(STATUS "Python with PyYAML, numpy and h5py not found: the statistics checks of the driver runs, "
                 "the compressible Euler error checks and the workflow tests are not registered")
endif()

# The P0 gate through the driver: run the example and check its statistics file.
foreach(np IN ITEMS 1 2 4)
  set(_dir ${CMAKE_CURRENT_BINARY_DIR}/runs/tracer-2d-np${np})
  add_test(NAME gemina-run-tracer-2d-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-run> ${PROJECT_SOURCE_DIR}/configs/tracer-advection/tracer-2d.yaml
                   --output-dir ${_dir})
  set_tests_properties(gemina-run-tracer-2d-np${np} PROPERTIES PROCESSORS ${np}
                       ENVIRONMENT "${_gemina_test_env}" LABELS "driver" FIXTURES_SETUP tracer2d-np${np})
  if(_gemina_h5py_found)
    add_test(NAME check-tracer-2d-np${np}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_dir}/statistics.h5
                     --conserved mass_q --rtol 1e-13 --max error_q=0.08)
    set_tests_properties(check-tracer-2d-np${np} PROPERTIES FIXTURES_REQUIRED tracer2d-np${np} LABELS "driver")
  endif()
endforeach()

# The implicit example through the driver: Newton-Krylov stages at CFL 2 keep the mass to the solver tolerance.
foreach(np IN ITEMS 1 2 4)
  set(_dir ${CMAKE_CURRENT_BINARY_DIR}/runs/tracer-2d-implicit-np${np})
  add_test(NAME gemina-run-tracer-2d-implicit-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-run> ${PROJECT_SOURCE_DIR}/configs/tracer-advection/tracer-2d-implicit.yaml
                   --output-dir ${_dir})
  set_tests_properties(gemina-run-tracer-2d-implicit-np${np} PROPERTIES PROCESSORS ${np}
                       ENVIRONMENT "${_gemina_test_env}" LABELS "driver" FIXTURES_SETUP tracer2d-implicit-np${np})
  if(_gemina_h5py_found)
    add_test(NAME check-tracer-2d-implicit-np${np}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_dir}/statistics.h5
                     --conserved mass_q --rtol 1e-10 --max error_q=0.3)
    set_tests_properties(check-tracer-2d-implicit-np${np} PROPERTIES FIXTURES_REQUIRED tracer2d-implicit-np${np}
                         LABELS "driver")
  endif()
endforeach()

# The advection examples through the driver: each run's final error stays within about 1.5 times the
# measured one, and the columns that are invariants of the scheme are conserved.
set(_gemina_advection_examples
    "translate-1d|--max error_l2_q=4e-5"
    "compressible-scalar-3d|--max error_l2_q=0.08"
    "deformation-oneform-2d|--max error_l2_a=0.07"
    "density-rotation-2d|--max error_l2_q=0.027"
    "inflow-rotation-2d|--max error_l2_q=0.012"
    "momentum-vortex-2d|--max error_l2_m=0.035"
    "rotate-density-2d|--max error_l2_q=0.009 --conserved mass_q --rtol 1e-13"
    "skew-midpoint-2d|--conserved energy_q --rtol 1e-11"
    "vortex-vectors-2d|--max error_l2_y=0.021"
    "advected-density-2d|--max error_l2_rho=2e-4")
# Runs configs/<dir>/<name>.yaml through the driver on 1, 2 and 4 ranks and checks its statistics with
# tools/check_stats.py and the arguments in <entry> ("<name>|<checks>").
function(gemina_example_runs dir)
  foreach(entry IN LISTS ARGN)
    string(FIND "${entry}" "|" _bar)
    string(SUBSTRING "${entry}" 0 ${_bar} _name)
    math(EXPR _bar "${_bar} + 1")
    string(SUBSTRING "${entry}" ${_bar} -1 _checks)
    separate_arguments(_checks UNIX_COMMAND "${_checks}")
    foreach(np IN ITEMS 1 2 4)
      set(_dir ${CMAKE_CURRENT_BINARY_DIR}/runs/${_name}-np${np})
      add_test(NAME gemina-run-${_name}-np${np}
               COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                       $<TARGET_FILE:gemina-run> ${PROJECT_SOURCE_DIR}/configs/${dir}/${_name}.yaml
                       --output-dir ${_dir})
      set_tests_properties(gemina-run-${_name}-np${np} PROPERTIES PROCESSORS ${np}
                           ENVIRONMENT "${_gemina_test_env}" LABELS "driver" FIXTURES_SETUP ${_name}-np${np})
      if(_gemina_h5py_found)
        add_test(NAME check-${_name}-np${np}
                 COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_dir}/statistics.h5
                         ${_checks})
        set_tests_properties(check-${_name}-np${np} PROPERTIES FIXTURES_REQUIRED ${_name}-np${np} LABELS "driver")
      endif()
    endforeach()
  endforeach()
endfunction()
gemina_example_runs(tracer-advection ${_gemina_advection_examples})

# The Hodge Laplacian examples: steady runs (errors against the manufactured solution; a mixed 1-form through the
# Hodge-dual route; variable conductivity), eigen runs (eigenvalue errors and residuals; they need SLEPc; a layered
# dielectric), a heat flow whose maximum stays below the start's, and the exact decay of a 1-form mode.
set(_gemina_hodge_examples
    "poisson-2d|--max error_l2_u=0.0012 --max converged=1"
    "heat-2d|--max u_max=0.998"
    "poisson-1form-mixed-2d|--max error_weighted_star_u=0.005 --max error_du=0.006 --max error_delta_u=0.003 --max converged=1"
    "poisson-coefficients-2d|--max error_weighted_u=0.005 --max error_du=0.005 --max converged=1"
    "heat-mode-1form-2d|--max error_weighted_u=0.0002")
if(GEMINA_DECLIB_HAS_SLEPC)
  list(APPEND _gemina_hodge_examples "eigen-2d|--max max_eigenvalue_error=0.005 --max max_residual=1e-9"
       "eigen-1form-3d|--max max_eigenvalue_error=0.015 --max max_residual=1e-9"
       "eigen-1form-annulus-2d|--max max_eigenvalue_error=0.0001 --max max_residual=1e-9"
       "cavity-layers-2d|--max max_residual=1e-9")
endif()
gemina_example_runs(hodge-laplacian ${_gemina_hodge_examples})

# Every example config must at least validate.
file(GLOB _gemina_configs ${PROJECT_SOURCE_DIR}/configs/*/*.yaml)
foreach(cfg IN LISTS _gemina_configs)
  get_filename_component(_name ${cfg} NAME_WE)
  add_test(NAME validate-${_name} COMMAND $<TARGET_FILE:gemina-run> ${cfg} --validate)
  set_tests_properties(validate-${_name} PROPERTIES ENVIRONMENT "${_gemina_test_env}" LABELS "driver")
endforeach()

# The Python workflow tests, including the example sweep through this gemina-run.
if(_gemina_h5py_found)
  execute_process(COMMAND ${Python3_EXECUTABLE} -c "import pytest"
                  RESULT_VARIABLE _gemina_pytest_missing OUTPUT_QUIET ERROR_QUIET)
  if(_gemina_pytest_missing EQUAL 0)
    add_test(NAME workflows-pytest
             COMMAND ${Python3_EXECUTABLE} -m pytest -q ${PROJECT_SOURCE_DIR}/workflows/tests
                     -p no:cacheprovider --basetemp=${CMAKE_CURRENT_BINARY_DIR}/pytest)
    set_tests_properties(workflows-pytest PROPERTIES PROCESSORS 4 LABELS "workflows"
                         ENVIRONMENT "GEMINA_RUN=$<TARGET_FILE:gemina-run>;${_gemina_test_env}")
  else()
    message(STATUS "pytest not found: the workflow tests are not registered")
  endif()
endif()

# Maxwell through the driver: the dielectric cavity conserves energy to the
# solver tolerance and keeps dB and the interior charge at round-off.
foreach(np IN ITEMS 1 2 4)
  set(_dir ${CMAKE_CURRENT_BINARY_DIR}/runs/dielectric-cavity-np${np})
  add_test(NAME gemina-run-dielectric-cavity-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-run> ${PROJECT_SOURCE_DIR}/configs/maxwell/dielectric-cavity.yaml
                   --set timestepping.num_steps=20 --output-dir ${_dir})
  set_tests_properties(gemina-run-dielectric-cavity-np${np} PROPERTIES PROCESSORS ${np}
                       ENVIRONMENT "${_gemina_test_env}" LABELS "driver" FIXTURES_SETUP dielectric-np${np})
  if(_gemina_h5py_found)
    add_test(NAME check-dielectric-cavity-np${np}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_dir}/statistics.h5
                     --conserved energy --rtol 1e-12 --max max_divB=1e-13 --max charge_drift=1e-13)
    set_tests_properties(check-dielectric-cavity-np${np} PROPERTIES FIXTURES_REQUIRED dielectric-np${np} LABELS "driver")
  endif()
endforeach()

# Shallow water through the driver: the double vortex conserves energy with the
# energy-conserving integrator in Lie-Poisson and in curl form, and the moist double vortex conserves mass and
# total water to round-off through the split integrator.
foreach(np IN ITEMS 1 2 4)
  set(_dir ${CMAKE_CURRENT_BINARY_DIR}/runs/double-vortex-ec-np${np})
  add_test(NAME gemina-run-double-vortex-ec-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-run> ${PROJECT_SOURCE_DIR}/configs/shallow-water/double-vortex-ec.yaml
                   --set timestepping.final_time=null --set timestepping.num_steps=6 --set output.stats_every=1 --output-dir ${_dir})
  set_tests_properties(gemina-run-double-vortex-ec-np${np} PROPERTIES PROCESSORS ${np}
                       ENVIRONMENT "${_gemina_test_env}" LABELS "driver" FIXTURES_SETUP double-vortex-ec-np${np})
  set(_cdir ${CMAKE_CURRENT_BINARY_DIR}/runs/double-vortex-curl-form-np${np})
  add_test(NAME gemina-run-double-vortex-curl-form-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-run> ${PROJECT_SOURCE_DIR}/configs/shallow-water/double-vortex-curl-form.yaml
                   --set mesh.cells=[32,32] --set timestepping.final_time=null --set timestepping.num_steps=6
                   --set output.stats_every=1 --set output.fields_every=3 --output-dir ${_cdir})
  set_tests_properties(gemina-run-double-vortex-curl-form-np${np} PROPERTIES PROCESSORS ${np}
                       ENVIRONMENT "${_gemina_test_env}" LABELS "driver" FIXTURES_SETUP double-vortex-curl-form-np${np})
  set(_mdir ${CMAKE_CURRENT_BINARY_DIR}/runs/double-vortex-moist-np${np})
  add_test(NAME gemina-run-double-vortex-moist-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-run> ${PROJECT_SOURCE_DIR}/configs/shallow-water/double-vortex-moist.yaml
                   --set mesh.cells=[32,32] --set timestepping.final_time=null --set timestepping.num_steps=20 --set output.stats_every=5
                   --output-dir ${_mdir})
  set_tests_properties(gemina-run-double-vortex-moist-np${np} PROPERTIES PROCESSORS ${np}
                       ENVIRONMENT "${_gemina_test_env}" LABELS "driver" FIXTURES_SETUP double-vortex-moist-np${np})
  if(_gemina_h5py_found)
    add_test(NAME check-double-vortex-ec-np${np}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_dir}/statistics.h5
                     --conserved energy --conserved mass_h --conserved mass_S --rtol 1e-13)
    set_tests_properties(check-double-vortex-ec-np${np} PROPERTIES FIXTURES_REQUIRED double-vortex-ec-np${np}
                         LABELS "driver")
    add_test(NAME check-double-vortex-curl-form-np${np}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_cdir}/statistics.h5
                     --conserved energy --conserved mass_h --conserved mass_S --conserved total_vorticity --rtol 1e-13)
    set_tests_properties(check-double-vortex-curl-form-np${np} PROPERTIES FIXTURES_REQUIRED
                         double-vortex-curl-form-np${np} LABELS "driver")
    add_test(NAME check-double-vortex-moist-np${np}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_mdir}/statistics.h5
                     --conserved total_water --conserved mass_h --rtol 1e-13)
    set_tests_properties(check-double-vortex-moist-np${np} PROPERTIES FIXTURES_REQUIRED double-vortex-moist-np${np}
                         LABELS "driver")
  endif()
endforeach()

# Compressible Euler through the driver, against stored baselines (measured errors plus about 10%).
# Sod's shock tube at 400 cells: L1 errors against the exact solution (measured rho 5.14e-3,
# u 1.19e-2, p 4.67e-3); the entropy never decreases and mass is conserved, since no wave reaches
# the transmissive ends by t = 0.2. The same with the minbee-limited wavespeed viscosity (measured
# rho 4.14e-3, u 5.67e-3, p 2.69e-3). Lax-Liu configuration 3 at 64^2: L1 differences from a
# 256^2 run of the same config averaged down to 64^2 (workflows/gemina_workflows/data/lax_liu;
# measured rho 5.98e-2, u and v 4.66e-2, p 6.91e-2). All with Gibbs-Duhem face means and the
# symmetric-stress viscous regularization. Sod's tube with the Guermond-Popov target, the
# second-difference sensor and the convex limiter (measured rho 6.70e-3, u 6.66e-3, p 3.63e-3): also no
# cell whose low-order update leaves the invariant set at the end. Toro's double rarefaction with that
# scheme and expanding_faces (measured rho 6.33e-3, u 1.41e-2, p 2.90e-3; without expanding_faces
# 7.25e-3, 2.62e-2, 4.15e-3). The gas leaves through both ends there, so its mass and entropy are not
# checked; at most a quarter of the faces is upwinded at the end (measured 0.19).
foreach(np IN ITEMS 1 2 4)
  set(_dir ${CMAKE_CURRENT_BINARY_DIR}/runs/riemann-sod-np${np})
  add_test(NAME gemina-run-riemann-sod-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-run> ${PROJECT_SOURCE_DIR}/configs/compressible-euler/riemann-sod.yaml
                   --set output.stats_every=1 --output-dir ${_dir})
  set_tests_properties(gemina-run-riemann-sod-np${np} PROPERTIES PROCESSORS ${np}
                       ENVIRONMENT "${_gemina_test_env}" LABELS "driver" FIXTURES_SETUP riemann-sod-np${np})
  set(_mdir ${CMAKE_CURRENT_BINARY_DIR}/runs/riemann-sod-minbee-np${np})
  add_test(NAME gemina-run-riemann-sod-minbee-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-run> ${PROJECT_SOURCE_DIR}/configs/compressible-euler/riemann-sod-minbee.yaml
                   --set output.stats_every=1 --output-dir ${_mdir})
  set_tests_properties(gemina-run-riemann-sod-minbee-np${np} PROPERTIES PROCESSORS ${np}
                       ENVIRONMENT "${_gemina_test_env}" LABELS "driver" FIXTURES_SETUP riemann-sod-minbee-np${np})
  set(_cdir ${CMAKE_CURRENT_BINARY_DIR}/runs/riemann-sod-convex-limiter-np${np})
  add_test(NAME gemina-run-riemann-sod-convex-limiter-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-run> ${PROJECT_SOURCE_DIR}/configs/compressible-euler/riemann-sod-convex-limiter.yaml
                   --set output.stats_every=1 --output-dir ${_cdir})
  set_tests_properties(gemina-run-riemann-sod-convex-limiter-np${np} PROPERTIES PROCESSORS ${np}
                       ENVIRONMENT "${_gemina_test_env}" LABELS "driver"
                       FIXTURES_SETUP riemann-sod-convex-limiter-np${np})
  set(_edir ${CMAKE_CURRENT_BINARY_DIR}/runs/riemann-toro-2-expanding-faces-np${np})
  add_test(NAME gemina-run-riemann-toro-2-expanding-faces-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-run>
                   ${PROJECT_SOURCE_DIR}/configs/compressible-euler/riemann-toro-2-expanding-faces.yaml
                   --set output.stats_every=1 --output-dir ${_edir})
  set_tests_properties(gemina-run-riemann-toro-2-expanding-faces-np${np} PROPERTIES PROCESSORS ${np}
                       ENVIRONMENT "${_gemina_test_env}" LABELS "driver"
                       FIXTURES_SETUP riemann-toro-2-expanding-faces-np${np})
  set(_tdir ${CMAKE_CURRENT_BINARY_DIR}/runs/riemann-toro-3-energy-conserving-np${np})
  add_test(NAME gemina-run-riemann-toro-3-energy-conserving-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-run>
                   ${PROJECT_SOURCE_DIR}/configs/compressible-euler/riemann-toro-3-energy-conserving.yaml
                   --set output.stats_every=1 --output-dir ${_tdir})
  set_tests_properties(gemina-run-riemann-toro-3-energy-conserving-np${np} PROPERTIES PROCESSORS ${np}
                       ENVIRONMENT "${_gemina_test_env}" LABELS "driver"
                       FIXTURES_SETUP riemann-toro-3-energy-conserving-np${np})
  set(_sdir ${CMAKE_CURRENT_BINARY_DIR}/runs/riemann-toro-3-energy-conserving-large-step-np${np})
  add_test(NAME gemina-run-riemann-toro-3-energy-conserving-large-step-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-run>
                   ${PROJECT_SOURCE_DIR}/configs/compressible-euler/riemann-toro-3-energy-conserving-large-step.yaml
                   --set output.stats_every=1 --output-dir ${_sdir})
  set_tests_properties(gemina-run-riemann-toro-3-energy-conserving-large-step-np${np} PROPERTIES PROCESSORS ${np}
                       ENVIRONMENT "${_gemina_test_env}" LABELS "driver"
                       FIXTURES_SETUP riemann-toro-3-energy-conserving-large-step-np${np})
  set(_ldir ${CMAKE_CURRENT_BINARY_DIR}/runs/lax-liu-3-np${np})
  add_test(NAME gemina-run-lax-liu-3-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-run> ${PROJECT_SOURCE_DIR}/configs/compressible-euler/lax-liu-3.yaml
                   --output-dir ${_ldir})
  set_tests_properties(gemina-run-lax-liu-3-np${np} PROPERTIES PROCESSORS ${np}
                       ENVIRONMENT "${_gemina_test_env}" LABELS "driver" FIXTURES_SETUP lax-liu-3-np${np})
  if(_gemina_h5py_found)
    add_test(NAME check-riemann-sod-stats-np${np}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_dir}/statistics.h5
                     --nondecreasing entropy --conserved mass_rho --rtol 1e-13)
    set_tests_properties(check-riemann-sod-stats-np${np} PROPERTIES FIXTURES_REQUIRED riemann-sod-np${np} LABELS "driver")
    add_test(NAME check-riemann-sod-minbee-stats-np${np}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_mdir}/statistics.h5
                     --nondecreasing entropy --conserved mass_rho --rtol 1e-13)
    set_tests_properties(check-riemann-sod-minbee-stats-np${np} PROPERTIES FIXTURES_REQUIRED riemann-sod-minbee-np${np}
                         LABELS "driver")
    add_test(NAME check-riemann-sod-convex-limiter-stats-np${np}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_cdir}/statistics.h5
                     --nondecreasing entropy --conserved mass_rho --rtol 1e-13 --max low_order_violations=0)
    set_tests_properties(check-riemann-sod-convex-limiter-stats-np${np} PROPERTIES
                         FIXTURES_REQUIRED riemann-sod-convex-limiter-np${np} LABELS "driver")
  endif()
  if(_gemina_h5py_found)
    add_test(NAME check-riemann-toro-2-expanding-faces-stats-np${np}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_edir}/statistics.h5
                     --max low_order_violations=0 --max expanding_faces=0.25)
    set_tests_properties(check-riemann-toro-2-expanding-faces-stats-np${np} PROPERTIES
                         FIXTURES_REQUIRED riemann-toro-2-expanding-faces-np${np} LABELS "driver")
  endif()
  if(_gemina_h5py_found)
    add_test(NAME check-riemann-toro-3-energy-conserving-stats-np${np}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_tdir}/statistics.h5
                     --nondecreasing entropy --max low_order_violations=0 --max solver_iterations=3)
    set_tests_properties(check-riemann-toro-3-energy-conserving-stats-np${np} PROPERTIES
                         FIXTURES_REQUIRED riemann-toro-3-energy-conserving-np${np} LABELS "driver")
  endif()
  if(_gemina_h5py_found)
    add_test(NAME check-riemann-toro-3-energy-conserving-large-step-stats-np${np}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_sdir}/statistics.h5
                     --nondecreasing entropy --max low_order_violations=0 --max solver_iterations=3
                     --max low_order_substeps=3)
    set_tests_properties(check-riemann-toro-3-energy-conserving-large-step-stats-np${np} PROPERTIES
                         FIXTURES_REQUIRED riemann-toro-3-energy-conserving-large-step-np${np} LABELS "driver")
  endif()
  if(_gemina_h5py_found)
    add_test(NAME check-riemann-toro-3-energy-conserving-large-step-error-np${np}
             COMMAND ${Python3_EXECUTABLE} -m gemina_workflows.euler error ${_sdir}
                     --max rho=1.45e-1 --max u=2.3e-1 --max p=4.8
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/workflows)
    set_tests_properties(check-riemann-toro-3-energy-conserving-large-step-error-np${np} PROPERTIES
                         FIXTURES_REQUIRED riemann-toro-3-energy-conserving-large-step-np${np} LABELS "driver")
    add_test(NAME check-riemann-toro-3-energy-conserving-error-np${np}
             COMMAND ${Python3_EXECUTABLE} -m gemina_workflows.euler error ${_tdir}
                     --max rho=1.45e-1 --max u=2.3e-1 --max p=4.8
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/workflows)
    set_tests_properties(check-riemann-toro-3-energy-conserving-error-np${np} PROPERTIES
                         FIXTURES_REQUIRED riemann-toro-3-energy-conserving-np${np} LABELS "driver")
    add_test(NAME check-riemann-toro-2-expanding-faces-error-np${np}
             COMMAND ${Python3_EXECUTABLE} -m gemina_workflows.euler error ${_edir}
                     --max rho=7.0e-3 --max u=1.6e-2 --max p=3.2e-3
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/workflows)
    set_tests_properties(check-riemann-toro-2-expanding-faces-error-np${np} PROPERTIES
                         FIXTURES_REQUIRED riemann-toro-2-expanding-faces-np${np} LABELS "driver")
    add_test(NAME check-riemann-sod-convex-limiter-error-np${np}
             COMMAND ${Python3_EXECUTABLE} -m gemina_workflows.euler error ${_cdir}
                     --max rho=7.4e-3 --max u=7.4e-3 --max p=4.0e-3
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/workflows)
    set_tests_properties(check-riemann-sod-convex-limiter-error-np${np} PROPERTIES
                         FIXTURES_REQUIRED riemann-sod-convex-limiter-np${np} LABELS "driver")
    add_test(NAME check-riemann-sod-error-np${np}
             COMMAND ${Python3_EXECUTABLE} -m gemina_workflows.euler error ${_dir}
                     --max rho=5.8e-3 --max u=1.5e-2 --max p=5.6e-3
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/workflows)
    set_tests_properties(check-riemann-sod-error-np${np} PROPERTIES FIXTURES_REQUIRED riemann-sod-np${np} LABELS "driver")
    add_test(NAME check-riemann-sod-minbee-error-np${np}
             COMMAND ${Python3_EXECUTABLE} -m gemina_workflows.euler error ${_mdir}
                     --max rho=5.7e-3 --max u=1.02e-2 --max p=4.9e-3
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/workflows)
    set_tests_properties(check-riemann-sod-minbee-error-np${np} PROPERTIES FIXTURES_REQUIRED riemann-sod-minbee-np${np}
                         LABELS "driver")
    add_test(NAME check-lax-liu-3-np${np}
             COMMAND ${Python3_EXECUTABLE} -m gemina_workflows.euler compare ${_ldir}
                     --reference gemina_workflows/data/lax_liu/config-3-64.npz
                     --max rho=6.6e-2 --max u=5.1e-2 --max v=5.1e-2 --max p=7.6e-2
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/workflows)
    set_tests_properties(check-lax-liu-3-np${np} PROPERTIES FIXTURES_REQUIRED lax-liu-3-np${np} LABELS "driver")
  endif()
endforeach()
