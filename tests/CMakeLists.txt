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
  test_maxwell.cpp
  test_shallow_water.cpp
  test_compressible_euler.cpp
)
target_link_libraries(gemina-tests PRIVATE gemina GTest::gtest)
target_compile_definitions(gemina-tests PRIVATE GEMINA_SOURCE_DIR="${PROJECT_SOURCE_DIR}")

set(_gemina_test_env "OMP_NUM_THREADS=1;OMP_PROC_BIND=false")

# The whole GoogleTest suite on 1, 2 and 4 ranks: every test is collective.
foreach(np IN ITEMS 1 2 4)
  add_test(NAME unit-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-tests> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(unit-np${np} PROPERTIES PROCESSORS ${np} ENVIRONMENT "${_gemina_test_env}" LABELS "unit")
endforeach()

# The P0 gate through the driver: run the example and check its statistics file.
find_package(Python3 COMPONENTS Interpreter)
foreach(np IN ITEMS 1 2 4)
  set(_dir ${CMAKE_CURRENT_BINARY_DIR}/runs/tracer-2d-np${np})
  add_test(NAME gemina-run-tracer-2d-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-run> ${PROJECT_SOURCE_DIR}/configs/tracer-advection/tracer-2d.yaml
                   --output-dir ${_dir})
  set_tests_properties(gemina-run-tracer-2d-np${np} PROPERTIES PROCESSORS ${np}
                       ENVIRONMENT "${_gemina_test_env}" LABELS "driver" FIXTURES_SETUP tracer2d-np${np})
  if(Python3_FOUND)
    add_test(NAME check-tracer-2d-np${np}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_dir}/statistics.csv
                     --conserved mass_q --rtol 1e-13 --max error_q=0.08)
    set_tests_properties(check-tracer-2d-np${np} PROPERTIES FIXTURES_REQUIRED tracer2d-np${np} LABELS "driver")
  endif()
endforeach()

# Every example config must at least validate.
file(GLOB _gemina_configs ${PROJECT_SOURCE_DIR}/configs/*/*.yaml)
foreach(cfg IN LISTS _gemina_configs)
  get_filename_component(_name ${cfg} NAME_WE)
  add_test(NAME validate-${_name} COMMAND $<TARGET_FILE:gemina-run> ${cfg} --validate)
  set_tests_properties(validate-${_name} PROPERTIES ENVIRONMENT "${_gemina_test_env}" LABELS "driver")
endforeach()

# The Python workflow tests, including the example sweep through this gemina-run.
if(Python3_FOUND)
  execute_process(COMMAND ${Python3_EXECUTABLE} -c "import pytest, yaml"
                  RESULT_VARIABLE _gemina_pytest_missing OUTPUT_QUIET ERROR_QUIET)
  if(_gemina_pytest_missing EQUAL 0)
    add_test(NAME workflows-pytest
             COMMAND ${Python3_EXECUTABLE} -m pytest -q ${PROJECT_SOURCE_DIR}/workflows/tests
                     -p no:cacheprovider --basetemp=${CMAKE_CURRENT_BINARY_DIR}/pytest)
    set_tests_properties(workflows-pytest PROPERTIES PROCESSORS 4 LABELS "workflows"
                         ENVIRONMENT "GEMINA_RUN=$<TARGET_FILE:gemina-run>;${_gemina_test_env}")
  else()
    message(STATUS "pytest or PyYAML not found: the workflow tests are not registered")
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
  if(Python3_FOUND)
    add_test(NAME check-dielectric-cavity-np${np}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_dir}/statistics.csv
                     --conserved energy --rtol 1e-12 --max max_divB=1e-13 --max charge_drift=1e-13)
    set_tests_properties(check-dielectric-cavity-np${np} PROPERTIES FIXTURES_REQUIRED dielectric-np${np} LABELS "driver")
  endif()
endforeach()

# Shallow water through the driver: the double vortex conserves energy with the
# energy-conserving integrator, and the moist double vortex conserves mass and
# total water to round-off through the split integrator.
foreach(np IN ITEMS 1 2 4)
  set(_dir ${CMAKE_CURRENT_BINARY_DIR}/runs/double-vortex-ec-np${np})
  add_test(NAME gemina-run-double-vortex-ec-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-run> ${PROJECT_SOURCE_DIR}/configs/shallow-water/double-vortex-ec.yaml
                   --set timestepping.final_time=null --set timestepping.num_steps=6 --set output.stats_every=1 --output-dir ${_dir})
  set_tests_properties(gemina-run-double-vortex-ec-np${np} PROPERTIES PROCESSORS ${np}
                       ENVIRONMENT "${_gemina_test_env}" LABELS "driver" FIXTURES_SETUP double-vortex-ec-np${np})
  set(_mdir ${CMAKE_CURRENT_BINARY_DIR}/runs/double-vortex-moist-np${np})
  add_test(NAME gemina-run-double-vortex-moist-np${np}
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_gemina_preflags}
                   $<TARGET_FILE:gemina-run> ${PROJECT_SOURCE_DIR}/configs/shallow-water/double-vortex-moist.yaml
                   --set mesh.cells=[32,32] --set timestepping.final_time=null --set timestepping.num_steps=20 --set output.stats_every=5
                   --output-dir ${_mdir})
  set_tests_properties(gemina-run-double-vortex-moist-np${np} PROPERTIES PROCESSORS ${np}
                       ENVIRONMENT "${_gemina_test_env}" LABELS "driver" FIXTURES_SETUP double-vortex-moist-np${np})
  if(Python3_FOUND)
    add_test(NAME check-double-vortex-ec-np${np}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_dir}/statistics.csv
                     --conserved energy --conserved mass_h --conserved mass_S --rtol 1e-13)
    set_tests_properties(check-double-vortex-ec-np${np} PROPERTIES FIXTURES_REQUIRED double-vortex-ec-np${np}
                         LABELS "driver")
    add_test(NAME check-double-vortex-moist-np${np}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_stats.py ${_mdir}/statistics.csv
                     --conserved total_water --conserved mass_h --rtol 1e-13)
    set_tests_properties(check-double-vortex-moist-np${np} PROPERTIES FIXTURES_REQUIRED double-vortex-moist-np${np}
                         LABELS "driver")
  endif()
endforeach()
