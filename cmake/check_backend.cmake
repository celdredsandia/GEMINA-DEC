# Fails if a C++ source outside the backend layer (src/discrete/, include/gemina/discrete/) names the DecLib++
# structured-grid backend (declib::stag or the declib/stag headers): models, systems, integrators and tests reach
# the mesh through DecContext and DecLib++'s backend-neutral forms and operators.
# Run as: cmake -DSOURCE_DIR=<GEMINA-DEC source tree> -P cmake/check_backend.cmake
if(NOT SOURCE_DIR)
  message(FATAL_ERROR "check_backend: pass -DSOURCE_DIR=<source tree>")
endif()

file(GLOB_RECURSE _sources RELATIVE "${SOURCE_DIR}"
     "${SOURCE_DIR}/src/*.cpp" "${SOURCE_DIR}/src/*.hpp" "${SOURCE_DIR}/include/*.hpp"
     "${SOURCE_DIR}/tests/*.cpp" "${SOURCE_DIR}/tests/*.hpp" "${SOURCE_DIR}/apps/*.cpp")
set(_failures "")
foreach(_src IN LISTS _sources)
  if(_src MATCHES "^(src|include/gemina)/discrete/")
    continue()
  endif()
  file(STRINGS "${SOURCE_DIR}/${_src}" _hits REGEX "declib::stag|declib/stag")
  list(LENGTH _hits _n)
  if(_n GREATER 0)
    string(APPEND _failures "\n  ${_src}: ${_n} line(s) name declib::stag")
  endif()
endforeach()

if(_failures)
  message(FATAL_ERROR "Only src/discrete/ and include/gemina/discrete/ may name the DecLib++ backend:${_failures}")
endif()
message(STATUS "check_backend: only the backend layer names declib::stag")
