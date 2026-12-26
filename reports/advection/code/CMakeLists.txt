# The measurements of the advection report: DecLib++'s operators, driven directly.
# cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=<DecLib install> -DDECLIB_SOURCE=<DecLib checkout>
cmake_minimum_required(VERSION 3.20)
project(kform_study CXX)
set(DECLIB_SOURCE "" CACHE PATH "DecLib++ checkout, for the helpers of its tests (grids, reconstruction specs)")
find_package(DecLib REQUIRED)
find_package(GTest REQUIRED)
add_executable(kform_study kform_study.cpp)
target_include_directories(kform_study PRIVATE ${DECLIB_SOURCE}/tests)
target_link_libraries(kform_study PRIVATE DecLib::declib GTest::gtest)
