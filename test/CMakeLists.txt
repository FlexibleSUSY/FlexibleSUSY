#  ====================================================================
#  This file is part of FlexibleSUSY.
#
#  FlexibleSUSY is free software: you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published
#  by the Free Software Foundation, either version 3 of the License,
#  or (at your option) any later version.
#
#  FlexibleSUSY is distributed in the hope that it will be useful, but
#  WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
#  General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with FlexibleSUSY.  If not, see
#  <http://www.gnu.org/licenses/>.
#  ====================================================================

# The test suite of test/module.mk in CTest.  The tests themselves are
# listed in tests.cmake, translated from test/module.mk.
#
#   ctest -L compiled|shell|meta     one kind of test
#   ctest -R <regex>                 tests by name (test_SM_.*\.x)

find_package(Boost 1.62 REQUIRED COMPONENTS unit_test_framework)

include(FlexibleSUSYTests)

set(FLEXIBLESUSY_TEST_LOOP_LIBRARY "$ENV{FLEXIBLESUSY_LOOP_LIBRARY}" CACHE STRING
  "Loop library of the FlexibleDecay tests (1 or 2; as FLEXIBLESUSY_LOOP_LIBRARY at make time)")

# libtest
add_library(fs_test_utils STATIC error_count.cpp run_cmd.cpp stopwatch.cpp)
target_link_libraries(fs_test_utils PUBLIC FlexibleSUSY::flexisusy)

# libpv: Passarino-Veltman functions of softsusy, kept apart from the
# loop library
add_library(fs_test_pv STATIC pv.cpp)
target_link_libraries(fs_test_pv PUBLIC FlexibleSUSY::flexisusy)

# the copy of SOFTSUSY the tests compare with
set(_softsusy_src
  conversion.cpp def.cpp diagonalization.cpp flavoursoft.cpp linalg.cpp
  lowe_legacy.cpp mssmUtils.cpp nmssmUtils.cpp nmssmsoftpars.cpp
  nmssmsoftsusy.cpp nmssmsusy.cpp numerics_legacy.cpp physpars.cpp rge.cpp
  rk_legacy.cpp susy.cpp tensor.cpp utils.cpp)
if("two_scale" IN_LIST FLEXIBLESUSY_SOLVERS)
  file(GLOB _softsusy_two_scale RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/SOFTSUSY"
    "${CMAKE_CURRENT_SOURCE_DIR}/SOFTSUSY/Softsusy*MSSM_two_scale*.cpp")
  list(APPEND _softsusy_src ${_softsusy_two_scale})
endif()
list(TRANSFORM _softsusy_src PREPEND "SOFTSUSY/")
add_library(fs_test_softsusy STATIC ${_softsusy_src})
target_include_directories(fs_test_softsusy PUBLIC SOFTSUSY)
target_link_libraries(fs_test_softsusy PUBLIC
  FlexibleSUSY::model_specific_MSSM_higgs FlexibleSUSY::model_specific_NMSSM_higgs
  FlexibleSUSY::flexisusy)
foreach(_exe IN ITEMS run_softpoint run_softsusy)
  add_executable(${_exe} SOFTSUSY/${_exe}.cpp)
  target_link_libraries(${_exe} PRIVATE fs_test_softsusy)
  set_target_properties(${_exe} PROPERTIES
    SUFFIX ".x" RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/test/SOFTSUSY")
endforeach()

# what every test links (the make rule of test_%.x)
add_library(fs_test_common INTERFACE)
target_include_directories(fs_test_common INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(fs_test_common INTERFACE
  fs_test_softsusy fs_test_utils fs_test_pv Boost::unit_test_framework)
foreach(_mod IN ITEMS SM SM_thresholds SplitMSSM MSSM_higgs MSSM_thresholds NMSSM_higgs)
  target_link_libraries(fs_test_common INTERFACE FlexibleSUSY::model_specific_${_mod})
endforeach()

fs_test_mirror_layout()
fs_test_write_config_script()

include(tests.cmake)

# test_linalg2.cpp is compiled in 8 parts (test_linalg2_part<i>.x)
foreach(_i RANGE 1 8)
  add_executable(test_linalg2_part${_i} test_linalg2.cpp)
  target_compile_definitions(test_linalg2_part${_i} PRIVATE TEST_LINALG2_PART${_i})
  target_link_libraries(test_linalg2_part${_i} PRIVATE fs_test_common)
  set_target_properties(test_linalg2_part${_i} PROPERTIES
    SUFFIX ".x" RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/test")
  add_test(NAME test_linalg2_part${_i}.x COMMAND test_linalg2_part${_i} --log_level=test_suite
    WORKING_DIRECTORY "${CMAKE_BINARY_DIR}")
  set_tests_properties(test_linalg2_part${_i}.x PROPERTIES
    LABELS compiled ENVIRONMENT "BOOST_TEST_CATCH_SYSTEM_ERRORS=no")
endforeach()

# test_looplibrary_environment.sh runs test_looplibrary_environment.x
if(TEST test_looplibrary_environment.sh AND TEST test_looplibrary_environment.x)
  set_tests_properties(test_looplibrary_environment.sh PROPERTIES
    DEPENDS test_looplibrary_environment.x)
endif()

get_property(_tests GLOBAL PROPERTY FLEXIBLESUSY_TESTS)
get_property(_skipped GLOBAL PROPERTY FLEXIBLESUSY_SKIPPED_TESTS)
list(LENGTH _tests _n_tests)
list(LENGTH _skipped _n_skipped)
math(EXPR _n_tests "${_n_tests} + 8")
message(STATUS "Test suite: ${_n_tests} tests, ${_n_skipped} not added "
  "(list: ${CMAKE_BINARY_DIR}/test/skipped_tests.txt)")
list(JOIN _skipped "\n" _skipped)
file(WRITE "${CMAKE_BINARY_DIR}/test/skipped_tests.txt" "${_skipped}\n")

# tests.cmake must list the tests of test/module.mk
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_FOUND)
  add_test(NAME tests.cmake_up_to_date
    COMMAND Python3::Interpreter "${FLEXIBLESUSY_SOURCE_DIR}/cmake/translate_test_mk.py"
            "${FLEXIBLESUSY_SOURCE_DIR}" --check)
  set_tests_properties(tests.cmake_up_to_date PROPERTIES LABELS shell)
endif()

# the comparison of the outputs with a make build
add_subdirectory(cmake)
