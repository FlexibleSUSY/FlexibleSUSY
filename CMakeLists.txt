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


# CMake build of FlexibleSUSY's C++ code (prototype, TODO 56 stage 1).
#
# It compiles code that the meta code has generated before: run the
# code generation first (./configure --disable-compile && make), or
# use a package exported with `make install-src`.  CMake doesn't run
# Mathematica.
#
#   cmake -S . -B build -G Ninja -DFLEXIBLESUSY_MODELS="SM;MSSM"
#   cmake --build build
#   ctest --test-dir build

# 3.21: presets; policies up to 4.5 are NEW (CMP0167: Boost is found
# through its BoostConfig.cmake, which needs Boost >= 1.70)
cmake_minimum_required(VERSION 3.21...4.5)

# The version is defined in configure (lines FLEXIBLESUSY_MAJOR=... at
# its top), which writes config/flexiblesusy-version; a fresh checkout
# has only configure.
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/configure" _fs_version_lines
  REGEX "^FLEXIBLESUSY_(MAJOR|MINOR|PATCH|EXTRA)=" LIMIT_COUNT 4)
foreach(_line IN LISTS _fs_version_lines)
  if(_line MATCHES "^FLEXIBLESUSY_([A-Z]+)=\"?([^\"]*)\"?$")
    set(_fs_version_${CMAKE_MATCH_1} "${CMAKE_MATCH_2}")
  endif()
endforeach()

project(FlexibleSUSY
  VERSION ${_fs_version_MAJOR}.${_fs_version_MINOR}.${_fs_version_PATCH}
  DESCRIPTION "Spectrum generator generator for BSM models"
  HOMEPAGE_URL "https://flexiblesusy.hepforge.org"
  LANGUAGES CXX)
set(FLEXIBLESUSY_VERSION_EXTRA "${_fs_version_EXTRA}")
set(FLEXIBLESUSY_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}")

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

include(GNUInstallDirs)
include(CMakeDependentOption)

#_____________________________________________________________________
# options

set(FLEXIBLESUSY_MODELS "" CACHE STRING
  "Models to build (list of directories in models/ with generated code)")
set(FLEXIBLESUSY_SOLVERS "two_scale;semi_analytic;shooting" CACHE STRING
  "BVP solvers to build")
set(FLEXIBLESUSY_LOOP_LIBRARIES "" CACHE STRING
  "Loop libraries besides softsusy: collier, looptools or fflite")

option(FLEXIBLESUSY_ENABLE_SQLITE "Enable the SQLite output" ON)
option(FLEXIBLESUSY_ENABLE_THREADS "Enable multi-threading" ON)
option(FLEXIBLESUSY_ENABLE_COLORS "Colored terminal output" OFF)
option(FLEXIBLESUSY_ENABLE_DEBUG "Debug output" OFF)
option(FLEXIBLESUSY_ENABLE_VERBOSE "Verbose output" OFF)
option(FLEXIBLESUSY_ENABLE_SILENT "Silent mode" OFF)
option(FLEXIBLESUSY_CHECK_EIGENVALUE_ERROR "Check eigenvalue errors" OFF)
set(FLEXIBLESUSY_SARAH_VERSION "unknown" CACHE STRING
  "SARAH version the code was generated with (written to config.h)")
set(FLEXIBLESUSY_MATHEMATICA_VERSION "0" CACHE STRING
  "Mathematica version the code was generated with (written to config.h)")
# Optional libraries: AUTO uses them when they are found (as configure),
# ON requires them, OFF leaves them out.  Point to an installation with
# <Package>_ROOT (GM2Calc_ROOT, Himalaya_ROOT, TSIL_ROOT, HiggsTools_ROOT,
# MathematicaLibraryLink_ROOT).  Lilith is used when
# FLEXIBLESUSY_LILITH_DIR is set (as configure --with-lilith).
foreach(_pkg IN ITEMS GM2CALC HIMALAYA TSIL HIGGSTOOLS LIBRARYLINK)
  set(FLEXIBLESUSY_ENABLE_${_pkg} AUTO CACHE STRING "Use ${_pkg} (AUTO, ON or OFF)")
  set_property(CACHE FLEXIBLESUSY_ENABLE_${_pkg} PROPERTY STRINGS AUTO ON OFF)
endforeach()
set(FLEXIBLESUSY_LILITH_DIR "" CACHE PATH
  "Lilith's root directory (with lilith/c-api/lilith.h): enables the Lilith interface")
option(BUILD_TESTING "Build the tests" ON)
option(FLEXIBLESUSY_ENABLE_TESTSUITE
  "Build the test suite of test/ (part of the default target) and register it with CTest" OFF)
find_program(FLEXIBLESUSY_MATHEMATICA_KERNEL NAMES math WolframKernel MathKernel
  DOC "Mathematica kernel for the code generation")
if(FLEXIBLESUSY_MATHEMATICA_KERNEL AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/meta/FlexibleSUSY.m")
  set(_fs_meta_default ON)
else()
  set(_fs_meta_default OFF)
endif()
option(FLEXIBLESUSY_ENABLE_META
  "Generate the models' code with Mathematica (into the build directory); OFF: compile the code in models/ generated before (exported packages)"
  ${_fs_meta_default})

# no in-source builds: they would mix the object files with the
# makefile build
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR)
  message(FATAL_ERROR "Build out of the source tree: cmake -S . -B build")
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
# no C++20 modules: skip the dependency scan of every source file
set(CMAKE_CXX_SCAN_FOR_MODULES OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

#_____________________________________________________________________
# compiler and standard library (configure: check_cxx_std_library)

if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 10.1)
  message(FATAL_ERROR "FlexibleSUSY needs g++ >= 10.1")
elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang" AND NOT CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang"
       AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 10)
  message(FATAL_ERROR "FlexibleSUSY needs clang++ >= 10")
endif()

include(CheckCXXSourceCompiles)
set(CMAKE_REQUIRED_FLAGS "-std=c++20")
check_cxx_source_compiles([=[
#include <concepts>
#include <numbers>
#include <span>
int main() { std::span<const double> s; return static_cast<int>(s.size() + std::numbers::pi > 0); }
]=] FLEXIBLESUSY_HAVE_CXX20_LIBRARY)
unset(CMAKE_REQUIRED_FLAGS)
if(NOT FLEXIBLESUSY_HAVE_CXX20_LIBRARY)
  message(FATAL_ERROR "The C++ standard library lacks <concepts>, <span> or <numbers> (libstdc++ >= 10 needed)")
endif()

#_____________________________________________________________________
# dependencies

# no version in the request: Eigen's package file accepts only the
# same major version (Eigen 5 rejects a request for 3.3)
find_package(Eigen3 REQUIRED NO_MODULE)
if(Eigen3_VERSION VERSION_LESS 3.3)
  message(FATAL_ERROR "FlexibleSUSY needs Eigen >= 3.3, found ${Eigen3_VERSION}")
endif()
find_package(Boost 1.62 REQUIRED)
if(Boost_VERSION VERSION_GREATER_EQUAL 1.64 AND Boost_VERSION VERSION_LESS 1.65)
  message(FATAL_ERROR "Boost 1.64 is not supported (its odeint doesn't compile)")
endif()
find_package(GSL 2.0 REQUIRED)
find_package(Threads REQUIRED)
if(FLEXIBLESUSY_ENABLE_SQLITE)
  find_package(SQLite3 REQUIRED)
endif()

set(FLEXIBLESUSY_ENABLE_COLLIER OFF)
set(FLEXIBLESUSY_ENABLE_LOOPTOOLS OFF)
set(FLEXIBLESUSY_ENABLE_FFLITE OFF)
foreach(_lib IN LISTS FLEXIBLESUSY_LOOP_LIBRARIES)
  string(TOLOWER "${_lib}" _lib)
  if(_lib STREQUAL "collier")
    set(FLEXIBLESUSY_ENABLE_COLLIER ON)
  elseif(_lib STREQUAL "looptools")
    set(FLEXIBLESUSY_ENABLE_LOOPTOOLS ON)
  elseif(_lib STREQUAL "fflite")
    set(FLEXIBLESUSY_ENABLE_FFLITE ON)
  else()
    message(FATAL_ERROR "Unknown loop library \"${_lib}\" (collier, looptools or fflite)")
  endif()
endforeach()
# fflite is a reduced LoopTools (same symbols), as in configure
if(FLEXIBLESUSY_ENABLE_FFLITE AND (FLEXIBLESUSY_ENABLE_LOOPTOOLS OR FLEXIBLESUSY_ENABLE_COLLIER))
  message(FATAL_ERROR "fflite can't be used together with LoopTools or COLLIER")
endif()

# Fortran: the loop libraries, fflite, and the model-specific modules
# MSSM_higgs and NMSSM_higgs (as configure, which assumes gfortran)
include(CheckLanguage)
check_language(Fortran)
if(CMAKE_Fortran_COMPILER)
  enable_language(Fortran)
  # thread safety of the Fortran code (local variables on the stack), as
  # configure
  if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-frecursive>)
  elseif(CMAKE_Fortran_COMPILER_ID MATCHES "^Intel")
    add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-recursive>)
  endif()
elseif(FLEXIBLESUSY_ENABLE_COLLIER OR FLEXIBLESUSY_ENABLE_LOOPTOOLS OR FLEXIBLESUSY_ENABLE_FFLITE)
  message(FATAL_ERROR "The loop libraries ${FLEXIBLESUSY_LOOP_LIBRARIES} need a Fortran compiler")
endif()
if(FLEXIBLESUSY_ENABLE_COLLIER)
  find_package(COLLIER REQUIRED)
endif()
if(FLEXIBLESUSY_ENABLE_LOOPTOOLS)
  find_package(LoopTools REQUIRED)
endif()

# COLLIER and LoopTools are not thread-safe (as in configure)
if(FLEXIBLESUSY_ENABLE_THREADS AND (FLEXIBLESUSY_ENABLE_COLLIER OR FLEXIBLESUSY_ENABLE_LOOPTOOLS))
  message(STATUS "COLLIER and LoopTools are not thread-safe: multi-threading is disabled")
  # a normal variable, which the rest of the build reads: the cache
  # keeps the user's setting for builds without them
  set(FLEXIBLESUSY_ENABLE_THREADS OFF)
endif()

#_____________________________________________________________________
# optional libraries

# fs_optional_package(<FEATURE> <package> [<find_package arguments>])
#
# Resolves the cache setting FLEXIBLESUSY_ENABLE_<FEATURE> (AUTO, ON or
# OFF) to ON or OFF in a normal variable of the same name, which the
# rest of the build reads.
macro(fs_optional_package feature package)
  set(_fs_setting "${FLEXIBLESUSY_ENABLE_${feature}}")
  string(TOUPPER "${_fs_setting}" _fs_setting)
  if(_fs_setting STREQUAL "OFF" OR _fs_setting STREQUAL "NO" OR _fs_setting STREQUAL "FALSE"
     OR _fs_setting STREQUAL "0")
    set(FLEXIBLESUSY_ENABLE_${feature} OFF)
  else()
    if(_fs_setting STREQUAL "AUTO")
      find_package(${package} ${ARGN} QUIET)
    else()
      find_package(${package} ${ARGN} REQUIRED)
    endif()
    if(${package}_FOUND)
      set(FLEXIBLESUSY_ENABLE_${feature} ON)
    else()
      set(FLEXIBLESUSY_ENABLE_${feature} OFF)
    endif()
  endif()
endmacro()

fs_optional_package(GM2CALC GM2Calc 2.1.0)
fs_optional_package(HIMALAYA Himalaya)
fs_optional_package(TSIL TSIL)
fs_optional_package(HIGGSTOOLS HiggsTools CONFIG)
fs_optional_package(LIBRARYLINK MathematicaLibraryLink)
# the LibraryLink libraries are shared libraries that contain the
# (static) FlexibleSUSY libraries
if(FLEXIBLESUSY_ENABLE_LIBRARYLINK)
  set(CMAKE_POSITION_INDEPENDENT_CODE ON)
endif()

# Lilith: Python module called through the embedded Python interpreter
set(FLEXIBLESUSY_ENABLE_LILITH OFF)
if(FLEXIBLESUSY_LILITH_DIR)
  if(NOT EXISTS "${FLEXIBLESUSY_LILITH_DIR}/lilith/c-api/lilith.h")
    message(FATAL_ERROR "FLEXIBLESUSY_LILITH_DIR: ${FLEXIBLESUSY_LILITH_DIR}/lilith/c-api/lilith.h not found")
  endif()
  find_package(Python3 REQUIRED COMPONENTS Development.Embed)
  set(FLEXIBLESUSY_ENABLE_LILITH ON)
endif()

#_____________________________________________________________________
# libraries and executables

include(FlexibleSUSYModel)

#_____________________________________________________________________
# code generation (asks Mathematica for the SARAH version, which
# config.h records)

if(FLEXIBLESUSY_ENABLE_META)
  include(FlexibleSUSYCodegen)
  fs_setup_codegen()
endif()

#_____________________________________________________________________
# config.h

include(FlexibleSUSYConfigHeader)
fs_write_config_header("${CMAKE_CURRENT_BINARY_DIR}/config/config.h")

# fflite: loop library, and needed by the test suite's loop-function
# cross-check (test_pv_crosschecks.sh, with LoopTools)
if(FLEXIBLESUSY_ENABLE_FFLITE OR (BUILD_TESTING AND FLEXIBLESUSY_ENABLE_TESTSUITE AND CMAKE_Fortran_COMPILER))
  add_subdirectory(fflite)
endif()
add_subdirectory(src)

foreach(_model IN LISTS FLEXIBLESUSY_MODELS)
  if(FLEXIBLESUSY_ENABLE_META)
    # generated code in the build directory, once generate-<model> ran
    fs_add_codegen(${_model} _gendir)
    if(EXISTS "${_gendir}/CMakeLists.txt")
      add_subdirectory("${_gendir}" "${CMAKE_CURRENT_BINARY_DIR}/models/${_model}")
    endif()
  else()
    if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/models/${_model}/CMakeLists.txt")
      message(FATAL_ERROR "models/${_model}/CMakeLists.txt not found: "
        "generate the code of ${_model} first (the meta code writes this file)")
    endif()
    add_subdirectory(models/${_model})
  endif()
endforeach()

# the test suite links all model-specific modules
if(BUILD_TESTING AND FLEXIBLESUSY_ENABLE_TESTSUITE)
  set_property(GLOBAL APPEND PROPERTY FLEXIBLESUSY_MODEL_SPECIFIC_MODULES
    SM SM_thresholds SplitMSSM MSSM_higgs MSSM_thresholds NMSSM_higgs)
endif()

# model-specific modules the models need (fs_add_model() and, for
# modules that use other modules, fs_add_model_specific() collect them;
# targets may be linked before they are defined)
set(_fs_model_specific "")
while(TRUE)
  get_property(_mods GLOBAL PROPERTY FLEXIBLESUSY_MODEL_SPECIFIC_MODULES)
  list(REMOVE_DUPLICATES _mods)
  if(_fs_model_specific)
    list(REMOVE_ITEM _mods ${_fs_model_specific})
  endif()
  if(NOT _mods)
    break()
  endif()
  foreach(_mod IN LISTS _mods)
    if(_mod MATCHES "^N?MSSM_higgs$" AND NOT CMAKE_Fortran_COMPILER)
      message(FATAL_ERROR "model_specific/${_mod} needs a Fortran compiler")
    endif()
    add_subdirectory(model_specific/${_mod})
    list(APPEND _fs_model_specific ${_mod})
  endforeach()
endwhile()

#_____________________________________________________________________
# tests

include(CTest)
if(BUILD_TESTING)
  if(FLEXIBLESUSY_ENABLE_TESTSUITE)
    if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/test/CMakeLists.txt")
      message(FATAL_ERROR "FLEXIBLESUSY_ENABLE_TESTSUITE: the test suite isn't part of this package")
    endif()
    add_subdirectory(test)
  else()
    add_subdirectory(test/cmake)
  endif()
endif()

#_____________________________________________________________________
# package for find_package(FlexibleSUSY)

include(CMakePackageConfigHelpers)
set(FLEXIBLESUSY_INSTALL_CMAKEDIR "${CMAKE_INSTALL_LIBDIR}/cmake/FlexibleSUSY")

install(EXPORT FlexibleSUSYTargets
  NAMESPACE FlexibleSUSY::
  DESTINATION "${FLEXIBLESUSY_INSTALL_CMAKEDIR}")

if(CMAKE_Fortran_COMPILER)
  set(FLEXIBLESUSY_FORTRAN ON)
else()
  set(FLEXIBLESUSY_FORTRAN OFF)
endif()
configure_package_config_file(cmake/FlexibleSUSYConfig.cmake.in
  "${CMAKE_CURRENT_BINARY_DIR}/FlexibleSUSYConfig.cmake"
  INSTALL_DESTINATION "${FLEXIBLESUSY_INSTALL_CMAKEDIR}")
write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/FlexibleSUSYConfigVersion.cmake"
  COMPATIBILITY SameMinorVersion)
install(FILES
  "${CMAKE_CURRENT_BINARY_DIR}/FlexibleSUSYConfig.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/FlexibleSUSYConfigVersion.cmake"
  cmake/FindCOLLIER.cmake
  cmake/FindGM2Calc.cmake
  cmake/FindHimalaya.cmake
  cmake/FindTSIL.cmake
  cmake/FindLoopTools.cmake
  DESTINATION "${FLEXIBLESUSY_INSTALL_CMAKEDIR}")

message(STATUS "FlexibleSUSY ${PROJECT_VERSION}${FLEXIBLESUSY_VERSION_EXTRA}")
message(STATUS "  models:          ${FLEXIBLESUSY_MODELS}")
message(STATUS "  model-specific:  ${_fs_model_specific}")
message(STATUS "  solvers:         ${FLEXIBLESUSY_SOLVERS}")
message(STATUS "  loop libraries:  softsusy;${FLEXIBLESUSY_LOOP_LIBRARIES}")
message(STATUS "  threads:         ${FLEXIBLESUSY_ENABLE_THREADS}")
message(STATUS "  SQLite:          ${FLEXIBLESUSY_ENABLE_SQLITE}")
foreach(_pkg IN ITEMS GM2CALC HIMALAYA TSIL HIGGSTOOLS LILITH LIBRARYLINK)
  string(LENGTH "${_pkg}" _len)
  math(EXPR _len "16 - ${_len}")
  string(REPEAT " " ${_len} _pad)
  message(STATUS "  ${_pkg}:${_pad}${FLEXIBLESUSY_ENABLE_${_pkg}}")
endforeach()
