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


# libflexisusy: the model-independent library (src/module.mk)

set(FLEXIBLESUSY_SRC
  amm_loop_functions.cpp
  betafunction.cpp
  build_info.cpp
  bvp_solver_problems.cpp
  ckm.cpp
  Cl2.cpp
  command_line_options.cpp
  composite_convergence_tester.cpp
  coupling_monitor.cpp
  database.cpp
  decays/decay.cpp
  decays/decay_amplitudes.cpp
  decays/decay_functions.cpp
  decays/flexibledecay_settings.cpp
  decays/one_loop_decay_diagrams.cpp
  decays/decay_corrections.cpp
  decays/three_body_decays.cpp
  decays/three_body_decays_FFFF.cpp
  decays/three_body_decays_SFFS.cpp
  decays/three_body_decays_SFFV.cpp
  eta.cpp
  factorial.cpp
  divided_difference.cpp
  ffv_loop_functions.cpp
  global_thread_pool.cpp
  gm2calc_interface.cpp
  gsl_multimin_fminimizer.cpp
  gsl_multiroot_fsolver.cpp
  gsl_utils.cpp
  gsl_vector.cpp
  harmonic.cpp
  Li.cpp
  Li2.cpp
  Li3.cpp
  Li4.cpp
  Li5.cpp
  Li6.cpp
  logger.cpp
  loop_libraries/library_softsusy.cpp
  lowe.cpp
  sfermions.cpp
  mixings.cpp
  model.cpp
  newton_fd.cpp
  numerics.cpp
  numerics2.cpp
  observables.cpp
  observable_problems.cpp
  observable_problems_format.cpp
  physical_input.cpp
  pmns.cpp
  problems.cpp
  rkf_integrator.cpp
  scan.cpp
  slha_format.cpp
  slha_io.cpp
  spectrum_generator_problems.cpp
  spectrum_generator_settings.cpp
  string_conversion.cpp
  string_format.cpp
  string_utils.cpp
  threshold_corrections.cpp
  threshold_loop_functions.cpp
  unitarity.cpp
  wrappers.cpp
  zeta.cpp
  loop_libraries/loop_library.cpp)

# observables of the NPointFunctions (one directory each)
file(GLOB _observables_src CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/observables/*/*.cpp")
list(APPEND FLEXIBLESUSY_SRC ${_observables_src})

if("two_scale" IN_LIST FLEXIBLESUSY_SOLVERS OR "semi_analytic" IN_LIST FLEXIBLESUSY_SOLVERS)
  list(APPEND FLEXIBLESUSY_SRC two_scale_running_precision.cpp two_scale_solver.cpp)
endif()
if("semi_analytic" IN_LIST FLEXIBLESUSY_SOLVERS)
  list(APPEND FLEXIBLESUSY_SRC semi_analytic_solver.cpp)
endif()

if(FLEXIBLESUSY_ENABLE_COLLIER OR FLEXIBLESUSY_ENABLE_LOOPTOOLS OR FLEXIBLESUSY_ENABLE_FFLITE)
  list(APPEND FLEXIBLESUSY_SRC fortran_utils.cpp)
endif()
if(FLEXIBLESUSY_ENABLE_FFLITE)
  list(APPEND FLEXIBLESUSY_SRC loop_libraries/library_fflite.cpp)
endif()
if(FLEXIBLESUSY_ENABLE_LOOPTOOLS)
  list(APPEND FLEXIBLESUSY_SRC loop_libraries/library_looptools.cpp)
endif()
if(FLEXIBLESUSY_ENABLE_COLLIER)
  list(APPEND FLEXIBLESUSY_SRC loop_libraries/library_collier.cpp)
endif()

add_library(flexisusy ${FLEXIBLESUSY_SRC})
add_library(FlexibleSUSY::flexisusy ALIAS flexisusy)

# The headers are included relative to src/ ("decays/decay.hpp"), to
# the root ("src/numerics2.hpp") and from slhaea/ and nlohmann/.
set(_incdir "${FLEXIBLESUSY_INSTALL_INCLUDEDIR}")
target_include_directories(flexisusy PUBLIC
  "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>"
  "$<BUILD_INTERFACE:${FLEXIBLESUSY_SOURCE_DIR}>"
  "$<BUILD_INTERFACE:${FLEXIBLESUSY_SOURCE_DIR}/slhaea>"
  "$<BUILD_INTERFACE:${FLEXIBLESUSY_SOURCE_DIR}/nlohmann>"
  "$<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/config>"
  "$<INSTALL_INTERFACE:${_incdir}/src>"
  "$<INSTALL_INTERFACE:${_incdir}>"
  "$<INSTALL_INTERFACE:${_incdir}/slhaea>"
  "$<INSTALL_INTERFACE:${_incdir}/nlohmann>"
  "$<INSTALL_INTERFACE:${_incdir}/config>")

# C++20 in the interface, so that programs linking FlexibleSUSY get it
target_compile_features(flexisusy PUBLIC cxx_std_20)

target_link_libraries(flexisusy PUBLIC
  Eigen3::Eigen Boost::headers GSL::gsl Threads::Threads)
if(FLEXIBLESUSY_ENABLE_SQLITE)
  # SQLite3::SQLite3 since CMake 4.1, SQLite::SQLite3 before
  if(TARGET SQLite3::SQLite3)
    target_link_libraries(flexisusy PUBLIC SQLite3::SQLite3)
  else()
    target_link_libraries(flexisusy PUBLIC SQLite::SQLite3)
  endif()
endif()

#_____________________________________________________________________
# Fortran parts of the loop libraries

if(FLEXIBLESUSY_ENABLE_COLLIER OR FLEXIBLESUSY_ENABLE_LOOPTOOLS OR FLEXIBLESUSY_ENABLE_FFLITE)
  add_library(fortran_utils STATIC libfortran_utils.f90)
  set_target_properties(fortran_utils PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran_modules")
  target_link_libraries(flexisusy PUBLIC fortran_utils)
  install(TARGETS fortran_utils EXPORT FlexibleSUSYTargets)
endif()

if(FLEXIBLESUSY_ENABLE_LOOPTOOLS)
  target_link_libraries(flexisusy PUBLIC LoopTools::LoopTools)
endif()

if(FLEXIBLESUSY_ENABLE_FFLITE)
  target_link_libraries(flexisusy PUBLIC fflite)
endif()

#_____________________________________________________________________
# optional libraries used by libflexisusy

if(FLEXIBLESUSY_ENABLE_GM2CALC)
  target_link_libraries(flexisusy PUBLIC GM2Calc::GM2Calc)
endif()
if(FLEXIBLESUSY_ENABLE_TSIL)
  target_link_libraries(flexisusy PUBLIC TSIL::TSIL)
endif()
# Himalaya is used by the models.  It comes after libflexisusy, i.e.
# after all FlexibleSUSY libraries, on the link line (as in make): its
# libDSZ defines the same Fortran routines as model_specific/MSSM_higgs
# (ddshiggs_, ...) with a different interface, and the first definition
# wins.
if(FLEXIBLESUSY_ENABLE_HIMALAYA)
  target_link_libraries(flexisusy PUBLIC Himalaya::Himalaya)
endif()

if(FLEXIBLESUSY_ENABLE_COLLIER)
  # The Fortran wrapper is written as C preprocessor macros: run the
  # C++ preprocessor, then turn the '@' into line breaks.
  set(_wrapper_f90 "${CMAKE_CURRENT_BINARY_DIR}/libcollier_wrapper.f90")
  add_custom_command(
    OUTPUT "${_wrapper_f90}"
    COMMAND "${CMAKE_COMMAND}"
            -DCXX=${CMAKE_CXX_COMPILER}
            -DINPUT=${CMAKE_CURRENT_SOURCE_DIR}/loop_libraries/libcollier_wrapper.cpp
            -DOUTPUT=${_wrapper_f90}
            -P "${FLEXIBLESUSY_SOURCE_DIR}/cmake/preprocess_collier_wrapper.cmake"
    DEPENDS loop_libraries/libcollier_wrapper.cpp
            "${FLEXIBLESUSY_SOURCE_DIR}/cmake/preprocess_collier_wrapper.cmake"
    COMMENT "Preprocessing the COLLIER wrapper"
    VERBATIM)
  add_library(collier_wrapper STATIC "${_wrapper_f90}")
  set_target_properties(collier_wrapper PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran_modules")
  target_link_libraries(collier_wrapper PUBLIC COLLIER::COLLIER)
  target_link_libraries(flexisusy PUBLIC collier_wrapper)
  install(TARGETS collier_wrapper EXPORT FlexibleSUSYTargets)
endif()

#_____________________________________________________________________
# installation

install(TARGETS flexisusy EXPORT FlexibleSUSYTargets)
fs_install_headers("${CMAKE_CURRENT_SOURCE_DIR}" "${_incdir}/src")
fs_install_headers("${FLEXIBLESUSY_SOURCE_DIR}/slhaea" "${_incdir}/slhaea")
fs_install_headers("${FLEXIBLESUSY_SOURCE_DIR}/nlohmann" "${_incdir}/nlohmann")
install(FILES "${PROJECT_BINARY_DIR}/config/config.h" DESTINATION "${_incdir}/config")
