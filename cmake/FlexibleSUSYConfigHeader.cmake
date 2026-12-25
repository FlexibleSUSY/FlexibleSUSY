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


# Writes config.h from config/config.h.in, as configure does.

# (the flag is passed by value; a parameter named "on" would be read as
# the constant ON by if())
function(_fs_define var macro flag)
  if(flag)
    set(${var} "#define ${macro} 1" PARENT_SCOPE)
  else()
    set(${var} "#undef ${macro}" PARENT_SCOPE)
  endif()
endfunction()

function(fs_write_config_header output)
  set(PKGNAME "FlexibleSUSY")
  set(FLEXIBLESUSY_VERSION "${PROJECT_VERSION}${FLEXIBLESUSY_VERSION_EXTRA}")
  set(FLEXIBLESUSY_MAJOR ${PROJECT_VERSION_MAJOR})
  set(FLEXIBLESUSY_MINOR ${PROJECT_VERSION_MINOR})
  set(FLEXIBLESUSY_PATCH ${PROJECT_VERSION_PATCH})
  set(FLEXIBLESUSY_EXTRA "${FLEXIBLESUSY_VERSION_EXTRA}")
  set(GIT_COMMIT "unknown")
  if(EXISTS "${FLEXIBLESUSY_SOURCE_DIR}/config/git_commit")
    file(STRINGS "${FLEXIBLESUSY_SOURCE_DIR}/config/git_commit" GIT_COMMIT LIMIT_COUNT 1)
  endif()
  # The SARAH and Mathematica versions belong to the code generation
  # (the meta code should record them with each model); configure
  # writes "unknown" too when it doesn't run Mathematica.
  set(SARAH_VERSION "${FLEXIBLESUSY_SARAH_VERSION}")
  set(SARAH_MAJOR 0)
  set(SARAH_MINOR 0)
  set(SARAH_PATCH 0)
  if(SARAH_VERSION MATCHES "^([0-9]+)\\.([0-9]+)\\.([0-9]+)")
    set(SARAH_MAJOR ${CMAKE_MATCH_1})
    set(SARAH_MINOR ${CMAKE_MATCH_2})
    set(SARAH_PATCH ${CMAKE_MATCH_3})
  endif()
  set(MATH_VERSION "${FLEXIBLESUSY_MATHEMATICA_VERSION}")
  set(OPERATING_SYSTEM "${CMAKE_SYSTEM_NAME}")
  set(KERNEL_VERSION "${CMAKE_SYSTEM_VERSION}")
  set(CXX "${CMAKE_CXX_COMPILER}")
  string(TOUPPER "${CMAKE_BUILD_TYPE}" _bt)
  set(CXXFLAGS "${CMAKE_CXX_FLAGS} ${CMAKE_CXX_FLAGS_${_bt}}")
  set(FC "${CMAKE_Fortran_COMPILER}")
  set(FFLAGS "${CMAKE_Fortran_FLAGS} ${CMAKE_Fortran_FLAGS_${_bt}}")
  # no date: config.h must stay unchanged when CMake configures again
  # (after each code generation), otherwise everything is recompiled
  set(DATE "CMake configure step")

  _fs_define(DEFINE_ENABLE_COLORS ENABLE_COLORS ${FLEXIBLESUSY_ENABLE_COLORS})
  _fs_define(DEFINE_ENABLE_CHECK_EIGENVALUE_ERROR CHECK_EIGENVALUE_ERROR ${FLEXIBLESUSY_CHECK_EIGENVALUE_ERROR})
  _fs_define(DEFINE_ENABLE_DEBUG ENABLE_DEBUG ${FLEXIBLESUSY_ENABLE_DEBUG})
  _fs_define(DEFINE_ENABLE_SILENT ENABLE_SILENT ${FLEXIBLESUSY_ENABLE_SILENT})
  _fs_define(DEFINE_ENABLE_VERBOSE ENABLE_VERBOSE ${FLEXIBLESUSY_ENABLE_VERBOSE})
  _fs_define(DEFINE_ENABLE_FFLITE ENABLE_FFLITE ${FLEXIBLESUSY_ENABLE_FFLITE})
  _fs_define(DEFINE_ENABLE_GM2CALC ENABLE_GM2CALC ${FLEXIBLESUSY_ENABLE_GM2CALC})
  _fs_define(DEFINE_ENABLE_HIGGSTOOLS ENABLE_HIGGSTOOLS ${FLEXIBLESUSY_ENABLE_HIGGSTOOLS})
  _fs_define(DEFINE_ENABLE_LILITH ENABLE_LILITH ${FLEXIBLESUSY_ENABLE_LILITH})
  _fs_define(DEFINE_ENABLE_HIMALAYA ENABLE_HIMALAYA ${FLEXIBLESUSY_ENABLE_HIMALAYA})
  _fs_define(DEFINE_ENABLE_LIBRARYLINK ENABLE_LIBRARYLINK ${FLEXIBLESUSY_ENABLE_LIBRARYLINK})
  _fs_define(DEFINE_ENABLE_LOOPTOOLS ENABLE_LOOPTOOLS ${FLEXIBLESUSY_ENABLE_LOOPTOOLS})
  _fs_define(DEFINE_ENABLE_COLLIER ENABLE_COLLIER ${FLEXIBLESUSY_ENABLE_COLLIER})
  _fs_define(DEFINE_ENABLE_ODEINT ENABLE_ODEINT ON)
  _fs_define(DEFINE_ENABLE_SQLITE ENABLE_SQLITE ${FLEXIBLESUSY_ENABLE_SQLITE})
  _fs_define(DEFINE_ENABLE_THREADS ENABLE_THREADS ${FLEXIBLESUSY_ENABLE_THREADS})
  _fs_define(DEFINE_ENABLE_TSIL ENABLE_TSIL ${FLEXIBLESUSY_ENABLE_TSIL})
  _fs_define(DEFINE_ENABLE_RANDOM ENABLE_RANDOM ON)
  _fs_define(DEFINE_ENABLE_ADDONS ENABLE_ADDONS OFF)
  # as configure: with the code generation, FeynArts and FormCalc are
  # found by the kernel query (with them, the meta code creates the
  # NPointFunctions observables); without it, the code is assumed to have
  # been generated with them (configure --disable-meta)
  if(FLEXIBLESUSY_ENABLE_META)
    set(feynarts OFF)
    set(formcalc OFF)
    if(FLEXIBLESUSY_MATHEMATICA_FEYNARTS_VERSION)
      set(feynarts ON)
    endif()
    if(FLEXIBLESUSY_MATHEMATICA_FORMCALC_VERSION)
      set(formcalc ON)
    endif()
  else()
    set(feynarts ON)
    set(formcalc ON)
  endif()
  _fs_define(DEFINE_ENABLE_FEYNARTS ENABLE_FEYNARTS ${feynarts})
  _fs_define(DEFINE_ENABLE_FORMCALC ENABLE_FORMCALC ${formcalc})
  foreach(solver IN ITEMS two_scale semi_analytic shooting)
    string(TOUPPER ${solver} S)
    if(solver IN_LIST FLEXIBLESUSY_SOLVERS)
      _fs_define(DEFINE_ENABLE_${S}_SOLVER ENABLE_${S}_SOLVER ON)
    else()
      _fs_define(DEFINE_ENABLE_${S}_SOLVER ENABLE_${S}_SOLVER OFF)
    endif()
  endforeach()

  configure_file("${FLEXIBLESUSY_SOURCE_DIR}/config/config.h.in" "${output}" @ONLY)
endfunction()
