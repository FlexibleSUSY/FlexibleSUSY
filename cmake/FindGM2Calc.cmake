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
# Finds GM2Calc >= 2.1.0 (https://github.com/GM2Calc/GM2Calc).  Set
# GM2Calc_ROOT to its installation prefix.
#
# Defines the imported target GM2Calc::GM2Calc and GM2Calc_VERSION.
# (Conan's gm2calc.pc requires all of Boost; GM2Calc needs only the
# headers, so the pkg-config file isn't used.)

find_path(GM2Calc_INCLUDE_DIR gm2calc/gm2_version.h PATH_SUFFIXES include)
find_library(GM2Calc_LIBRARY NAMES gm2calc PATH_SUFFIXES lib64 lib)

if(GM2Calc_INCLUDE_DIR AND EXISTS "${GM2Calc_INCLUDE_DIR}/gm2calc/gm2_version.h")
  file(STRINGS "${GM2Calc_INCLUDE_DIR}/gm2calc/gm2_version.h" _gm2calc_version
    REGEX "#define GM2CALC_VERSION \"")
  string(REGEX REPLACE ".*\"([^\"]*)\".*" "\\1" GM2Calc_VERSION "${_gm2calc_version}")
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(GM2Calc
  REQUIRED_VARS GM2Calc_LIBRARY GM2Calc_INCLUDE_DIR
  VERSION_VAR GM2Calc_VERSION)

if(GM2Calc_FOUND AND NOT TARGET GM2Calc::GM2Calc)
  add_library(GM2Calc::GM2Calc UNKNOWN IMPORTED)
  set_target_properties(GM2Calc::GM2Calc PROPERTIES
    IMPORTED_LOCATION "${GM2Calc_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${GM2Calc_INCLUDE_DIR}")
endif()
mark_as_advanced(GM2Calc_INCLUDE_DIR GM2Calc_LIBRARY)
