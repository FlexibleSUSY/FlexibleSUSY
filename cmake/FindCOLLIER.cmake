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


# Finds COLLIER (https://collier.hepforge.org).  Set COLLIER_ROOT to its
# installation prefix.  COLLIER's own collierConfig.cmake declares a
# static library as SHARED and sets global include directories, so it
# isn't used.
#
# Defines the imported target COLLIER::COLLIER; its include directory
# holds the Fortran module files (collier.mod).

find_path(COLLIER_INCLUDE_DIR collier.mod PATH_SUFFIXES include)
find_library(COLLIER_LIBRARY NAMES collier PATH_SUFFIXES lib64 lib)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(COLLIER
  REQUIRED_VARS COLLIER_LIBRARY COLLIER_INCLUDE_DIR)

if(COLLIER_FOUND AND NOT TARGET COLLIER::COLLIER)
  add_library(COLLIER::COLLIER UNKNOWN IMPORTED)
  set_target_properties(COLLIER::COLLIER PROPERTIES
    IMPORTED_LOCATION "${COLLIER_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${COLLIER_INCLUDE_DIR}"
    IMPORTED_LINK_INTERFACE_LANGUAGES "Fortran")
endif()
mark_as_advanced(COLLIER_INCLUDE_DIR COLLIER_LIBRARY)
