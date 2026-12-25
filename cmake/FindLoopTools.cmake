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


# Finds LoopTools (https://feynarts.de/looptools/), which has no CMake
# support of its own.  Set LoopTools_ROOT to its installation prefix.
#
# Defines the imported target LoopTools::LoopTools.

find_path(LoopTools_INCLUDE_DIR clooptools.h PATH_SUFFIXES include)
find_library(LoopTools_LIBRARY NAMES ooptools PATH_SUFFIXES lib64 lib)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(LoopTools
  REQUIRED_VARS LoopTools_LIBRARY LoopTools_INCLUDE_DIR)

if(LoopTools_FOUND AND NOT TARGET LoopTools::LoopTools)
  add_library(LoopTools::LoopTools UNKNOWN IMPORTED)
  set_target_properties(LoopTools::LoopTools PROPERTIES
    IMPORTED_LOCATION "${LoopTools_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${LoopTools_INCLUDE_DIR}"
    # a Fortran library: link the Fortran run-time library too
    IMPORTED_LINK_INTERFACE_LANGUAGES "Fortran")
endif()
mark_as_advanced(LoopTools_INCLUDE_DIR LoopTools_LIBRARY)
