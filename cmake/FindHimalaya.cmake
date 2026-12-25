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
# Finds Himalaya (https://github.com/Himalaya-Library/Himalaya).  Set
# Himalaya_ROOT to its installation prefix.
#
# Defines the imported target Himalaya::Himalaya (libHimalaya and
# libDSZ) and Himalaya_VERSION.  libDSZ is Fortran: when it is a static
# library, the Fortran run-time libraries are linked too.

find_path(Himalaya_INCLUDE_DIR himalaya/version.hpp PATH_SUFFIXES include)
find_library(Himalaya_LIBRARY NAMES Himalaya PATH_SUFFIXES lib64 lib)
find_library(Himalaya_DSZ_LIBRARY NAMES DSZ PATH_SUFFIXES lib64 lib)

if(Himalaya_INCLUDE_DIR AND EXISTS "${Himalaya_INCLUDE_DIR}/himalaya/version.hpp")
  set(_himalaya_parts "")
  foreach(_part IN ITEMS MAJOR MINOR RELEASE)
    file(STRINGS "${Himalaya_INCLUDE_DIR}/himalaya/version.hpp" _line
      REGEX "#define Himalaya_VERSION_${_part} ")
    string(REGEX REPLACE ".* ([0-9]+).*" "\\1" _n "${_line}")
    list(APPEND _himalaya_parts "${_n}")
  endforeach()
  list(JOIN _himalaya_parts "." Himalaya_VERSION)
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(Himalaya
  REQUIRED_VARS Himalaya_LIBRARY Himalaya_DSZ_LIBRARY Himalaya_INCLUDE_DIR
  VERSION_VAR Himalaya_VERSION)

if(Himalaya_FOUND AND NOT TARGET Himalaya::Himalaya)
  add_library(Himalaya::DSZ UNKNOWN IMPORTED)
  set_target_properties(Himalaya::DSZ PROPERTIES
    IMPORTED_LOCATION "${Himalaya_DSZ_LIBRARY}")
  if(Himalaya_DSZ_LIBRARY MATCHES "\\.a$")
    set_target_properties(Himalaya::DSZ PROPERTIES
      IMPORTED_LINK_INTERFACE_LANGUAGES "Fortran")
  endif()
  add_library(Himalaya::Himalaya UNKNOWN IMPORTED)
  set_target_properties(Himalaya::Himalaya PROPERTIES
    IMPORTED_LOCATION "${Himalaya_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${Himalaya_INCLUDE_DIR}"
    INTERFACE_LINK_LIBRARIES Himalaya::DSZ)
endif()
mark_as_advanced(Himalaya_INCLUDE_DIR Himalaya_LIBRARY Himalaya_DSZ_LIBRARY)
