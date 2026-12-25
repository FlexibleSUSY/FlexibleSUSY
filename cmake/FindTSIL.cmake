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
# Finds TSIL (https://www.niu.edu/spmartin/TSIL/).  Set TSIL_ROOT to its
# directory (TSIL is usually used from its build directory).
#
# Defines the imported target TSIL::TSIL.  The floating-point type TSIL
# was built with (TSIL_SIZE in its Makefile, e.g. -DTSIL_SIZE_LONG) is
# part of the target's compile definitions, as in configure; without the
# Makefile, TSIL's default is assumed.

find_path(TSIL_INCLUDE_DIR tsil_cpp.h PATH_SUFFIXES include)
find_library(TSIL_LIBRARY NAMES tsil PATH_SUFFIXES lib64 lib)

set(TSIL_SIZE "" CACHE STRING
  "Floating-point type of TSIL (TSIL_SIZE_LONG or TSIL_SIZE_DOUBLE; default: from TSIL's Makefile)")
set(_tsil_size "${TSIL_SIZE}")
if(_tsil_size STREQUAL "" AND TSIL_INCLUDE_DIR)
  get_filename_component(_tsil_libdir "${TSIL_LIBRARY}" DIRECTORY)
  foreach(_dir IN ITEMS "${TSIL_INCLUDE_DIR}" "${_tsil_libdir}")
    if(_tsil_size STREQUAL "" AND EXISTS "${_dir}/Makefile")
      file(STRINGS "${_dir}/Makefile" _line REGEX "^[ \t]*TSIL_SIZE[ \t]*=")
      if(_line MATCHES "-D(TSIL_SIZE_[A-Z]+)")
        set(_tsil_size "${CMAKE_MATCH_1}")
      endif()
    endif()
  endforeach()
endif()
# as configure: without TSIL's Makefile, TSIL's default (long double,
# when neither TSIL_SIZE_DOUBLE nor TSIL_SIZE_LONG is defined) is assumed
if(_tsil_size STREQUAL "" AND TSIL_INCLUDE_DIR AND TSIL_LIBRARY
   AND NOT TSIL_FIND_QUIETLY)
  message(STATUS "TSIL: could not determine its floating-point type (no Makefile "
    "next to tsil_cpp.h or libtsil): assuming TSIL's default; set TSIL_SIZE "
    "to TSIL_SIZE_DOUBLE if TSIL was built with it")
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(TSIL REQUIRED_VARS TSIL_LIBRARY TSIL_INCLUDE_DIR)

if(TSIL_FOUND AND NOT TARGET TSIL::TSIL)
  add_library(TSIL::TSIL UNKNOWN IMPORTED)
  set_target_properties(TSIL::TSIL PROPERTIES
    IMPORTED_LOCATION "${TSIL_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${TSIL_INCLUDE_DIR}")
  if(_tsil_size)
    set_target_properties(TSIL::TSIL PROPERTIES
      INTERFACE_COMPILE_DEFINITIONS "${_tsil_size}")
  endif()
endif()
mark_as_advanced(TSIL_INCLUDE_DIR TSIL_LIBRARY)
