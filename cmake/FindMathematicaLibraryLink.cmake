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
# Finds the headers of Mathematica's LibraryLink (WolframLibrary.h) and
# MathLink (mathlink.h), which the LibraryLink libraries of the models
# (<model>_librarylink.so) are compiled with, as configure does.
#
# The installation is found from FLEXIBLESUSY_MATHEMATICA_KERNEL
# (<install>/Executables/math) or MathematicaLibraryLink_ROOT
# (<install>).  Defines the imported target Mathematica::LibraryLink.

set(_ll_roots "")
if(MathematicaLibraryLink_ROOT)
  list(APPEND _ll_roots "${MathematicaLibraryLink_ROOT}")
endif()
if(FLEXIBLESUSY_MATHEMATICA_KERNEL)
  file(REAL_PATH "${FLEXIBLESUSY_MATHEMATICA_KERNEL}" _kernel)
  get_filename_component(_dir "${_kernel}" DIRECTORY)
  get_filename_component(_install "${_dir}" DIRECTORY)
  list(APPEND _ll_roots "${_install}")
  if(APPLE)
    # .../Mathematica.app/Contents/MacOS/MathKernel
    list(APPEND _ll_roots "${_install}/Resources/Wolfram Player.app/Contents")
  endif()
endif()

set(_ll_hints "")
foreach(_root IN LISTS _ll_roots)
  list(APPEND _ll_hints "${_root}/SystemFiles/IncludeFiles/C")
  file(GLOB _mldirs "${_root}/SystemFiles/Links/MathLink/DeveloperKit/*/CompilerAdditions")
  list(APPEND _ll_hints ${_mldirs}
    "${_root}/SystemFiles/Links/MathLink/DeveloperKit/CompilerAdditions")
endforeach()

find_path(MathematicaLibraryLink_INCLUDE_DIR WolframLibrary.h HINTS ${_ll_hints})
find_path(MathematicaLibraryLink_MATHLINK_INCLUDE_DIR mathlink.h HINTS ${_ll_hints})
set(_ll_required MathematicaLibraryLink_INCLUDE_DIR MathematicaLibraryLink_MATHLINK_INCLUDE_DIR)
if(APPLE)
  # (as configure; not tested with CMake)
  find_library(MathematicaLibraryLink_MATHLINK_LIBRARY NAMES MLi4 MLi3
    HINTS ${_ll_hints})
  list(APPEND _ll_required MathematicaLibraryLink_MATHLINK_LIBRARY)
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(MathematicaLibraryLink REQUIRED_VARS ${_ll_required})

if(MathematicaLibraryLink_FOUND AND NOT TARGET Mathematica::LibraryLink)
  add_library(Mathematica::LibraryLink INTERFACE IMPORTED)
  set_target_properties(Mathematica::LibraryLink PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES
      "${MathematicaLibraryLink_INCLUDE_DIR};${MathematicaLibraryLink_MATHLINK_INCLUDE_DIR}")
  if(APPLE)
    set_property(TARGET Mathematica::LibraryLink PROPERTY INTERFACE_LINK_LIBRARIES
      "${MathematicaLibraryLink_MATHLINK_LIBRARY};c++;-framework Foundation")
  endif()
  if(CMAKE_SIZEOF_VOID_P EQUAL 4)
    set_property(TARGET Mathematica::LibraryLink PROPERTY INTERFACE_COMPILE_DEFINITIONS MINT_32)
  endif()
endif()
mark_as_advanced(MathematicaLibraryLink_INCLUDE_DIR MathematicaLibraryLink_MATHLINK_INCLUDE_DIR
  MathematicaLibraryLink_MATHLINK_LIBRARY)
