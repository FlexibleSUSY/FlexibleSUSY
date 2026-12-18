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


# cmake -DMODEL=<model> -DSTAMP=<stamp> -DCHECKED=<file> -DDEPS=<file>
#       -DBUILD_DIR=<dir> -P check_generated.cmake
#
# Run by every build whose inputs of the code generation of MODEL
# changed (Ninja/make compare the time stamps): warns while the
# generated code is older than its inputs, without generating it, and
# marks the check as done (CHECKED) once the code is up to date.
# Without CHECKED the check runs in every build.

file(STRINGS "${DEPS}" deps)
set(outdated "")
if(NOT EXISTS "${STAMP}")
  set(outdated "not generated yet")
else()
  foreach(dep IN LISTS deps)
    if("${dep}" IS_NEWER_THAN "${STAMP}")
      set(outdated "older than ${dep}")
      break()
    endif()
  endforeach()
endif()

if(outdated)
  message("warning: the generated code of ${MODEL} is ${outdated}; "
    "the build uses the old code.  To generate it: "
    "cmake --build ${BUILD_DIR} --target generate-${MODEL}")
  # missing output: the check runs (and warns) in every build until the
  # code is generated
  file(REMOVE "${CHECKED}")
else()
  file(TOUCH "${CHECKED}")
endif()
