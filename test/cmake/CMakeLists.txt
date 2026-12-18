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


# Tests of the CMake build (prototype): run the spectrum generator of
# each model on its shipped SLHA input.  With FLEXIBLESUSY_REFERENCE_DIR
# set to a make build of the same code, compare the SLHA output with
# the one of the make build (utils/numdiff.sh, relative 1e-12).

set(FLEXIBLESUSY_REFERENCE_DIR "" CACHE PATH
  "Make build of the same code, whose outputs the tests compare with")

get_property(_models GLOBAL PROPERTY FLEXIBLESUSY_BUILT_MODELS)
foreach(model IN LISTS _models)
  set(input "${FLEXIBLESUSY_SOURCE_DIR}/models/${model}/LesHouches.in.${model}")
  if(NOT EXISTS "${input}")
    continue()
  endif()
  add_test(NAME run_${model}
    COMMAND run_${model} --slha-input-file=${input}
            --slha-output-file=${CMAKE_CURRENT_BINARY_DIR}/${model}.spc)
  set_tests_properties(run_${model} PROPERTIES LABELS "run")
  if(FLEXIBLESUSY_REFERENCE_DIR AND EXISTS "${FLEXIBLESUSY_SOURCE_DIR}/utils/numdiff.sh")
    add_test(NAME compare_${model}_with_make
      COMMAND "${CMAKE_COMMAND}"
              -DREFERENCE_EXE=${FLEXIBLESUSY_REFERENCE_DIR}/models/${model}/run_${model}.x
              -DINPUT=${input}
              -DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/${model}.spc
              -DREFERENCE_OUTPUT=${CMAKE_CURRENT_BINARY_DIR}/${model}.make.spc
              -DNUMDIFF=${FLEXIBLESUSY_SOURCE_DIR}/utils/numdiff.sh
              -P "${CMAKE_CURRENT_SOURCE_DIR}/compare_with_make.cmake")
    set_tests_properties(compare_${model}_with_make PROPERTIES
      DEPENDS run_${model} LABELS "compare")
  endif()
endforeach()
