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


# Runs the make build's spectrum generator on INPUT and compares its
# output with OUTPUT (from the CMake build), apart from the lines that
# hold the program's version and build information.

execute_process(
  COMMAND "${REFERENCE_EXE}" --slha-input-file=${INPUT} --slha-output-file=${REFERENCE_OUTPUT}
  RESULT_VARIABLE status)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "${REFERENCE_EXE} failed")
endif()
execute_process(
  COMMAND sh "${NUMDIFF}" -r 1e-12 "${REFERENCE_OUTPUT}" "${OUTPUT}"
  RESULT_VARIABLE status)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "${OUTPUT} differs from the make build's ${REFERENCE_OUTPUT}")
endif()
