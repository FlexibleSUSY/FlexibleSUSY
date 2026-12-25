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


# cmake -DCXX=<compiler> -DINPUT=<.cpp> -DOUTPUT=<.f90> -P <this file>
#
# Writes the Fortran COLLIER wrapper from its macro form (as the rule
# for libcollier_wrapper.f90 in src/module.mk does).

execute_process(
  COMMAND "${CXX}" -E "${INPUT}"
  OUTPUT_VARIABLE text
  RESULT_VARIABLE status)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "preprocessing ${INPUT} failed")
endif()
string(REPLACE "@" "\n" text "${text}")
file(WRITE "${OUTPUT}" "${text}")
