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

# Runs the Mathematica test TEST (path relative to the working
# directory, the build directory with the layout of the FlexibleSUSY
# root) with the kernel KERNEL, as the rule
# test/%.m.xml of test/module.mk does: the exit status is the number of
# failed tests.

set(code "AppendTo[$Path, \"./meta/\"]; CheckAbort[Check[Get[\"${TEST}\"], Print[\"Error: syntax error in the test file\"]; Quit[1], {Syntax::sntx, Syntax::sntxf, Syntax::sntxi, Syntax::tsntxi, Syntax::bktmcp, Syntax::sntue}]; Quit[TestSuite`GetNumberOfFailedTests[]], Print[\"Error: test aborted\"]; Quit[1]]")

execute_process(COMMAND "${KERNEL}" -noprompt -run "${code}"
  RESULT_VARIABLE result)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "${TEST} failed (exit status ${result})")
endif()
