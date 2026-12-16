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

# Fails, printing the kernel's output LOG, if the Mathematica script
# didn't create OUTPUT (as CREATE_TEST_META_SRC in test/module.mk).
if(NOT EXISTS "${OUTPUT}")
  if(EXISTS "${LOG}")
    file(READ "${LOG}" log)
    message("${log}")
  endif()
  message(FATAL_ERROR "${OUTPUT} wasn't created (kernel output in ${LOG})")
endif()
