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
# fflite: a reduced LoopTools (fflite/module.mk), as loop library
# (FLEXIBLESUSY_LOOP_LIBRARIES=fflite) and for the loop-function
# cross-check of the test suite

add_library(fflite STATIC
  BcoeffAD.F ffca0.F ffcb0.F ffcb1.F ffcb2p.F ffcc0.F ffcli2.F ffinit.F
  ffxa0.F ffxb0.F ffxb1.F ffxb2p.F ffxli2.F ini.F)
target_include_directories(fflite PUBLIC
  "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>"
  "$<INSTALL_INTERFACE:${FLEXIBLESUSY_INSTALL_INCLUDEDIR}/fflite>")
set_target_properties(fflite PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran_modules")
if(FLEXIBLESUSY_ENABLE_FFLITE)
  install(TARGETS fflite EXPORT FlexibleSUSYTargets)
  install(FILES fflite.hpp DESTINATION "${FLEXIBLESUSY_INSTALL_INCLUDEDIR}/fflite")
else()
  set_target_properties(fflite PROPERTIES EXCLUDE_FROM_ALL ON)
endif()
