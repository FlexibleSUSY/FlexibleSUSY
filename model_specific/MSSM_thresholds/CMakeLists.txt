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


fs_add_model_specific(MSSM_thresholds
  SOURCES
    mssm_twoloop_as.cpp
    mssm_twoloop_mb.cpp
    mssm_twoloop_mt.cpp
    mssm_twoloop_mtau.cpp
  HEADERS
    mssm_twoloop_as.hpp
    mssm_twoloop_mb.hpp
    mssm_twoloop_mt.hpp
    mssm_twoloop_mtau.hpp)
