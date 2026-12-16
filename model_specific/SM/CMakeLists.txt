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


fs_add_model_specific(SM
  SOURCES
    decays/experimental_constraints.cpp
    decays/lilith_interface.cpp
    decays/standard_model_decays.cpp
    decays/standard_model_decay_table.cpp
    sm_fourloophiggs.cpp
    sm_fourloop_as.cpp
    sm_mw.cpp
    sm_threeloophiggs.cpp
    sm_twoloophiggs.cpp
    standard_model.cpp
    standard_model_physical.cpp
    standard_model_shooting_low_scale_constraint.cpp
    standard_model_two_scale_convergence_tester.cpp
    standard_model_two_scale_low_scale_constraint.cpp
    standard_model_two_scale_model.cpp
    weinberg_angle.cpp
    cxx_qft/standard_model_vertices.cpp
  HEADERS
    decays/experimental_constraints.hpp
    decays/lilith_interface.hpp
    decays/standard_model_decays.hpp
    decays/standard_model_decay_table.hpp
    sm_fourloophiggs.hpp
    sm_fourloop_as.hpp
    sm_mw.hpp
    sm_threeloophiggs.hpp
    sm_twoloophiggs.hpp
    standard_model.hpp
    standard_model_convergence_tester.hpp
    standard_model_low_scale_constraint.hpp
    standard_model_physical.hpp
    standard_model_shooting_model.hpp
    standard_model_shooting_low_scale_constraint.hpp
    standard_model_two_scale_convergence_tester.hpp
    standard_model_two_scale_low_scale_constraint.hpp
    standard_model_two_scale_model.hpp
    weinberg_angle.hpp
    cxx_qft/standard_model_qft.hpp
    cxx_qft/standard_model_fields.hpp
    cxx_qft/standard_model_particle_aliases.hpp
    cxx_qft/standard_model_vertices.hpp
    cxx_qft/standard_model_context_base.hpp)

# interfaces to HiggsTools and Lilith (embedded Python)
if(FLEXIBLESUSY_ENABLE_HIGGSTOOLS)
  target_link_libraries(model_specific_SM PUBLIC HiggsTools::HiggsTools)
endif()
if(FLEXIBLESUSY_ENABLE_LILITH)
  # decays/lilith_interface.hpp includes Python.h
  target_link_libraries(model_specific_SM PUBLIC Python3::Python)
  # Lilith's root directory, from which the Python module lilith is
  # imported
  set_property(SOURCE decays/lilith_interface.cpp APPEND PROPERTY
    COMPILE_DEFINITIONS "FLEXIBLESUSY_LILITH_DIR=\"${FLEXIBLESUSY_LILITH_DIR}\"")
endif()
