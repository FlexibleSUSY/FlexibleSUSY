DIR          := model_specific/SM
MODNAME      := model_specific_SM
WITH_$(MODNAME) := yes

LIB_model_specific_SM_MK  := \
		$(DIR)/module.mk

model_specific_SM_CXXQFT_VERTICES_MK := \
		$(DIR)/cxx_qft/vertices.mk

-include $(model_specific_SM_CXXQFT_VERTICES_MK)
LIB_model_specific_SM_CXXQFT_VERTICES_SRC ?= ''

LIB_model_specific_SM_SRC := \
		$(DIR)/decays/experimental_constraints.cpp \
		$(DIR)/decays/lilith_interface.cpp \
		$(DIR)/decays/standard_model_decays.cpp \
		$(DIR)/decays/standard_model_decay_table.cpp \
		$(DIR)/sm_fourloophiggs.cpp \
		$(DIR)/sm_fourloop_as.cpp \
		$(DIR)/sm_mw.cpp \
		$(DIR)/sm_sin_theta_w.cpp \
		$(DIR)/sm_threeloophiggs.cpp \
		$(DIR)/sm_twoloophiggs.cpp \
		$(DIR)/standard_model.cpp \
		$(DIR)/standard_model_physical.cpp \
		$(DIR)/standard_model_shooting_low_scale_constraint.cpp \
		$(DIR)/standard_model_two_scale_convergence_tester.cpp \
		$(DIR)/standard_model_two_scale_low_scale_constraint.cpp \
		$(DIR)/standard_model_two_scale_model.cpp \
		$(DIR)/weinberg_angle.cpp

LIB_model_specific_SM_SRC += $(LIB_model_specific_SM_CXXQFT_VERTICES_SRC)

LIB_model_specific_SM_HDR := \
		$(DIR)/decays/experimental_constraints.hpp \
		$(DIR)/decays/lilith_interface.hpp \
		$(DIR)/decays/standard_model_decays.hpp \
		$(DIR)/decays/standard_model_decay_table.hpp \
		$(DIR)/sm_fourloophiggs.hpp \
		$(DIR)/sm_fourloop_as.hpp \
		$(DIR)/sm_mw.hpp \
		$(DIR)/sm_sin_theta_w.hpp \
		$(DIR)/sm_threeloophiggs.hpp \
		$(DIR)/sm_twoloophiggs.hpp \
		$(DIR)/standard_model.hpp \
		$(DIR)/standard_model_convergence_tester.hpp \
		$(DIR)/standard_model_low_scale_constraint.hpp \
		$(DIR)/standard_model_physical.hpp \
		$(DIR)/standard_model_shooting_model.hpp \
		$(DIR)/standard_model_shooting_low_scale_constraint.hpp \
		$(DIR)/standard_model_two_scale_convergence_tester.hpp \
		$(DIR)/standard_model_two_scale_low_scale_constraint.hpp \
		$(DIR)/standard_model_two_scale_model.hpp \
		$(DIR)/weinberg_angle.hpp

LIB_model_specific_SM_CXXQFT_HDR := \
		$(DIR)/cxx_qft/standard_model_qft.hpp \
		$(DIR)/cxx_qft/standard_model_fields.hpp \
		$(DIR)/cxx_qft/standard_model_particle_aliases.hpp \
		$(DIR)/cxx_qft/standard_model_vertices.hpp \
		$(DIR)/cxx_qft/standard_model_context_base.hpp

LIB_model_specific_SM_OBJ := \
		$(patsubst %.cpp, %.o, $(filter %.cpp, $(LIB_model_specific_SM_SRC)))

LIB_model_specific_SM_DEP := $(LIB_model_specific_SM_OBJ:.o=.d)

LIB_model_specific_SM     := $(DIR)/lib$(MODNAME)$(MODULE_LIBEXT)

.PHONY:         all-$(MODNAME) clean-$(MODNAME) clean-$(MODNAME)-dep \
		clean-$(MODNAME)-lib clean-$(MODNAME)-obj distclean-$(MODNAME)

all-$(MODNAME): $(LIB_model_specific_SM)
		@true

ifneq ($(INSTALL_DIR),)
install-src::
		$(Q)$(INSTALL_FILES) $(INSTALL_DIR) u=rw,g=r,o=r $(LIB_model_specific_SM_SRC) $(LIB_model_specific_SM_HDR) $(LIB_model_specific_SM_CXXQFT_HDR) $(LIB_model_specific_SM_MK) $(model_specific_SM_CXXQFT_VERTICES_MK)
endif

clean-$(MODNAME)-dep:
		$(Q)-rm -f $(LIB_model_specific_SM_DEP)

clean-$(MODNAME)-lib:
		$(Q)-rm -f $(LIB_model_specific_SM)

clean-$(MODNAME)-obj:
		$(Q)-rm -f $(LIB_model_specific_SM_OBJ)

clean-$(MODNAME): clean-$(MODNAME)-dep clean-$(MODNAME)-lib clean-$(MODNAME)-obj
		@true

distclean-$(MODNAME): clean-$(MODNAME)

clean-obj::     clean-$(MODNAME)-obj

clean::         clean-$(MODNAME)

distclean::     distclean-$(MODNAME)

$(LIB_model_specific_SM_DEP) $(LIB_model_specific_SM_OBJ): CPPFLAGS += $(GSLFLAGS) $(EIGENFLAGS) $(BOOSTFLAGS) -Imodel_specific/SM

# interface to HiggsTools and Lilith (Python)
$(DIR)/decays/experimental_constraints.d $(DIR)/decays/experimental_constraints.o \
$(DIR)/decays/lilith_interface.d $(DIR)/decays/lilith_interface.o: \
	CPPFLAGS += $(HIGGSTOOLSFLAGS) $(LILITHFLAGS) $(PYTHONFLAGS)

# Lilith's root directory (LILITHFLAGS = -I<root>/lilith/c-api), from which
# the Python module lilith is imported
LILITH_DIR := $(patsubst -I%/lilith/c-api,%,$(filter -I%/lilith/c-api,$(LILITHFLAGS)))
$(DIR)/decays/lilith_interface.d $(DIR)/decays/lilith_interface.o: \
	CPPFLAGS += -DFLEXIBLESUSY_LILITH_DIR='"$(LILITH_DIR)"'

ifneq (,$(findstring yes,$(ENABLE_LOOPTOOLS)$(ENABLE_FFLITE)))
$(LIB_model_specific_SM_DEP) $(LIB_model_specific_SM_OBJ): CPPFLAGS += $(LOOPFUNCFLAGS)
endif

ifeq ($(ENABLE_SHARED_LIBS),yes)
$(LIB_model_specific_SM): $(LIB_model_specific_SM_OBJ)
		@$(MSG)
		$(Q)rm -f $@
		$(Q)$(MODULE_MAKE_LIB_CMD) $@ $^ $(HIGGSTOOLSLIBS) $(PYTHONLIBS) $(THREADLIBS)
else
$(LIB_model_specific_SM): $(LIB_model_specific_SM_OBJ)
		@$(MSG)
		$(Q)rm -f $@
		$(Q)$(MODULE_MAKE_LIB_CMD) $@ $^
endif

ALLDEP += $(LIB_model_specific_SM_DEP)
ALLLIB += $(LIB_model_specific_SM)
