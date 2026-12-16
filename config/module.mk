DIR          := config
MODNAME      := config

CONFIG_HDR := \
		$(DIR)/config.h

CONFIG_MK    := \
		$(DIR)/module.mk

CONFIG_TMPL  := \
		$(DIR)/abspathx.mk \
		$(DIR)/config.h.in \
		$(DIR)/flexiblesusy-config.in \
		$(DIR)/list_sarah_model_files.sh.in

DEPGEN_SRC   := $(DIR)/depgen.cpp

DEPGEN_OBJ   := $(DEPGEN_SRC:.cpp=.o)

DEPGEN_EXE   := $(DEPGEN_SRC:.cpp=.x)

CONFIG_INSTALL_DIR := $(INSTALL_DIR)/$(DIR)

MAKEFILE_IN  := \
		$(DIR)/Makefile.in

REQUIRED_SARAH_VERSION_FILE := \
		$(DIR)/required_sarah_version.m

FLEXIBLESUSY_VERSION_FILE := \
		$(DIR)/flexiblesusy-version

FLEXIBLESUSY_GIT_COMMIT_FILE := \
		$(DIR)/git_commit

REMOVE_EXPORT_MARKERS := \
		$(DIR)/remove_export_markers.sh

# runs a Mathematica script, waiting for a free licence
RUN_MATHEMATICA := \
		$(DIR)/run_mathematica.sh

# CMake build (prototype): exported with the sources, so that an
# exported package can be built with CMake too
CMAKE_BUILD_FILES := \
		CMakeLists.txt \
		CMakePresets.json \
		$(wildcard cmake/*.cmake cmake/*.cmake.in) \
		$(wildcard test/cmake/*.txt test/cmake/*.cmake) \
		utils/numdiff.sh

.PHONY:         all-$(MODNAME) clean-$(MODNAME) clean-$(MODNAME)-dep \
		clean-$(MODNAME)-lib clean-$(MODNAME)-obj distclean-$(MODNAME)

all-$(MODNAME):
		@true

ifneq ($(INSTALL_DIR),)
install-src::
		$(Q)install -d $(CONFIG_INSTALL_DIR)
		$(Q)install -m u=rw,g=r,o=r $(CONFIG_TMPL) $(CONFIG_INSTALL_DIR)
		$(Q)install -m u=rw,g=r,o=r $(CONFIG_MK) $(CONFIG_INSTALL_DIR)
		$(Q)install -m u=rw,g=r,o=r $(DEPGEN_SRC) $(CONFIG_INSTALL_DIR)
		$(Q)install -m u=rwx,g=r,o=r $(MATH_INC_PATHS) $(CONFIG_INSTALL_DIR)
		$(Q)install -m u=rwx,g=r,o=r $(RUN_MATHEMATICA) $(CONFIG_INSTALL_DIR)
		$(Q)$(INSTALL_STRIPPED) $(MAKEFILE_IN) $(CONFIG_INSTALL_DIR) -m u=rw,g=r,o=r
		$(Q)$(INSTALL_STRIPPED) $(REMOVE_EXPORT_MARKERS) $(CONFIG_INSTALL_DIR) -m u=rwx,g=r,o=r
		$(Q)$(INSTALL_STRIPPED) $(INSTALL_STRIPPED) $(CONFIG_INSTALL_DIR) -m u=rwx,g=r,o=r
		$(Q)$(INSTALL_STRIPPED) $(INSTALL_FILES) $(CONFIG_INSTALL_DIR) -m u=rwx,g=r,o=r
		$(Q)$(INSTALL_STRIPPED) $(CONVERT_DOS_PATHS) $(CONFIG_INSTALL_DIR) -m u=rwx,g=r,o=r
		$(Q)$(INSTALL_FILES) $(INSTALL_DIR) u=rw,g=r,o=r $(CMAKE_BUILD_FILES) \
			$(FLEXIBLESUSY_VERSION_FILE) $(FLEXIBLESUSY_GIT_COMMIT_FILE)
endif

clean-$(MODNAME)-dep:
		@true

clean-$(MODNAME)-lib:
		@true

clean-$(MODNAME)-obj:
		$(Q)-rm -f $(DEPGEN_OBJ)

clean-$(MODNAME): clean-$(MODNAME)-dep clean-$(MODNAME)-lib clean-$(MODNAME)-obj
		$(Q)-rm -f $(DEPGEN_EXE)

distclean-$(MODNAME): clean-$(MODNAME)
		$(Q)-rm -f $(CONFIG_HDR)
		$(Q)-rm -f $(FLEXIBLESUSY_VERSION_FILE)
		$(Q)-rm -f $(FLEXIBLESUSY_GIT_COMMIT_FILE)
		$(Q)-rm -f $(REQUIRED_SARAH_VERSION_FILE)

clean-obj::     clean-$(MODNAME)-obj

clean::         clean-$(MODNAME)

distclean::     distclean-$(MODNAME)

# depgen is built while make remakes its makefiles (the dependency
# files), after which make restarts and resets the progress counter, so
# it isn't counted (MSG_NO_PROGRESS)
$(DEPGEN_OBJ): $(DEPGEN_SRC)
		@$(MSG_NO_PROGRESS)
		$(Q)$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@

$(DEPGEN_EXE): $(DEPGEN_OBJ)
		@$(MSG_NO_PROGRESS)
		$(Q)$(CXX) $(CXXFLAGS) -o $@ $^ $(LDLIBS)

ALLEXE += $(DEPGEN_EXE)

# The dependency files need depgen, and make remakes them before
# anything else, so depgen would be compiled before the code generation.
# Compile it afterwards instead, so that the output of the code
# generation comes first.  This adds no work: any make target generates
# the code of every model first.
ifeq ($(ENABLE_META),yes)
$(DEPGEN_OBJ) $(DEPGEN_EXE): | $(addsuffix /00_DELETE_ME_TO_RERUN_METACODE,$(MODELS))
endif
