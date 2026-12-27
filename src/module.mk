DIR          := src
MODNAME      := src
WITH_$(MODNAME) := yes

LIBFLEXI_MK  := \
		$(DIR)/module.mk

LIBFLEXI_SRC := \
		$(DIR)/amm_loop_functions.cpp \
		$(DIR)/betafunction.cpp \
		$(DIR)/build_info.cpp \
		$(DIR)/bvp_solver_problems.cpp \
		$(DIR)/ckm.cpp \
		$(DIR)/Cl2.cpp \
		$(DIR)/command_line_options.cpp \
		$(DIR)/composite_convergence_tester.cpp \
		$(DIR)/coupling_monitor.cpp \
		$(DIR)/database.cpp \
		$(DIR)/decays/decay.cpp \
		$(DIR)/decays/decay_amplitudes.cpp \
		$(DIR)/decays/decay_functions.cpp \
		$(DIR)/decays/flexibledecay_settings.cpp \
		$(DIR)/decays/one_loop_decay_diagrams.cpp \
		$(DIR)/decays/decay_corrections.cpp \
		$(DIR)/decays/three_body_decays.cpp \
		$(DIR)/decays/three_body_decays_FFFF.cpp \
		$(DIR)/decays/three_body_decays_SFFS.cpp \
		$(DIR)/decays/three_body_decays_SFFV.cpp \
		$(DIR)/eta.cpp \
		$(DIR)/factorial.cpp \
		$(DIR)/divided_difference.cpp \
		$(DIR)/ffv_loop_functions.cpp \
		$(DIR)/global_thread_pool.cpp \
		$(DIR)/gm2calc_interface.cpp \
		$(DIR)/gsl_multimin_fminimizer.cpp \
		$(DIR)/gsl_min_fminimizer.cpp \
		$(DIR)/gsl_multiroot_fsolver.cpp \
		$(DIR)/gsl_utils.cpp \
		$(DIR)/gsl_vector.cpp \
		$(DIR)/harmonic.cpp \
		$(DIR)/Li.cpp \
		$(DIR)/Li2.cpp \
		$(DIR)/Li3.cpp \
		$(DIR)/Li4.cpp \
		$(DIR)/Li5.cpp \
		$(DIR)/Li6.cpp \
		$(DIR)/logger.cpp \
		$(DIR)/loop_libraries/library_softsusy.cpp \
		$(DIR)/lowe.cpp \
		$(DIR)/minimizer_1d.cpp \
		$(DIR)/sfermions.cpp \
		$(DIR)/mixings.cpp \
		$(DIR)/model.cpp \
		$(wildcard $(DIR)/observables/*/*.cpp) \
		$(DIR)/newton_fd.cpp \
		$(DIR)/numerics.cpp \
		$(DIR)/numerics2.cpp \
		$(DIR)/observables.cpp \
		$(DIR)/observable_problems.cpp \
		$(DIR)/observable_problems_format.cpp \
		$(DIR)/physical_input.cpp \
		$(DIR)/pmns.cpp \
		$(DIR)/problems.cpp \
		$(DIR)/rkf_integrator.cpp \
		$(DIR)/scan.cpp \
		$(DIR)/slha_format.cpp \
		$(DIR)/slha_io.cpp \
		$(DIR)/spectrum_generator_problems.cpp \
		$(DIR)/spectrum_generator_settings.cpp \
		$(DIR)/string_conversion.cpp \
		$(DIR)/string_format.cpp \
		$(DIR)/string_utils.cpp \
		$(DIR)/threshold_corrections.cpp \
		$(DIR)/threshold_loop_functions.cpp \
		$(DIR)/unitarity.cpp \
		$(DIR)/wrappers.cpp \
		$(DIR)/zeta.cpp

LIBFLEXI_HDR := \
		$(DIR)/always_false.hpp \
		$(DIR)/amm_loop_functions.hpp \
		$(DIR)/basic_rk_integrator.hpp \
		$(DIR)/betafunction.hpp \
		$(DIR)/build_info.hpp \
		$(DIR)/bvp_solver_problems.hpp \
		$(DIR)/bvp_solver_problems_format_mathlink.hpp \
		$(DIR)/cextensions.hpp \
		$(DIR)/ckm.hpp \
		$(DIR)/Cl2.hpp \
		$(DIR)/command_line_options.hpp \
		$(DIR)/composite_convergence_tester.hpp \
		$(DIR)/composite_root_finder.hpp \
		$(DIR)/compound_constraint.hpp \
		$(DIR)/concatenate.hpp \
		$(DIR)/constraint.hpp \
		$(DIR)/convergence_tester.hpp \
		$(DIR)/convergence_tester_drbar.hpp \
		$(DIR)/coupling_monitor.hpp \
		$(DIR)/cxx_qft/fields.hpp \
		$(DIR)/cxx_qft/vertices.hpp \
		$(DIR)/database.hpp \
		$(DIR)/decays/decay.hpp \
		$(DIR)/decays/decay_channel.hpp \
		$(DIR)/decays/decay_table_row.hpp \
		$(DIR)/decays/decay_amplitudes.hpp \
		$(DIR)/decays/decay_functions.hpp \
		$(DIR)/decays/flexibledecay_problems.hpp \
		$(DIR)/decays/flexibledecay_settings.hpp \
		$(DIR)/decays/higgs_constraint_results.hpp \
		$(DIR)/decays/one_loop_decay_diagrams.hpp \
		$(DIR)/decays/qedqcd_at_scale_cache.hpp \
		$(DIR)/decays/decay_corrections.hpp \
		$(DIR)/decays/three_body_decays.hpp \
		$(wildcard $(DIR)/decays/specializations/*/*.inc) \
		$(DIR)/degenerate_masses.hpp \
		$(DIR)/derivative.hpp \
		$(DIR)/eigen_utils.hpp \
		$(DIR)/eigen_tensor.hpp \
		$(DIR)/error.hpp \
		$(DIR)/eta.hpp \
		$(DIR)/ew_input.hpp \
		$(DIR)/ewsb_solver.hpp \
		$(DIR)/factorial.hpp \
		$(DIR)/divided_difference.hpp \
		$(DIR)/ffv_loop_functions.hpp \
		$(DIR)/fixed_point_iterator.hpp \
		$(DIR)/for_each.hpp \
		$(DIR)/functors.hpp \
		$(DIR)/global_thread_pool.hpp \
		$(DIR)/gm2calc_interface.hpp \
		$(DIR)/gsl.hpp \
		$(DIR)/gsl_multimin_fminimizer.hpp \
		$(DIR)/gsl_min_fminimizer.hpp \
		$(DIR)/gsl_multiroot_fsolver.hpp \
		$(DIR)/gsl_utils.hpp \
		$(DIR)/gsl_vector.hpp \
		$(DIR)/harmonic.hpp \
		$(DIR)/himalaya_gluino_sign.hpp \
		$(DIR)/horner.hpp \
		$(DIR)/index_table.hpp \
		$(DIR)/loop_corrections.hpp \
		$(DIR)/if.hpp \
		$(DIR)/initial_guesser.hpp \
		$(DIR)/Li.hpp \
		$(DIR)/Li2.hpp \
		$(DIR)/Li3.hpp \
		$(DIR)/Li4.hpp \
		$(DIR)/Li5.hpp \
		$(DIR)/Li6.hpp \
		$(DIR)/linalg2.hpp \
		$(DIR)/log.hpp \
		$(DIR)/logger.hpp \
		$(DIR)/lowe.h \
		$(DIR)/loop_libraries/library_softsusy.hpp \
		$(DIR)/mathlink_utils.hpp \
		$(DIR)/minimizer.hpp \
		$(DIR)/minimizer_1d.hpp \
		$(DIR)/mixings.hpp \
		$(DIR)/model.hpp \
		$(DIR)/multiindex.hpp \
		$(wildcard $(DIR)/observables/*/*.hpp) \
		$(DIR)/newton_fd.hpp \
		$(DIR)/names.hpp \
		$(DIR)/numerics.h \
		$(DIR)/numerics2.hpp \
		$(DIR)/observables.hpp \
		$(DIR)/observable_problems.hpp \
		$(DIR)/observable_problems_format.hpp \
		$(DIR)/observable_problems_format_slha.hpp \
		$(DIR)/observable_problems_format_mathlink.hpp \
		$(DIR)/physical_input.hpp \
		$(DIR)/pmns.hpp \
		$(DIR)/pp_map.hpp \
		$(DIR)/problems.hpp \
		$(DIR)/problems_format_mathlink.hpp \
		$(DIR)/raii.hpp \
		$(DIR)/rg_flow.hpp \
		$(DIR)/rk.hpp \
		$(DIR)/rkf_integrator.hpp \
		$(DIR)/root_finder.hpp \
		$(DIR)/scan.hpp \
		$(DIR)/sfermions.hpp \
		$(DIR)/single_scale_constraint.hpp \
		$(DIR)/single_scale_matching.hpp \
		$(DIR)/slha_format.hpp \
		$(DIR)/slha_io.hpp \
		$(DIR)/spectrum_generator_problems.hpp \
		$(DIR)/spectrum_generator_settings.hpp \
		$(DIR)/string_conversion.hpp \
		$(DIR)/string_format.hpp \
		$(DIR)/string_utils.hpp \
		$(DIR)/sum.hpp \
		$(DIR)/thread_pool.hpp \
		$(DIR)/threshold_corrections.hpp \
		$(DIR)/threshold_loop_functions.hpp \
		$(DIR)/type_list.hpp \
		$(DIR)/unitarity.hpp \
		$(DIR)/which.hpp \
		$(DIR)/wrappers.hpp \
		$(DIR)/zeta.hpp

ifneq ($(findstring two_scale,$(SOLVERS)),)
LIBFLEXI_SRC += \
		$(DIR)/two_scale_running_precision.cpp \
		$(DIR)/two_scale_solver.cpp

LIBFLEXI_HDR += \
		$(DIR)/two_scale_running_precision.hpp \
		$(DIR)/two_scale_solver.hpp
endif

ifneq ($(findstring semi_analytic,$(SOLVERS)),)
LIBFLEXI_SRC += \
		$(DIR)/semi_analytic_solver.cpp \
		$(DIR)/two_scale_running_precision.cpp \
		$(DIR)/two_scale_solver.cpp

LIBFLEXI_HDR += \
		$(DIR)/semi_analytic_solver.hpp \
		$(DIR)/two_scale_running_precision.hpp \
		$(DIR)/two_scale_solver.hpp
endif

ifneq ($(findstring shooting,$(SOLVERS)),)
LIBFLEXI_HDR += \
		$(DIR)/shooting_solver.hpp
endif

# remove duplicates in case multiple solvers are used
LIBFLEXI_SRC := $(sort $(LIBFLEXI_SRC))
LIBFLEXI_HDR := $(sort $(LIBFLEXI_HDR))

# Files that are only compiled if a loop library is enabled.  install-src
# exports them always, so that the exported package can be configured with
# any loop library.
LIBFLEXI_OPTIONAL := \
		$(DIR)/fortran_utils.cpp \
		$(DIR)/fortran_utils.hpp \
		$(DIR)/libfortran_utils.f90 \
		$(DIR)/loop_libraries/libcollier_wrapper.cpp \
		$(DIR)/loop_libraries/library_collier.cpp \
		$(DIR)/loop_libraries/library_collier.hpp \
		$(DIR)/loop_libraries/library_fflite.cpp \
		$(DIR)/loop_libraries/library_fflite.hpp \
		$(DIR)/loop_libraries/library_looptools.cpp \
		$(DIR)/loop_libraries/library_looptools.hpp

LIBAUX := ''
LIBAUX_SRC := ''
LIBAUX_AUTOGEN := ''

# files which allow some useful things with fortran functions ##########
ifeq (yes, $(sort $(filter yes, $(ENABLE_FFLITE) $(ENABLE_COLLIER) $(ENABLE_LOOPTOOLS) )))

LIBFLEXI_SRC += \
	$(DIR)/fortran_utils.cpp

LIBFLEXI_HDR += \
	$(DIR)/fortran_utils.hpp

FUTI := $(DIR)/libfortran_utils

$(FUTI).a : $(FUTI).o
	$(Q)$(MSG)
	$(Q)rm -f $@
	$(Q)$(MODULE_MAKE_LIB_CMD) $@ $(FUTI).o

# configure puts the absolute path of the library into FUTILIBS, a
# prerequisite of executables.  Make it an alias of the relative name,
# so that make, including `make -n', sees that the executables are out
# of date when the library is rebuilt.
$(ABSBASEDIR)/$(FUTI).a : $(FUTI).a ;

$(FUTI).o : $(FUTI).f90
	$(Q)$(MSG)
	$(Q)$(FC) $(FFLAGS) $(FSTD) $(FMOD) src -c $< -o $(FUTI).o

$(FUTI).mod : $(FUTI).f90 $(FUTI).o
	@true

LIBAUX += \
	$(FUTI).a

LIBAUX_SRC += \
	$(FUTI).f90

endif

# loop library #########################################################
LOOP_DIR := $(DIR)/loop_libraries

LOOP_SRC := \
		$(LOOP_DIR)/loop_library.cpp

LOOP_HDR := \
		$(LOOP_DIR)/loop_library.hpp \
		$(LOOP_DIR)/loop_library_interface.hpp

LIBFLEXI_SRC += $(LOOP_SRC)
LIBFLEXI_HDR += $(LOOP_HDR)

ifeq ($(ENABLE_LOOPTOOLS),yes)
LIBFLEXI_SRC += \
		$(LOOP_DIR)/library_looptools.cpp
LIBFLEXI_HDR += \
		$(LOOP_DIR)/library_looptools.hpp
endif

ifeq ($(ENABLE_FFLITE),yes)
LIBFLEXI_SRC += \
		$(LOOP_DIR)/library_fflite.cpp
LIBFLEXI_HDR += \
		$(LOOP_DIR)/library_fflite.hpp
endif

ifeq ($(ENABLE_COLLIER),yes)
LIBFLEXI_SRC += \
		$(LOOP_DIR)/library_collier.cpp
LIBFLEXI_HDR += \
		$(LOOP_DIR)/library_collier.hpp

COLLWRAP := $(LOOP_DIR)/libcollier_wrapper

$(COLLWRAP).a : $(COLLWRAP).o
	$(Q)$(MSG)
	$(Q)rm -f $@
	$(Q)$(MODULE_MAKE_LIB_CMD) $@ $(COLLWRAP).o

# alias of the absolute path in LOOPFUNCLIBS (see FUTI above)
$(ABSBASEDIR)/$(COLLWRAP).a : $(COLLWRAP).a ;

$(COLLWRAP).o : $(COLLWRAP).f90
	$(Q)$(MSG)
	$(Q)$(FC) $(FFLAGS) $(FSTD) $(FMOD) $(LOOP_DIR) -c $< $(COLLIERFLAGS) -o $(COLLWRAP).o

$(COLLWRAP).mod :  $(COLLWRAP).f90 $(COLLWRAP).o
	@true

$(COLLWRAP).f90 : $(COLLWRAP).cpp
	$(Q)$(MSG)
	$(Q)rm -f $@; \
	$(CXX) -E $< > $@.E && tr '@' '\n' < $@.E > $@.tmp && mv -f $@.tmp $@; \
	status=$$?; rm -f $@.E $@.tmp; exit $$status

LIBAUX += \
	$(COLLWRAP).a

LIBAUX_SRC += \
	$(COLLWRAP).cpp

LIBAUX_AUTOGEN += \
	$(COLLWRAP).f90

endif

LIBFLEXI_OBJ := \
		$(patsubst %.cpp, %.o, $(filter %.cpp, $(LIBFLEXI_SRC))) \
		$(patsubst %.c, %.o, $(filter %.c, $(LIBFLEXI_SRC))) \
		$(patsubst %.f, %.o, $(filter %.f, $(LIBFLEXI_SRC)))

LIBAUX_OBJ := \
		$(patsubst %.a, %.o, $(LIBAUX)) \
		$(patsubst %.a, %.mod, $(LIBAUX))

LIBFLEXI_DEP := \
		$(LIBFLEXI_OBJ:.o=.d)

LIBFLEXI     := $(DIR)/libflexisusy$(MODULE_LIBEXT)

.PHONY:         all-$(MODNAME) clean-$(MODNAME) clean-$(MODNAME)-dep \
		clean-$(MODNAME)-lib clean-$(MODNAME)-obj distclean-$(MODNAME) \
		clean-$(MODNAME)-autogen

all-$(MODNAME): $(LIBFLEXI)
		@true

ifneq ($(INSTALL_DIR),)
install-src::
		$(Q)$(INSTALL_FILES) $(INSTALL_DIR) u=rw,g=r,o=r $(sort $(LIBFLEXI_SRC) $(LIBFLEXI_HDR) $(LIBFLEXI_OPTIONAL)) $(LIBFLEXI_MK)
endif

clean-$(MODNAME)-dep:
		$(Q)-rm -f $(LIBFLEXI_DEP)

clean-$(MODNAME)-lib:
		$(Q)-rm -f $(LIBFLEXI) $(LIBAUX)

clean-$(MODNAME)-obj:
		$(Q)-rm -f $(LIBFLEXI_OBJ) $(LIBAUX_OBJ)

clean-$(MODNAME)-autogen:
		$(Q)-rm -f $(LIBAUX_AUTOGEN)

clean-$(MODNAME): clean-$(MODNAME)-dep clean-$(MODNAME)-lib clean-$(MODNAME)-obj clean-$(MODNAME)-autogen
		@true

distclean-$(MODNAME): clean-$(MODNAME)

clean-obj::     clean-$(MODNAME)-obj

clean::         clean-$(MODNAME)

distclean::     distclean-$(MODNAME)

$(LIBFLEXI_DEP) $(LIBFLEXI_OBJ): CPPFLAGS += $(GSLFLAGS) $(EIGENFLAGS) $(BOOSTFLAGS) $(SQLITEFLAGS) $(GM2CALCFLAGS) $(TSILFLAGS)

ifneq (,$(findstring yes,$(ENABLE_LOOPTOOLS)$(ENABLE_FFLITE)))
$(LIBFLEXI_DEP) $(LIBFLEXI_OBJ): CPPFLAGS += $(LOOPFUNCFLAGS)
endif

ifeq ($(ENABLE_SHARED_LIBS),yes)
$(LIBFLEXI): $(LIBFLEXI_OBJ)
		@$(MSG)
		$(Q)rm -f $@
		$(Q)$(MODULE_MAKE_LIB_CMD) $@ $^ $(GSLLIBS) $(FLIBS) $(SQLITELIBS) $(GM2CALCLIBS) $(THREADLIBS)
else
$(LIBFLEXI): $(LIBFLEXI_OBJ)
		@$(MSG)
		$(Q)rm -f $@
		$(Q)$(MODULE_MAKE_LIB_CMD) $@ $^
endif

ALLDEP += $(LIBFLEXI_DEP)
ALLLIB += $(LIBFLEXI)

# The Fortran libraries are only needed for linking (every link rule has
# them as prerequisites), so they are compiled after the code generation.
ALLLIB += $(filter %.a,$(LIBAUX))
