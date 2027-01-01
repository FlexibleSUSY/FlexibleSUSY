include test/SOFTSUSY/module.mk

DIR      := test
MODNAME  := test
WITH_$(MODNAME) := yes
MODtest_MOD := SM SM_thresholds SplitMSSM MSSM_higgs MSSM_thresholds NMSSM_higgs
MODtest_DEP := $(patsubst %,model_specific/%,$(MODtest_MOD))
MODtest_INC := $(patsubst %,-Imodel_specific/%,$(MODtest_MOD))
MODtest_LIB := $(foreach M,$(MODtest_MOD),model_specific/$M/libmodel_specific_$M$(MODULE_LIBEXT))

LIBTEST_SRC := \
		$(DIR)/error_count.cpp \
		$(DIR)/run_cmd.cpp \
		$(DIR)/stopwatch.cpp

LIBTEST_OBJ := \
		$(patsubst %.cpp, %.o, $(filter %.cpp, $(LIBTEST_SRC)))

LIBTEST_DEP := \
		$(LIBTEST_OBJ:.o=.d)

LIBTEST     := $(DIR)/lib$(MODNAME)$(MODULE_LIBEXT)

# pv and looplibrary should not interfere ######################################
LIBPV_SRC := \
		$(DIR)/pv.cpp

LIBPV_OBJ := \
		$(patsubst %.cpp, %.o, $(filter %.cpp, $(LIBPV_SRC)))

LIBPV_DEP := \
		$(LIBPV_OBJ:.o=.d)

LIBPV     := $(DIR)/libpv$(MODULE_LIBEXT)

$(LIBPV_DEP) $(LIBPV_OBJ): CPPFLAGS += $(LOOPFUNCFLAGS)

ifeq ($(ENABLE_SHARED_LIBS),yes)
$(LIBPV): $(LIBPV_OBJ) | $(filter-out -%,$(LOOPFUNCLIBS))
		@$(MSG)
		$(Q)rm -f $@
		$(Q)$(MODULE_MAKE_LIB_CMD) $@ $^ $(LOOPFUNCLIBS)
else
$(LIBPV): $(LIBPV_OBJ)
		@$(MSG)
		$(Q)rm -f $@
		$(Q)$(MODULE_MAKE_LIB_CMD) $@ $^
endif
################################################################################

TEST_SRC := \
		$(DIR)/test_newton_fd.cpp \
		$(DIR)/test_amm_loop_functions.cpp \
		$(DIR)/test_ffv_loop_functions.cpp \
		$(DIR)/test_lfv_lepton_basis.cpp \
		$(DIR)/test_lfv_wet_running.cpp \
		$(DIR)/test_command_line_options.cpp \
		$(DIR)/test_database.cpp \
		$(DIR)/test_decay_amplitudes.cpp \
		$(DIR)/test_decay_channel.cpp \
		$(DIR)/test_basic_rk_integrator.cpp \
		$(DIR)/test_convergence_tester_drbar.cpp \
		$(DIR)/test_decay_functions.cpp \
		$(DIR)/test_flexibledecay_problems.cpp \
		$(DIR)/test_decay_corrections.cpp \
		$(DIR)/test_decays_list.cpp \
		$(DIR)/test_qedqcd_at_scale_cache.cpp \
		$(DIR)/test_final_state_vector_mass.cpp \
		$(DIR)/test_negative_width.cpp \
		$(DIR)/test_non_finite_width.cpp \
		$(DIR)/test_undetected_width.cpp \
		$(DIR)/test_cast_model.cpp \
		$(DIR)/test_effective_coupling_list.cpp \
		$(DIR)/test_ckm.cpp \
		$(DIR)/test_max_abs_re_eigenvalue.cpp \
		$(DIR)/test_composite_root_finder.cpp \
		$(DIR)/test_hVV_4body.cpp \
		$(DIR)/test_three_body_decays.cpp \
		$(DIR)/test_logger.cpp \
		$(DIR)/test_degenerate_masses.cpp \
		$(DIR)/test_derivative.cpp \
		$(DIR)/test_eigen_utils.cpp \
		$(DIR)/test_ewsb_solver.cpp \
		$(DIR)/test_error.cpp \
		$(DIR)/test_fixed_point_iterator.cpp \
		$(DIR)/test_goldstones.cpp \
		$(DIR)/test_gsl_vector.cpp \
		$(DIR)/test_minimizer.cpp \
		$(DIR)/test_namespace_collisions.cpp \
		$(DIR)/test_mssm_twoloop_as.cpp \
		$(DIR)/test_mssm_twoloop_mb.cpp \
		$(DIR)/test_mssm_twoloop_mt.cpp \
		$(DIR)/test_mssm_twoloop_mtau.cpp \
		$(DIR)/test_MSSM_2L_limits.cpp \
		$(DIR)/test_NMSSM_twoloophiggs.cpp \
		$(DIR)/test_multiindex.cpp \
		$(DIR)/test_numerics.cpp \
		$(DIR)/test_observable_problems.cpp \
		$(DIR)/test_pmns.cpp \
		$(DIR)/test_polylog.cpp \
		$(DIR)/test_problems.cpp \
		$(DIR)/test_raii.cpp \
		$(DIR)/test_root_finder.cpp \
		$(DIR)/test_scan.cpp \
		$(DIR)/test_sm_fourloop_as.cpp \
		$(DIR)/test_sm_higher_loop_higgs.cpp \
		$(DIR)/test_sm_mw.cpp \
		$(DIR)/test_sminput.cpp \
		$(DIR)/test_slha_format.cpp \
		$(DIR)/test_slha_io.cpp \
		$(DIR)/test_standard_model_G_fermi.cpp \
		$(DIR)/test_standard_model_mt_calculation.cpp \
		$(DIR)/test_standard_model_mw_calculation.cpp \
		$(DIR)/test_string_conversion.cpp \
		$(DIR)/test_string_format.cpp \
		$(DIR)/test_himalaya_gluino_sign.cpp \
		$(DIR)/test_index_table.cpp \
		$(DIR)/test_sum.cpp \
		$(DIR)/test_string_utils.cpp \
		$(DIR)/test_threshold_corrections.cpp \
		$(DIR)/test_threshold_loop_functions.cpp \
		$(DIR)/test_two_particle_states.cpp \
		$(DIR)/test_type_list.cpp \
		$(DIR)/test_spectrum_generator_settings.cpp \
		$(DIR)/test_standard_model_G_fermi.cpp \
		$(DIR)/test_standard_model_hh_deriv.cpp \
		$(DIR)/test_standard_model_input_convergence.cpp \
		$(DIR)/test_which.cpp \
		$(DIR)/test_wrappers.cpp \
		$(DIR)/test_looplibrary_softsusy.cpp \
		$(DIR)/test_looplibrary_environment.cpp \
		$(DIR)/test_loop_library_switch.cpp \
		$(DIR)/test_loop_library_softsusy_ir.cpp

TEST_SH := \
		$(DIR)/test_depgen.sh \
		$(DIR)/test_flexiblesusy-config_options.sh \
		$(DIR)/test_run_all_spectrum_generators.sh \
		$(DIR)/test_shell_completions.sh \
		$(DIR)/test_slha_scripts.sh \
		$(DIR)/test_space_dir.sh \
		$(DIR)/test_check_equal_fraction.sh \
		$(DIR)/test_count_main_kernels.sh \
		$(DIR)/test_looplibrary_environment.sh \
		$(DIR)/test_MSSM_higgs_symbols.sh \
		$(DIR)/test_numdiff.sh \
		$(DIR)/test_shell_helpers.sh

# needs a working (activated) Wolfram Engine
ifeq ($(ENABLE_META),yes)
TEST_SH += \
		$(DIR)/test_parallel_map_or_quit.sh \
		$(DIR)/test_wolframscript.sh
endif

TEST_META := \
		$(DIR)/test_BetaFunction.m \
		$(DIR)/test_CConversion.m \
		$(DIR)/test_Constraint.m \
		$(DIR)/test_CPPhases.m \
		$(DIR)/test_Decays_final_states.m \
		$(DIR)/test_EWSB.m \
		$(DIR)/test_ModelFileChecks.m \
		$(DIR)/test_FFV_form_factors_analytic.m \
		$(DIR)/test_FlexibleSUSY_flags.m \
		$(DIR)/test_FlexibleSUSY_user_input.m \
		$(DIR)/test_FunctionModifiers.m \
		$(DIR)/test_HSSUSY_scale_variation.m \
		$(DIR)/test_LoopFunctions.m \
		$(DIR)/test_LoopMasses.m \
		$(DIR)/test_MSSM_2L_analytic.m \
		$(DIR)/test_MSSM_2L_mb.m \
		$(DIR)/test_MSSM_2L_mt.m \
		$(DIR)/test_MSSM_2L_yb_softsusy.m \
		$(DIR)/test_MSSM_2L_yt.m \
		$(DIR)/test_MSSM_2L_yt_loopfunction.m \
		$(DIR)/test_MSSM_2L_yt_softsusy.m \
		$(DIR)/test_MSSM_global_symmetries.m \
		$(DIR)/test_MSSMCPV_SARAH.m \
		$(DIR)/test_MRSSM_global_symmetries.m \
		$(DIR)/test_MRSSM_TreeMasses.m \
		$(DIR)/test_MRSSM_unrotated_vertices.m \
		$(DIR)/test_NMSSM_global_symmetries.m \
		$(DIR)/test_NPointFunctions_cache.m \
		$(DIR)/test_Parameters.m \
		$(DIR)/test_ReadSLHA.m \
		$(DIR)/test_RGIntegrator.m \
		$(DIR)/test_SelfEnergies.m \
		$(DIR)/test_SemiAnalytic.m \
		$(DIR)/test_SM_4loop_as.m \
		$(DIR)/test_SM_higgs_loop_corrections.m \
		$(DIR)/test_SM_higgs_loop_corrections_atab.m \
		$(DIR)/test_SM_higgs_loop_corrections_atab_origin.m \
		$(DIR)/test_TestSuite.m \
		$(DIR)/test_TextFormatting.m \
		$(DIR)/test_THDM_threshold_corrections.m \
		$(DIR)/test_THDM_threshold_corrections_2L.m \
		$(DIR)/test_THDM_threshold_corrections_gauge.m \
		$(DIR)/test_ThreeLoopQCD.m \
		$(DIR)/test_ThresholdCorrections.m \
		$(DIR)/test_Traces.m \
		$(DIR)/test_TreeMasses.m \
		$(DIR)/test_TwoLoopNonQCD.m \
		$(DIR)/test_Utils.m \
		$(DIR)/test_Vertices.m \
		$(DIR)/test_Vertices_SortCp.m \
		$(DIR)/test_Vertices_FSVertex.m \
		$(DIR)/test_Vertices_colorsum.m

ifeq ($(WITH_E6SSM), yes)
TEST_META += \
		$(DIR)/test_E6SSM_CXXDiagrams.m
endif

ifeq ($(WITH_MSSM), yes)
TEST_META += \
		$(DIR)/test_MSSM_check_observables.m \
		$(DIR)/test_MSSM_colour_factors.m \
		$(DIR)/test_MSSM_fwcoef_lepton_codes.m \
		$(DIR)/test_MSSM_decay_symmetry_factors.m \
		$(DIR)/test_MSSM_unsupported_vertices.m \
		$(DIR)/test_MSSM_three_body_decays.m
endif

ifneq ($(OPERATING_SYSTEM),Darwin)
TEST_SRC += \
		$(DIR)/test_pv.cpp
endif

ifeq ($(ENABLE_THREADS),yes)
TEST_SRC += \
		$(DIR)/test_loop_library_threads.cpp \
		$(DIR)/test_thread_pool.cpp
endif

ifeq ($(ENABLE_TSIL),yes)
TEST_SRC += \
		$(DIR)/test_tsil.cpp \
		$(DIR)/test_sm_twoloop_mt.cpp
endif

ifneq ($(findstring shooting,$(SOLVERS)),)
TEST_SRC += \
		$(DIR)/test_shooting_solver.cpp

ifeq ($(WITH_NMSSMEFTHiggs), yes)
TEST_SRC += \
		$(DIR)/test_NMSSMEFTHiggs.cpp
endif

ifeq ($(WITH_HSSUSY) $(WITH_NMSSMEFTHiggs) $(WITH_NUHNMSSMHimalaya),yes yes yes)
TEST_SRC += \
		$(DIR)/test_NMSSMEFTHiggs_NUHNMSSMHimalaya_HSSUSY.cpp
endif

ifeq ($(WITH_NUHMSSMNoFVHimalaya),yes)
TEST_SRC += \
		$(DIR)/test_NUHMSSMNoFVHimalaya.cpp
endif
ifeq ($(WITH_NUHMSSMNoFVHimalaya) $(ENABLE_LIBRARYLINK),yes yes)
TEST_META += \
		$(DIR)/test_NUHMSSMNoFVHimalaya_uncertainty.m
endif

ifeq ($(WITH_NUHMSSMNoFVHimalayaEFTHiggs),yes)
TEST_SRC += \
		$(DIR)/test_NUHMSSMNoFVHimalayaEFTHiggs.cpp
endif

ifeq ($(WITH_NUHNMSSMHimalaya),yes)
TEST_SRC += \
		$(DIR)/test_NUHNMSSMHimalaya.cpp
endif

ifeq ($(WITH_NUHNMSSMHimalaya) $(WITH_NUHMSSMNoFVHimalaya),yes yes)
TEST_SRC += \
		$(DIR)/test_NUHMSSMNoFVHimalaya_NUHNMSSMHimalaya.cpp
endif

ifeq ($(ENABLE_LOOPTOOLS), yes)
TEST_SRC += \
		$(DIR)/test_looplibrary_looptools.cpp
endif

ifeq ($(ENABLE_COLLIER), yes)
TEST_SRC += \
		$(DIR)/test_looplibrary_collier.cpp \
		$(DIR)/test_loop_library_collier_errors.cpp
endif

endif # shooting

ifeq ($(ENABLE_FFLITE), yes)
TEST_SRC += \
		$(DIR)/test_looplibrary_fflite.cpp
endif

# UV finiteness of all observables (needs Collier for Delta_UV): one test
# per model, generated from test_uv_finiteness.cpp.in, with the input
# test/data/uv_finiteness/<model>.in.spc (not the SM, whose observables,
# being BSM contributions only, are all zero)
UV_FINITENESS_MODELS := \
		DiracGauginos GrimusNeufeld GrimusNeufeldLFV MRSSM2 MSSM MSSMCPV NMSSM S3 \
		S3LFV ScalarLeptoquarks InertLFV

ifeq ($(ENABLE_COLLIER), yes)
TEST_SRC += \
		$(foreach M,$(UV_FINITENESS_MODELS),$(if $(filter yes,$(WITH_$(M))),$(DIR)/test_$(M)_uv_finiteness.cpp))
endif

ifeq ($(ENABLE_LILITH), yes)
TEST_SRC += \
		$(DIR)/test_lilith_interface.cpp
endif

ifeq ($(ENABLE_HIGGSTOOLS), yes)
TEST_SRC += \
		$(DIR)/test_HiggsTools_bsm_decays.cpp \
		$(DIR)/test_HiggsTools_datasets.cpp
endif

ifneq ($(findstring two_scale,$(SOLVERS)),)
TEST_SRC += \
		$(DIR)/test_two_scale_running_precision.cpp \
		$(DIR)/test_two_scale_solver.cpp

ifeq ($(WITH_SOFTSUSY),yes)
TEST_SRC += \
		$(DIR)/test_betafunction.cpp \
		$(DIR)/test_legacy_diagonalization.cpp \
		$(DIR)/test_lowe.cpp \
		$(DIR)/test_QedQcd.cpp \
		$(DIR)/test_rk.cpp \
		$(DIR)/test_two_scale_mssm_solver.cpp \
		$(DIR)/test_two_scale_mssm_initial_guesser.cpp
endif

ifeq ($(WITH_SM) $(WITH_SOFTSUSY),yes yes)
TEST_SRC += \
		$(DIR)/test_SM_weinberg_angle_meta.cpp
endif

ifeq ($(WITH_SOFTSUSY) $(WITH_CMSSM),yes yes)
TEST_SRC += \
		$(DIR)/test_loopfunctions.cpp \
		$(DIR)/test_sfermions.cpp \
		$(DIR)/test_CMSSM_beta_function_benchmark.cpp \
		$(DIR)/test_CMSSM_high_scale_constraint.cpp \
		$(DIR)/test_CMSSM_higgs_iteration.cpp \
		$(DIR)/test_CMSSM_initial_guesser.cpp \
		$(DIR)/test_CMSSM_low_scale_constraint.cpp \
		$(DIR)/test_CMSSM_model.cpp \
		$(DIR)/test_CMSSM_slha_output.cpp \
		$(DIR)/test_CMSSM_spectrum.cpp \
		$(DIR)/test_CMSSM_susy_scale_constraint.cpp \
		$(DIR)/test_CMSSM_unitarity.cpp
TEST_SH += \
		$(DIR)/test_CMSSM_gluino.sh
endif

ifeq ($(WITH_SOFTSUSY) $(WITH_CMSSMMassWInput),yes yes)
TEST_SRC += \
		$(DIR)/test_CMSSMMassWInput_spectrum.cpp
endif

ifeq ($(WITH_CMSSMLowPrecision),yes)
TEST_SRC += \
		$(DIR)/test_CMSSMLowPrecision.cpp
endif

ifeq ($(WITH_SOFTSUSY) $(WITH_CMSSMCKM),yes yes)
TEST_SRC += \
		$(DIR)/test_CMSSMCKM_high_scale_constraint.cpp \
		$(DIR)/test_CMSSMCKM_low_scale_constraint.cpp \
		$(DIR)/test_CMSSMCKM_tree_level_spectrum.cpp
TEST_SH += \
		$(DIR)/test_CMSSMCKM_spectrum.sh
endif

ifeq ($(WITH_CMSSMCKM),yes)
TEST_SRC += \
		$(DIR)/test_CMSSMCKM_beta_covariance.cpp
endif

ifeq ($(WITH_SOFTSUSY) $(WITH_NMSSM),yes yes)
TEST_SRC += \
		$(DIR)/test_NMSSM_benchmark.cpp \
		$(DIR)/test_NMSSM_beta_functions.cpp \
		$(DIR)/test_NMSSM_ewsb.cpp \
		$(DIR)/test_NMSSM_high_scale_constraint.cpp \
		$(DIR)/test_NMSSM_initial_guesser.cpp \
		$(DIR)/test_NMSSM_low_scale_constraint.cpp \
		$(DIR)/test_NMSSM_one_loop_spectrum.cpp \
		$(DIR)/test_NMSSM_self_energies.cpp \
		$(DIR)/test_NMSSM_slha_output.cpp \
		$(DIR)/test_NMSSM_spectrum.cpp \
		$(DIR)/test_NMSSM_susy_scale_constraint.cpp \
		$(DIR)/test_NMSSM_tree_level_spectrum.cpp
endif

ifeq ($(WITH_SOFTSUSY) $(WITH_SMSSM),yes yes)
TEST_SRC += \
		$(DIR)/test_SMSSM_beta_functions.cpp \
		$(DIR)/test_SMSSM_ewsb.cpp \
		$(DIR)/test_SMSSM_one_loop_spectrum.cpp \
		$(DIR)/test_SMSSM_tree_level_spectrum.cpp
endif

ifeq ($(ENABLE_SQLITE) $(WITH_CMSSM),yes yes)
TEST_SRC += \
		$(DIR)/test_CMSSM_database.cpp
endif

ifeq ($(WITH_CMSSMCKM),yes)
TEST_SRC += \
		$(DIR)/test_CMSSMCKM_b_to_s_gamma_internal_spectrum.cpp \
		$(DIR)/test_CMSSMCKM_real_charged_Higgs_mixing.cpp \
		$(DIR)/test_CMSSMCKM_super_ckm_input.cpp
endif

ifeq ($(WITH_MRSSM2),yes)
TEST_SRC += \
		$(DIR)/test_MRSSM2_amm.cpp \
		$(DIR)/test_MRSSM2_gluon_self_energy.cpp \
		$(DIR)/test_MRSSM2_mw_calculation.cpp \
		$(DIR)/test_MRSSM2_l_to_lgamma.cpp
endif
ifeq ($(WITH_MRSSM2) $(FLEXIBLEDECAY_MRSSM2), yes yes)
ifeq ($(FLEXIBLESUSY_LOOP_LIBRARY), 1)
TEST_SRC += \
		$(DIR)/test_MRSSM2_FlexibleDecay.cpp \
		$(DIR)/test_MRSSM2_normalized_effc.cpp
endif
ifeq ($(FLEXIBLESUSY_LOOP_LIBRARY), 2)
TEST_SRC += \
		$(DIR)/test_MRSSM2_FlexibleDecay.cpp \
		$(DIR)/test_MRSSM2_normalized_effc.cpp
endif
endif

ifeq ($(WITH_MRSSM2CKM),yes)
TEST_SRC += \
		$(DIR)/test_MRSSM2CKM_b_to_s_gamma.cpp
endif

endif # ifneq ($(findstring two_scale,$(SOLVERS)),)

ifneq ($(findstring semi_analytic,$(SOLVERS)),)

ifeq ($(WITH_CMSSMSemiAnalytic), yes)
TEST_SRC += \
		$(DIR)/test_CMSSMSemiAnalytic_ewsb.cpp \
		$(DIR)/test_CMSSMSemiAnalytic_precision_goal.cpp \
		$(DIR)/test_CMSSMSemiAnalytic_semi_analytic_solutions.cpp
endif

ifeq ($(WITH_CMSSMSemiAnalyticTemporary), yes)
TEST_SRC += \
		$(DIR)/test_CMSSMSemiAnalyticTemporary_boundary_values.cpp
endif

ifeq ($(WITH_CMSSMCPVSemiAnalytic), yes)
TEST_SRC += \
		$(DIR)/test_CMSSMCPVSemiAnalytic_ewsb.cpp \
		$(DIR)/test_CMSSMCPVSemiAnalytic_semi_analytic_solutions.cpp
endif

ifeq ($(WITH_CNMSSM), yes)
TEST_SRC += \
		$(DIR)/test_CNMSSM_ewsb.cpp \
		$(DIR)/test_CNMSSM_semi_analytic_solutions.cpp \
		$(DIR)/test_CNMSSM_sign_vS.cpp
endif

ifeq ($(WITH_CE6SSM), yes)
TEST_SRC += \
		$(DIR)/test_CE6SSM_ewsb.cpp \
		$(DIR)/test_CE6SSM_amm.cpp \
		$(DIR)/test_CE6SSM_semi_analytic_solutions.cpp
endif

ifeq ($(WITH_lowNUHMSSMSemiAnalytic), yes)
TEST_SRC += \
		$(DIR)/test_lowNUHMSSMSemiAnalytic_ewsb.cpp \
		$(DIR)/test_lowNUHMSSMSemiAnalytic_semi_analytic_solutions.cpp
endif

ifeq ($(WITH_munuSSMSemiAnalytic), yes)
TEST_SRC += \
		$(DIR)/test_munuSSMSemiAnalytic_ewsb.cpp \
		$(DIR)/test_munuSSMSemiAnalytic_semi_analytic_solutions.cpp
endif

ifeq ($(WITH_SMSemiAnalytic), yes)
TEST_SRC += \
		$(DIR)/test_SMSemiAnalytic_ewsb.cpp \
		$(DIR)/test_SMSemiAnalytic_semi_analytic_solutions.cpp
endif

ifeq ($(WITH_SSMSemiAnalytic), yes)
TEST_SRC += \
		$(DIR)/test_SSMSemiAnalytic_ewsb.cpp \
		$(DIR)/test_SSMSemiAnalytic_semi_analytic_solutions.cpp
endif

ifeq ($(WITH_SSMMhInput), yes)
TEST_SRC += \
		$(DIR)/test_SSMMhInput_spectrum.cpp
endif

ifeq ($(WITH_THDMII) $(FLEXIBLEDECAY_THDMII), yes yes)
ifeq ($(FLEXIBLESUSY_LOOP_LIBRARY), 1)
TEST_SRC += \
		$(DIR)/test_THDMII_FlexibleDecay.cpp
endif
ifeq ($(FLEXIBLESUSY_LOOP_LIBRARY), 2)
TEST_SRC += \
		$(DIR)/test_THDMII_FlexibleDecay.cpp
endif
endif

ifeq ($(WITH_THDMII),yes)
TEST_SRC += \
		$(DIR)/test_THDMII_unitarity.cpp
endif

ifeq ($(ENABLE_GM2CALC) $(WITH_THDMII),yes yes)
TEST_SH += \
		$(DIR)/test_THDMII_GM2Calc.sh
endif

ifeq ($(WITH_THDMIIEWSBAtMZSemiAnalytic), yes)
TEST_SRC += \
		$(DIR)/test_THDMIIEWSBAtMZSemiAnalytic_ewsb.cpp \
		$(DIR)/test_THDMIIEWSBAtMZSemiAnalytic_semi_analytic_solutions.cpp
endif

ifeq ($(WITH_THDMIIVEVOutput), yes)
TEST_SRC += \
		$(DIR)/test_THDMIIVEVOutput_ewsb.cpp
endif

ifeq ($(WITH_GrimusNeufeld), yes)
TEST_SRC += \
		$(DIR)/test_GrimusNeufeld_Fv_masses.cpp \
		$(DIR)/test_GrimusNeufeld_ewsb.cpp \
		$(DIR)/test_GrimusNeufeld_slha_mixing_blocks.cpp
endif

ifeq ($(WITH_UMSSM), yes)
TEST_SRC += \
		$(DIR)/test_UMSSM_pmns.cpp \
		$(DIR)/test_UMSSM_slha_gauge_blocks.cpp
endif

# W and Z loops of BrLTo3L, LToLConversion vs a type-I seesaw (needs Collier)
ifeq ($(WITH_GrimusNeufeldLFV) $(ENABLE_COLLIER), yes yes)
TEST_SRC += \
		$(DIR)/test_GrimusNeufeldLFV_seesaw.cpp
endif

# mu -> e gamma, mu -> 3e and mu -> e conversion of the S3 leptoquark vs
# analytic results (needs Collier)
ifeq ($(WITH_S3LFV) $(ENABLE_COLLIER), yes yes)
TEST_SRC += \
		$(DIR)/test_S3LFV_lfv.cpp
endif

# leptoquark vertex and wave-function terms of Delta r vs an analytic
# result (colour factor of the quark loops)
ifeq ($(WITH_S3),yes)
TEST_SRC += \
		$(DIR)/test_S3_delta_vb.cpp
endif

ifeq ($(WITH_LRLR),yes)
TEST_SRC += \
		$(DIR)/test_LRLR_gauge_couplings.cpp
endif

# tree-level mu -> 3e through the inert scalars of InertLFV vs analytic result
ifeq ($(WITH_InertLFV),yes)
TEST_SRC += \
		$(DIR)/test_InertLFV_br_l_to_3l_tree.cpp
endif

# tree-level mu -> e conversion of the S1 leptoquark of ScalarLeptoquarks
# (needs Collier)
ifeq ($(WITH_ScalarLeptoquarksLFV) $(ENABLE_COLLIER), yes yes)
TEST_SRC += \
		$(DIR)/test_ScalarLeptoquarksLFV_lfv.cpp
endif

ifneq ($(findstring two_scale,$(SOLVERS)),)
ifeq ($(WITH_CMSSM) $(WITH_CMSSMSemiAnalytic), yes yes)
TEST_SH += \
		$(DIR)/test_CMSSMSemiAnalytic_spectrum.sh

TEST_SRC += \
		$(DIR)/test_CMSSMSemiAnalytic_consistent_solutions.cpp \
		$(DIR)/test_CMSSMSemiAnalytic_ewsb_solution.cpp
endif

ifeq ($(WITH_CMSSMCPV) $(WITH_CMSSMCPVSemiAnalytic), yes yes)
TEST_SH += \
		$(DIR)/test_CMSSMCPVSemiAnalytic_spectrum.sh
endif

ifeq ($(WITH_NMSSM) $(WITH_CNMSSM), yes yes)
TEST_SH += \
		$(DIR)/test_CNMSSM_spectrum.sh

TEST_SRC += \
		$(DIR)/test_CNMSSM_consistent_solutions.cpp
endif

ifeq ($(WITH_E6SSM) $(WITH_CE6SSM), yes yes)
TEST_SH += \
		$(DIR)/test_CE6SSM_spectrum.sh

TEST_SRC += \
		$(DIR)/test_CE6SSM_consistent_solutions.cpp
endif

ifeq ($(WITH_lowNUHMSSM) $(WITH_lowNUHMSSMSemiAnalytic), yes yes)
TEST_SH += \
		$(DIR)/test_lowNUHMSSMSemiAnalytic_spectrum.sh

TEST_SRC += \
		$(DIR)/test_lowNUHMSSMSemiAnalytic_consistent_solutions.cpp
endif

ifeq ($(WITH_munuSSM), yes)
TEST_META += \
		$(DIR)/test_munuSSM_TreeMasses.m

TEST_SRC += \
		$(DIR)/test_munuSSM_amm.cpp \
		$(DIR)/test_munuSSM_slha_yukawa.cpp
endif

ifeq ($(WITH_munuSSM) $(WITH_munuSSMSemiAnalytic), yes yes)
TEST_SRC += \
		$(DIR)/test_munuSSM_mz.cpp

TEST_SH += \
		$(DIR)/test_munuSSMSemiAnalytic_spectrum.sh
endif

ifeq ($(WITH_SM) $(WITH_SMSemiAnalytic), yes yes)
TEST_SH += \
		$(DIR)/test_SMSemiAnalytic_spectrum.sh

TEST_SRC += \
		$(DIR)/test_SMSemiAnalytic_consistent_solutions.cpp
endif

ifeq ($(WITH_SSM) $(WITH_SSMSemiAnalytic), yes yes)
TEST_SH += \
		$(DIR)/test_SSMSemiAnalytic_spectrum.sh

TEST_SRC += \
		$(DIR)/test_SSMSemiAnalytic_consistent_solutions.cpp
endif

ifeq ($(WITH_FlavorAligned2HDM) $(WITH_THDMII),yes yes)
TEST_SH += \
		$(DIR)/test_FlavorAligned2HDM_THDMII.sh
endif

ifeq ($(WITH_THDMII) $(WITH_THDMIIEWSBAtMZSemiAnalytic), yes yes)
TEST_SH += \
		$(DIR)/test_THDMIIEWSBAtMZSemiAnalytic_spectrum.sh

TEST_SRC += \
		$(DIR)/test_THDMIIEWSBAtMZSemiAnalytic_consistent_solutions.cpp
endif

endif # ifneq ($(findstring two_scale,$(SOLVERS)),)

endif # ifneq ($(findstring semi_analytic,$(SOLVERS)),)

ifeq ($(WITH_CMSSM) $(WITH_NMSSM),yes yes)
TEST_SRC += \
		$(DIR)/test_CMSSM_NMSSM_linking.cpp
endif

ifeq ($(WITH_SOFTSUSY) $(WITH_CMSSMNoFV),yes yes)
TEST_SRC += \
		$(DIR)/test_CMSSMNoFV_benchmark.cpp \
		$(DIR)/test_CMSSMNoFV_two_loop_spectrum.cpp
endif

ifeq ($(ENABLE_GM2CALC) $(WITH_CMSSMNoFV),yes yes)
TEST_SH += \
		$(DIR)/test_CMSSMNoFV_GM2Calc.sh
endif

ifeq ($(WITH_SOFTSUSY) $(WITH_CMSSM) $(WITH_CMSSMNoFV),yes yes yes)
TEST_SRC += \
		$(DIR)/test_CMSSMNoFV_beta_functions.cpp \
		$(DIR)/test_CMSSMNoFV_tree_level_spectrum.cpp \
		$(DIR)/test_CMSSMNoFV_low_scale_constraint.cpp \
		$(DIR)/test_CMSSMNoFV_weinberg_angle_meta.cpp
endif

ifeq ($(WITH_CMSSM) $(WITH_cCMSSM),yes yes)
TEST_SH += \
		$(DIR)/test_cCMSSM.sh
endif

ifeq ($(WITH_CMSSM) $(WITH_CMSSMCKM),yes yes)
TEST_SH += \
		$(DIR)/test_CMSSMCKM_CMSSM_top_pole_mass.sh
endif

ifeq ($(ENABLE_LOOPTOOLS),yes)
ifneq ($(OPERATING_SYSTEM),Darwin)

TEST_SH += \
		$(DIR)/test_pv_crosschecks.sh

TEST_PV_EXE := \
		$(DIR)/test_pv_fflite.x \
		$(DIR)/test_pv_looptools.x \
		$(DIR)/test_pv_softsusy.x

$(DIR)/test_pv_crosschecks.sh.xml: $(TEST_PV_EXE)

ifneq (,$(findstring test,$(MAKECMDGOALS)))
ALLDEP += $(LIBFFLITE_DEP)
endif

endif # ifneq ($(OPERATING_SYSTEM),Darwin)
endif # ifeq ($(ENABLE_LOOPTOOLS),yes)

ifeq ($(WITH_BLSMlightZp),yes)
TEST_SH += \
		$(DIR)/test_BLSMlightZp_ZZp_mixing.sh
endif

ifeq ($(WITH_MSSM),yes)
TEST_SH += \
		$(DIR)/test_standalone.sh
TEST_SRC += \
		$(DIR)/test_MSSM_beta_function_benchmark.cpp \
		$(DIR)/test_MSSM_cxx_qft_fields.cpp \
		$(DIR)/test_MSSM_gluon_self_energy.cpp \
		$(DIR)/test_MSSM_self_energy_matrices.cpp
endif
ifeq ($(WITH_MSSM) $(ENABLE_COLLIER),yes yes)
TEST_SH += \
		$(DIR)/test_MSSM_br_l_to_3l.sh
endif
ifeq ($(WITH_MSSM) $(FLEXIBLEDECAY_MSSM), yes yes)
ifeq ($(FLEXIBLESUSY_LOOP_LIBRARY), 1)
TEST_SRC += \
		$(DIR)/test_MSSM_FlexibleDecay.cpp \
		$(DIR)/test_MSSM_FlexibleDecay_ward.cpp
endif
ifeq ($(FLEXIBLESUSY_LOOP_LIBRARY), 2)
TEST_SRC += \
		$(DIR)/test_MSSM_FlexibleDecay.cpp \
		$(DIR)/test_MSSM_FlexibleDecay_ward.cpp
endif
endif

ifeq ($(WITH_BLSMVectorDecays) $(FLEXIBLEDECAY_BLSMVectorDecays) $(ENABLE_COLLIER) $(ENABLE_LOOPTOOLS), yes yes yes yes)
TEST_SRC += \
		$(DIR)/test_BLSMVectorDecays_FlexibleDecay.cpp
endif

ifeq ($(WITH_LRLR) $(FLEXIBLEDECAY_LRLR) $(ENABLE_COLLIER) $(ENABLE_LOOPTOOLS), yes yes yes yes)
TEST_SRC += \
		$(DIR)/test_LRLR_FlexibleDecay.cpp
endif

ifeq ($(WITH_CMSSM),yes)
TEST_SH += \
		$(DIR)/test_CMSSM_slha_doubled_blocks.sh \
		$(DIR)/test_CMSSM_memory_leaks.sh \
		$(DIR)/test_CMSSM_scan.sh \
		$(DIR)/test_CMSSM_QedQcd_exception.sh \
		$(DIR)/test_CMSSM_QedQcd_no_convergence.sh \
		$(DIR)/test_CMSSM_sm_input_error.sh \
		$(DIR)/test_CMSSM_streams.sh
TEST_SRC += \
		$(DIR)/test_CMSSM_mass_eigenstates_decoupling_scheme.cpp \
		$(DIR)/test_CMSSM_slha.cpp \
		$(DIR)/test_CMSSM_slha_input.cpp \
		$(DIR)/test_CMSSM_two_loop_spectrum.cpp \
		$(DIR)/test_CMSSM_info.cpp \
		$(DIR)/test_CMSSM_mw_calculation.cpp \
		$(DIR)/test_CMSSM_symmetric_beta.cpp \
		$(DIR)/test_CMSSM_ewsb_fallback.cpp
endif

ifeq ($(WITH_SM),yes)
TEST_META += \
		$(DIR)/test_SM_vvvv.m
TEST_SRC += \
		$(DIR)/test_SM_beta_functions.cpp \
		$(DIR)/test_SM_amm.cpp \
		$(DIR)/test_SM_unitarity.cpp \
		$(DIR)/test_SM_low_scale_constraint.cpp \
		$(DIR)/test_SM_mass_eigenstates_interface.cpp \
		$(DIR)/test_SM_mass_eigenstates_decoupling_scheme.cpp \
		$(DIR)/test_SM_one_loop_spectrum.cpp \
		$(DIR)/test_SM_no_convergence_output.cpp \
		$(DIR)/test_SM_observable_problems.cpp \
		$(DIR)/test_SM_higgs_loop_corrections.cpp \
		$(DIR)/test_SM_tree_level_spectrum.cpp \
		$(DIR)/test_SM_two_loop_spectrum.cpp \
		$(DIR)/test_SM_three_loop_spectrum.cpp \
		$(DIR)/test_SM_mw_calculation.cpp \
		$(DIR)/test_SM_yukawa_convention.cpp \
		$(DIR)/test_SM_weinberg_angle.cpp
TEST_SH += \
		$(DIR)/test_SM_invalid_point_output.sh \
		$(DIR)/test_SM_observable_problems.sh
endif

# The test sources created by Mathematica (test_*.meta) are registered
# when the meta code is enabled, and in the dry run that counts the build
# steps, which runs with ENABLE_META=no but passes the real setting in
# FS_PROGRESS_ENABLE_META (see FS_PROGRESS_STEPS in config/Makefile.in).
TEST_META_SRC_ENABLED := $(if $(filter yes,$(ENABLE_META) $(FS_PROGRESS_ENABLE_META)),yes,no)

ifeq ($(WITH_SM) $(TEST_META_SRC_ENABLED),yes yes)
TEST_SRC += \
		$(DIR)/test_SM_cxxdiagrams.cpp
endif
ifeq ($(WITH_SM) $(FLEXIBLEDECAY_SM), yes yes)
TEST_SRC += \
		$(DIR)/test_SM_cxxvertices.cpp
ifeq ($(FLEXIBLESUSY_LOOP_LIBRARY), 1)
TEST_SRC += \
		$(DIR)/test_SM_FlexibleDecay.cpp
endif
ifeq ($(FLEXIBLESUSY_LOOP_LIBRARY), 2)
TEST_SRC += \
		$(DIR)/test_SM_FlexibleDecay.cpp
endif
ifeq ($(ENABLE_COLLIER),yes)
TEST_SH += \
		$(DIR)/test_SM_decays_without_loop_library.sh \
		$(DIR)/test_SM_run_decays.sh
endif
endif

ifeq ($(ENABLE_FEYNARTS) $(ENABLE_FORMCALC) $(TEST_META_SRC_ENABLED),yes yes yes)
ifeq ($(WITH_SM),yes)
TEST_SRC += \
		$(DIR)/test_SM_npointfunctions.cpp \
		$(DIR)/test_SM_matching_selfenergy_Fd.cpp
endif
ifeq ($(WITH_MSSM),yes)
TEST_SRC += \
		$(DIR)/test_MSSM_npointfunctions.cpp \
		$(DIR)/test_MSSM_matching_selfenergy_Fd.cpp
ifeq ($(ENABLE_COLLIER),yes)
TEST_SRC += \
		$(DIR)/test_MSSM_lfv_decoupling.cpp \
		$(DIR)/test_MSSM_lfv_reference.cpp
endif
endif
endif

ifeq ($(WITH_SMHighPrecision),yes)
TEST_SRC += \
		$(DIR)/test_SMHighPrecision_two_loop_spectrum.cpp
endif

ifeq ($(WITH_SMRealCKM),yes)
TEST_SRC += \
		$(DIR)/test_SMRealCKM_ckm.cpp
endif

ifeq ($(WITH_SMSU3),yes)
TEST_SRC += \
		$(DIR)/test_SMSU3_low_scale_constraint.cpp
TEST_META += \
		$(DIR)/test_SMSU3_TreeMasses.m
endif

ifeq ($(WITH_NSM),yes)
TEST_SRC += \
		$(DIR)/test_NSM_low_scale_constraint.cpp
endif

ifeq ($(WITH_InertMSSM),yes)
TEST_SRC += \
		$(DIR)/test_InertMSSM_inert_charginos.cpp
endif

ifeq ($(WITH_lowMSSM) $(WITH_CMSSM),yes yes)
TEST_SH += \
		$(DIR)/test_lowMSSM.sh
endif

ifeq ($(WITH_lowNMSSM) $(WITH_SOFTSUSY),yes yes)
TEST_SH += \
		$(DIR)/test_lowNMSSM_spectrum.sh
endif

ifeq ($(WITH_lowNMSSM),yes)
TEST_SRC += \
		$(DIR)/test_lowNMSSM_2loop_singlet_sign.cpp
endif

ifeq ($(WITH_CMSSMGSLBroyden),yes)
TEST_SRC += \
		$(DIR)/test_CMSSMGSLBroyden_ewsb_failure.cpp
endif

ifeq ($(WITH_CMSSMGSLHybrid) $(WITH_CMSSMGSLHybridS) $(WITH_CMSSMGSLBroyden) $(WITH_CMSSMGSLNewton) $(WITH_CMSSMFPIRelative) $(WITH_CMSSMFPIAbsolute) $(WITH_CMSSMFPITadpole),yes yes yes yes yes yes yes)
TEST_SRC += \
		$(DIR)/test_compare_ewsb_solvers.cpp
endif

ifeq ($(WITH_CMSSMCPV),yes)
TEST_SRC += \
		$(DIR)/test_CMSSMCPV_ewsb.cpp \
		$(DIR)/test_CMSSMCPV_edm.cpp \
		$(DIR)/test_CMSSMCPV_hermitian_beta.cpp
endif
ifeq ($(WITH_CMSSMCPV) $(ENABLE_LIBRARYLINK),yes yes)
TEST_META += \
		$(DIR)/test_CMSSMCPV_librarylink.m
endif

ifeq ($(WITH_CMSSMCPV) $(WITH_CMSSM),yes yes)
TEST_SRC += \
		$(DIR)/test_CMSSMCPV_mw_calculation.cpp \
		$(DIR)/test_CMSSMCPV_tree_level_spectrum.cpp
TEST_SH += \
		$(DIR)/test_CMSSMCPV_spectrum.sh
endif

ifeq ($(WITH_MSSMNoFV),yes)
TEST_META += \
		$(DIR)/test_MSSMNoFV_TreeMasses.m
endif

ifeq ($(WITH_MSSMCPVEFTHiggs),yes)
TEST_SRC += \
		$(DIR)/test_MSSMCPVEFTHiggs_rephasing_invariance.cpp
endif

ifeq ($(WITH_MSSMCPV),yes)
TEST_SRC += \
		$(DIR)/test_MSSMCPV_rephasing_invariance.cpp \
		$(DIR)/test_MSSMCPV_unitarity.cpp \
		$(DIR)/test_MSSMCPV_gluino_phase.cpp \
		$(DIR)/test_MSSMCPV_amm_complex.cpp
TEST_META += \
		$(DIR)/test_MSSMCPV_TreeMasses.m
ifeq ($(ENABLE_COLLIER),yes)
TEST_SRC += \
		$(DIR)/test_MSSMCPV_mu_e_conversion.cpp
endif
ifeq ($(FLEXIBLEDECAY_MSSMCPV), yes)
ifeq ($(FLEXIBLESUSY_LOOP_LIBRARY), 1)
TEST_SRC += \
		$(DIR)/test_MSSMCPV_FlexibleDecay.cpp \
		$(DIR)/test_MSSMCPV_rephasing_observables.cpp
endif
ifeq ($(FLEXIBLESUSY_LOOP_LIBRARY), 2)
TEST_SRC += \
		$(DIR)/test_MSSMCPV_FlexibleDecay.cpp \
		$(DIR)/test_MSSMCPV_rephasing_observables.cpp
endif
endif
endif

ifeq ($(WITH_NMSSMCPV),yes)
TEST_SRC += \
		$(DIR)/test_NMSSMCPV_ewsb.cpp
endif

ifeq ($(WITH_NMSSMCPV) $(WITH_NMSSM),yes yes)
TEST_SRC += \
		$(DIR)/test_NMSSMCPV_tree_level_spectrum.cpp
endif

ifeq ($(WITH_NUTNMSSM),yes)
TEST_SH += \
		$(DIR)/test_NUTNMSSM.sh
endif

ifeq ($(WITH_NUTNMSSM) $(WITH_SOFTSUSY),yes yes)
TEST_SRC += \
		$(DIR)/test_NUTNMSSM_spectrum.cpp
endif

ifeq ($(WITH_VCMSSM) $(WITH_CMSSM),yes yes)
TEST_SRC += \
		$(DIR)/test_VCMSSM_ewsb.cpp
TEST_SH += \
		$(DIR)/test_VCMSSM_spectrum.sh
endif

ifeq ($(WITH_HSSUSY),yes)
TEST_SH += \
		$(DIR)/test_HSSUSY_SUSYHD.sh \
		$(DIR)/test_HSSUSY_alpha_b_alpha_s.sh \
		$(DIR)/test_HSSUSY_gluino_sign.sh \
		$(DIR)/test_HSSUSY_uncertainty_terms.sh
endif
ifeq ($(WITH_HSSUSY) $(ENABLE_LIBRARYLINK),yes yes)
TEST_META += \
		$(DIR)/test_HSSUSY_uncertainty.m
endif

ifeq ($(WITH_NUHMSSMEFTHiggs) $(WITH_NUHMSSM),yes yes)
TEST_SH += \
		$(DIR)/test_NUHMSSMEFTHiggs.sh
endif

ifeq ($(WITH_HSSUSY) $(WITH_MSSMEFTHiggs) $(WITH_MSSMMuBMu),yes yes yes)
TEST_SH += \
		$(DIR)/test_MSSMEFTHiggs.sh
endif

ifeq ($(WITH_MSSMEFTHiggs),yes)
TEST_SRC += \
		$(DIR)/test_MSSMEFTHiggs_lambda_threshold_correction.cpp
TEST_SH += \
		$(DIR)/test_MSSMEFTHiggs_no_bsm_masses.sh
endif
ifeq ($(WITH_MSSMEFTHiggs) $(ENABLE_LIBRARYLINK),yes yes)
TEST_META += \
		$(DIR)/test_MSSMEFTHiggs_uncertainty.m
TEST_SH += \
		$(DIR)/test_MSSMEFTHiggs_librarylink.sh
endif

ifeq ($(WITH_MSSMEFTHiggs) $(WITH_MSSMNoFVEFTHiggs),yes yes)
TEST_SH += \
		$(DIR)/test_MSSMNoFVEFTHiggs.sh
endif

ifeq ($(WITH_NMSSMEFTHiggsTwoScale) $(WITH_lowNMSSM),yes yes)
TEST_SH += \
		$(DIR)/test_NMSSMEFTHiggsTwoScale.sh
endif

ifeq ($(WITH_SMHighPrecision) $(WITH_SMEFTHiggs),yes yes)
TEST_SH += \
		$(DIR)/test_SMEFTHiggs.sh
endif

ifeq ($(WITH_SMEFTHiggs),yes)
TEST_SH += \
		$(DIR)/test_SMEFTHiggs_problems_once.sh
endif

ifeq ($(WITH_SplitMSSM),yes)
TEST_SRC += \
		$(DIR)/test_SplitMSSM_gluino_threshold.cpp
endif

ifeq ($(WITH_SplitMSSMEFTHiggs),yes)
TEST_SH += \
		$(DIR)/test_SplitMSSMEFTHiggs.sh
endif

ifeq ($(WITH_SMEFTHiggs),yes)
TEST_SH += \
		$(DIR)/test_SMEFTHiggs_sm_input_error.sh
endif

ifeq ($(WITH_SM) $(WITH_SMEFTHiggs) $(ENABLE_LIBRARYLINK),yes yes yes)
TEST_META += \
		$(DIR)/test_multiple_librarylinks.m
endif

ifeq ($(WITH_SM) $(WITH_SMEFTHiggsTopDown),yes yes)
TEST_SRC += \
		$(DIR)/test_SMEFTHiggsTopDown.cpp
endif

ifeq ($(WITH_SM) $(ENABLE_LIBRARYLINK),yes yes)
TEST_SH += \
		$(DIR)/test_flexiblesusy-config.sh
TEST_META += \
		$(DIR)/test_SM_librarylink_errors.m \
		$(DIR)/test_SM_librarylink_higgs_constraints.m \
		$(DIR)/test_SM_librarylink_invalid_paths.m \
		$(DIR)/test_SM_librarylink_missing_pole_masses.m \
		$(DIR)/test_SM_librarylink_no_convergence.m \
		$(DIR)/test_SM_observable_problems.m
endif

ifeq ($(WITH_THDMIIMSSMBC3G) $(WITH_THDMIIMSSMBCApprox) $(WITH_HGTHDMIIMSSMBC3G) $(WITH_HGTHDMIIMSSMBCApprox),yes yes yes yes)

TEST_SH += \
		$(DIR)/test_THDMIIMSSMBCFull_approximation.sh
endif


ifeq ($(WITH_HGTHDMIIMSSMBC) $(WITH_MSSM),yes yes)
TEST_META += \
		$(DIR)/test_HGTHDM_threshold_corrections_scale_invariance.m
endif

ifeq ($(WITH_THDMIIMSSMBC) $(WITH_MSSM),yes yes)
TEST_META += \
		$(DIR)/test_THDM_threshold_corrections_scale_invariance.m
endif

ifeq ($(WITH_THDMIIMSSMBC) $(WITH_HGTHDMIIMSSMBC),yes yes)
TEST_META += \
		$(DIR)/test_HGTHDM_THDM_threshold_corrections_scale_invariance.m
endif

ifeq ($(WITH_SM),yes)
TEST_META += \
		$(DIR)/test_SM_3loop_beta.m \
		$(DIR)/test_SM_TreeMasses.m
endif

ifeq ($(WITH_SM) $(WITH_SMNoFV),yes yes)
TEST_SRC += \
		$(DIR)/test_SMNoFV_top_pole_mass.cpp
endif

ifeq ($(WITH_SMnoGUT),yes)
TEST_SRC += \
		$(DIR)/test_SMnoGUT_initial_guesser.cpp
TEST_META += \
		$(DIR)/test_SMnoGUT_3loop_beta.m
endif

ifeq ($(WITH_CMSSM),yes)
TEST_META += \
		$(DIR)/test_CMSSM_3loop_beta.m
endif
ifeq ($(WITH_CMSSM) $(ENABLE_LIBRARYLINK),yes yes)
TEST_META += \
		$(DIR)/test_CMSSM_unitarity.m \
		$(DIR)/test_CMSSM_librarylink.m \
		$(DIR)/test_CMSSM_librarylink_parallel.m
TEST_SH += \
		$(DIR)/test_CMSSM_librarylink_slha.sh
endif

TEST_OBJ := \
		$(patsubst %.cpp, %.o, $(filter %.cpp, $(TEST_SRC)))

TEST_OBJ +=	$(foreach i, 1 2 3 4 5 6 7 8, $(DIR)/test_linalg2_part$(i).o)

$(DIR)/test_linalg2_part%.d: $(DIR)/test_linalg2.cpp | $(DEPGEN)
	$(Q)$(DEPGEN) $(CPPFLAGS) -DTEST_LINALG2_PART$* -MM -MI -o '$@' -MT '$(@:.d=.o)' $<

$(DIR)/test_linalg2_part%.o: $(DIR)/test_linalg2.cpp
	@$(MSG)
	$(Q)$(CXX) $(CPPFLAGS) -DTEST_LINALG2_PART$* $(CXXFLAGS) -c $< -o $@

$(foreach i, 2 3 4 5 6 7 8, $(eval \
$(DIR)/test_linalg2_part$(i).o: | $(DIR)/test_linalg2_part$(shell echo $$(($(i)-1))).o))

TEST_DEP := \
		$(TEST_OBJ:.o=.d)

# Test sources created by Mathematica (CREATE_TEST_META_SRC).  Their
# dependency files are written when they are compiled, instead of being
# remade as makefiles: otherwise make would create the sources while it
# remakes its makefiles, before the progress counter [step/total]
# exists.  The dependency file of the last compilation lists the headers
# the object depends on, which is all a rebuild needs; the source itself
# depends on the code generation of its model.
TEST_META_GEN_SRC := \
		$(filter $(patsubst %.meta,%.cpp,$(wildcard $(DIR)/test_*.meta)),$(TEST_SRC))
TEST_META_GEN_OBJ := $(TEST_META_GEN_SRC:.cpp=.o)
TEST_META_GEN_DEP := $(TEST_META_GEN_SRC:.cpp=.d)
TEST_DEP := $(filter-out $(TEST_META_GEN_DEP),$(TEST_DEP))

$(TEST_META_GEN_DEP): ;
-include $(TEST_META_GEN_DEP)

$(TEST_META_GEN_OBJ): %.o: %.cpp | $(DEPGEN)
	@$(MSG)
	$(Q)$(DEPGEN) $(CPPFLAGS) -MM -MI -o '$*.d' -MT '$*.o' $<
	$(Q)$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@

ifeq ($(ENABLE_META),yes)
# Dependency files miss headers that don't exist yet (depgen -MI), such as
# the generated headers of a model test whose .d file was created before the
# code generation.  Recreate them after each code generation.
$(TEST_DEP): $(addsuffix /00_DELETE_ME_TO_RERUN_METACODE,$(MODELS))
endif

TEST_EXE := \
		$(TEST_OBJ:.o=.x)

TEST_XML      := $(DIR)/test.xml
TEST_EXE_XML  := $(TEST_EXE:.x=.x.xml)
TEST_SH_XML   := $(TEST_SH:.sh=.sh.xml)
TEST_META_XML := $(TEST_META:.m=.m.xml)
TEST_ALL_XML  := $(TEST_EXE_XML) $(TEST_SH_XML)
ifeq ($(ENABLE_META),yes)
TEST_ALL_XML  += $(TEST_META_XML)
endif

TEST_ALL_LOG  := $(TEST_ALL_XML:.xml=.log)
# logs of the test sources created by Mathematica (CREATE_TEST_META_SRC)
TEST_META_SRC_ALL_LOG := $(addsuffix .log,$(wildcard $(DIR)/*.meta))

ifeq ($(ENABLE_LOOPTOOLS),yes)
ifneq ($(OPERATING_SYSTEM),Darwin)
$(DIR)/test_pv_fflite.x    : CPPFLAGS += $(BOOSTFLAGS) $(EIGENFLAGS) -DTEST_PV_FFLITE
$(DIR)/test_pv_looptools.x : CPPFLAGS += $(BOOSTFLAGS) $(EIGENFLAGS) -DTEST_PV_LOOPTOOLS
$(DIR)/test_pv_softsusy.x  : CPPFLAGS += $(BOOSTFLAGS) $(EIGENFLAGS) -DTEST_PV_SOFTSUSY
endif
endif

$(DIR)/test_threshold_loop_functions.x: CPPFLAGS += -DTEST_DATA_DIR="\"test/data/threshold_loop_functions\""

$(DIR)/test_amm_loop_functions.x: CPPFLAGS += -DTEST_DATA_DIR="\"test/data/amm_loop_functions\""

$(DIR)/test_lilith_interface.d $(DIR)/test_lilith_interface.x: CPPFLAGS += $(PYTHONFLAGS)

# includes HiggsTools headers to check the predictions passed to it
$(DIR)/test_HiggsTools_bsm_decays.o $(DIR)/test_HiggsTools_bsm_decays.d: CPPFLAGS += $(HIGGSTOOLSFLAGS)

.PHONY:         all-$(MODNAME) clean-$(MODNAME) distclean-$(MODNAME) \
		clean-$(MODNAME)-dep clean-$(MODNAME)-log \
		clean-$(MODNAME)-lib clean-$(MODNAME)-obj \
		execute-tests execute-meta-tests execute-compiled-tests \
		execute-shell-tests

all-$(MODNAME): $(LIBPV) $(LIBTEST) $(TEST_EXE) $(TEST_XML)
		@printf "%s\n" "All tests passed."

clean-$(MODNAME)-dep: clean-SOFTSUSY-dep
		$(Q)-rm -f $(TEST_DEP)
		$(Q)-rm -f $(TEST_META_GEN_DEP)
		$(Q)-rm -f $(LIBTEST_DEP)
		$(Q)-rm -f $(LIBPV_DEP)

clean-$(MODNAME)-lib: clean-SOFTSUSY-lib
		$(Q)-rm -f $(LIBTEST)
		$(Q)-rm -f $(LIBPV)

clean-$(MODNAME)-obj: clean-SOFTSUSY-obj
		$(Q)-rm -f $(TEST_OBJ)
		$(Q)-rm -f $(LIBTEST_OBJ)
		$(Q)-rm -f $(LIBPV_OBJ)

clean-$(MODNAME)-log:
		$(Q)-rm -f $(TEST_XML)
		$(Q)-rm -f $(TEST_ALL_XML)
		$(Q)-rm -f $(TEST_ALL_LOG)
		$(Q)-rm -f $(TEST_META_SRC_ALL_LOG)

clean-$(MODNAME): clean-$(MODNAME)-dep clean-$(MODNAME)-obj \
                  clean-$(MODNAME)-lib clean-$(MODNAME)-log
		$(Q)-rm -f $(TEST_EXE)
		$(Q)-rm -f $(PV_DEP_EXE)
		$(Q)-rm -f $(TEST_PV_EXE)

distclean-$(MODNAME): clean-$(MODNAME)
		@true

clean-obj::     clean-$(MODNAME)-obj

clean::         clean-$(MODNAME)

distclean::     distclean-$(MODNAME)

execute-tests:  $(TEST_XML)
		@printf "%s\n" "All tests passed."

ifeq ($(ENABLE_META),yes)
execute-meta-tests: $(TEST_META_XML)
		@printf "%s\n" "All meta tests passed."
else
execute-meta-tests:
		@printf "%s\n" "No meta tests run (the meta code is disabled)."
endif

execute-compiled-tests: $(TEST_EXE_XML)
		@printf "%s\n" "All compiled tests passed."

execute-shell-tests: $(TEST_SH_XML)
		@printf "%s\n" "All shell script tests passed."

# Creates .xml file with test result.  The file of a failed test is removed
# again: it is the target of the rule, so if it stayed, the next `make
# execute-tests' would take the test as passed and not run it.
PTR = write_test_result_file() { \
	{ \
		printf "<test>\n"; \
		printf "\t<name>%s</name>\n" "$$2"; \
		printf "\t<date>%s</date>\n" "$$(date)"; \
		printf "\t<commit>%s</commit>\n" "$$(git describe --tags 2> /dev/null || echo unknown)"; \
		printf "\t<status>%s</status>\n" "$$1"; \
		printf "\t<logfile>%s</logfile>\n" "$$(basename $$4)"; \
		printf "</test>\n"; \
	} > "$$3" ; \
	if [ $$1 = 0 ]; then \
		printf "%-66s %4s\n" "$$2" "OK"; \
	else \
		printf "%-66s %4s\n" "$$2" "FAILED"; \
		rm -f "$$3"; \
	fi; \
	return $$1; \
}

$(DIR)/%.x.xml: $(DIR)/%.x
		@rm -f $@ $(@:.xml=.log)
		@$(PTR); \
		BOOST_TEST_CATCH_SYSTEM_ERRORS="no" \
		$< --log_level=test_suite >> $(@:.xml=.log) 2>&1; \
		write_test_result_file $$? $< $@ $(@:.xml=.log)

$(DIR)/%.m.xml: $(DIR)/%.m $(META_SRC)
		@rm -f $@ $(@:.xml=.log)
		@$(PTR); \
		printf "%s" "AppendTo[\$$Path, \"./meta/\"]; \
		CheckAbort[Check[Get[\"$<\"], \
		Print[\"Error: syntax error in the test file\"]; Quit[1], \
		{Syntax::sntx, Syntax::sntxf, Syntax::sntxi, Syntax::tsntxi, \
		Syntax::bktmcp, Syntax::sntue}]; \
		Quit[If[TrueQ[TestSuite\`GetNumberOfFailedTests[] == 0], 0, 1]], \
		Print[\"Error: test aborted\"]; Quit[1]]" | "$(MATH)" >> $(@:.xml=.log) 2>&1; \
		write_test_result_file $$? $< $@ $(@:.xml=.log)

$(DIR)/test_MSSM_higgs_symbols.sh.xml: $(LIB_model_specific_MSSM_higgs)

$(DIR)/%.sh.xml: $(DIR)/%.sh
		@rm -f $@ $(@:.xml=.log)
		@$(PTR); \
		MATH_CMD="$(MATH)" $< >> $(@:.xml=.log) 2>&1; \
		write_test_result_file $$? $< $@ $(@:.xml=.log)

$(TEST_XML): $(TEST_ALL_XML)
		@echo "Creating $@"
		@{ \
		printf '%s\n' '<?xml version="1.0" encoding="UTF-8"?>'; \
		printf '%s\n' '<?xml-stylesheet type="text/xsl" href="test.xsl"?>'; \
		printf '<tests date="%s">\n' "$$(date)"; \
		for f in $^ ; do printf '\t<test filename="%s"/>\n' "$$(basename $$f)"; done; \
		printf '%s\n' '</tests>'; \
		} > $@

$(DIR)/test_depgen.sh.xml: $(DEPGEN_EXE)

$(DIR)/test_looplibrary_environment.sh.xml : $(DIR)/test_looplibrary_environment.x

$(DIR)/test_lowMSSM.sh.xml: $(EXECMSSM_EXE) $(EXElowMSSM_EXE)

$(DIR)/test_MSSM_br_l_to_3l.sh.xml: $(EXEMSSM_EXE)

$(DIR)/test_CMSSMCKM_CMSSM_top_pole_mass.sh.xml: $(EXECMSSM_EXE) $(EXECMSSMCKM_EXE)

# Mathematica tests that load other files outside of meta/
$(DIR)/test_FFV_form_factors_analytic.m.xml: \
	$(DIR)/FFV_form_factors_analytic.m $(DIR)/FFV_form_factors_PackageX.m
$(DIR)/test_HSSUSY_uncertainty.m.xml: \
	model_files/HSSUSY/HSSUSY_uncertainty_estimate.m
$(DIR)/test_MSSMEFTHiggs_uncertainty.m.xml: \
	model_files/MSSMEFTHiggs/MSSMEFTHiggs_uncertainty_estimate.m
$(DIR)/test_NUHMSSMNoFVHimalaya_uncertainty.m.xml: \
	model_files/NUHMSSMNoFVHimalaya/NUHMSSMNoFVHimalaya_uncertainty_estimate.m
$(DIR)/test_THDM_threshold_corrections.m.xml: \
	$(DIR)/model_files/THDMIIMSSMBC3G/FlexibleSUSY.m.in \
	model_files/HTHDMIIMSSMBC/FlexibleSUSY.m.in \
	model_files/HGTHDMIIMSSMBC/FlexibleSUSY.m.in
$(DIR)/test_THDM_threshold_corrections_gauge.m.xml: \
	$(DIR)/model_files/THDMIIMSSMBC3G/FlexibleSUSY.m.in

$(DIR)/test_run_all_spectrum_generators.sh.xml: allexec

# Tests that run spectrum generators (models/<M>/run_<M>.x) or load
# LibraryLink libraries (models/<M>/<M>_librarylink.m) depend on them, so
# that `make execute-tests' works without a previous `make'.  The variables
# are empty for models that aren't configured, and these tests are only run
# when their models are.
$(DIR)/test_BLSMlightZp_ZZp_mixing.sh.xml: $(EXEBLSMlightZp_EXE)
$(DIR)/test_cCMSSM.sh.xml: $(EXEcCMSSM_EXE) $(EXECMSSM_EXE)
$(DIR)/test_CE6SSM_spectrum.sh.xml: $(EXECE6SSM_EXE) $(EXEE6SSM_EXE)
$(DIR)/test_CMSSM_gluino.sh.xml: $(EXECMSSM_EXE)
$(DIR)/test_CMSSM_librarylink.m.xml: $(EXECMSSM_EXE)
$(DIR)/test_CMSSM_librarylink_slha.sh.xml: $(EXECMSSM_EXE)
$(DIR)/test_CMSSM_memory_leaks.sh.xml: $(EXECMSSM_EXE)
$(DIR)/test_CMSSM_QedQcd_exception.sh.xml: $(EXECMSSM_EXE)
$(DIR)/test_CMSSM_QedQcd_no_convergence.sh.xml: $(EXECMSSM_EXE)
$(DIR)/test_CMSSM_slha_doubled_blocks.sh.xml: $(EXECMSSM_EXE)
$(DIR)/test_CMSSM_slha_output.x.xml: $(EXECMSSM_EXE)
$(DIR)/test_CMSSM_sm_input_error.sh.xml: $(EXECMSSM_EXE)
$(DIR)/test_CMSSM_scan.sh.xml: $(EXECMSSM_EXE)
$(DIR)/test_CMSSM_streams.sh.xml: $(EXECMSSM_EXE)
$(DIR)/test_CMSSMCKM_spectrum.sh.xml: $(EXECMSSMCKM_EXE)
$(DIR)/test_CMSSMCPV_librarylink.m.xml: $(EXECMSSMCPV_EXE)
$(DIR)/test_CMSSMCPV_spectrum.sh.xml: $(EXECMSSMCPV_EXE) $(EXECMSSM_EXE)
$(DIR)/test_CMSSMCPVSemiAnalytic_spectrum.sh.xml: $(EXECMSSMCPVSemiAnalytic_EXE) $(EXECMSSMCPV_EXE)
$(DIR)/test_CMSSMNoFV_GM2Calc.sh.xml: $(EXECMSSMNoFV_EXE)
$(DIR)/test_CMSSMSemiAnalytic_spectrum.sh.xml: $(EXECMSSMSemiAnalytic_EXE) $(EXECMSSM_EXE)
$(DIR)/test_CNMSSM_spectrum.sh.xml: $(EXECNMSSM_EXE) $(EXENMSSM_EXE)
$(DIR)/test_compare_ewsb_solvers.x.xml: \
	$(EXECMSSMFPIAbsolute_EXE) $(EXECMSSMFPIRelative_EXE) \
	$(EXECMSSMFPITadpole_EXE) $(EXECMSSMGSLBroyden_EXE) \
	$(EXECMSSMGSLHybridS_EXE) $(EXECMSSMGSLHybrid_EXE) \
	$(EXECMSSMGSLNewton_EXE)
$(DIR)/test_HSSUSY_SUSYHD.sh.xml: $(EXEHSSUSY_EXE)
$(DIR)/test_HSSUSY_alpha_b_alpha_s.sh.xml: $(EXEHSSUSY_EXE)
$(DIR)/test_HSSUSY_gluino_sign.sh.xml: $(EXEHSSUSY_EXE)
$(DIR)/test_HSSUSY_uncertainty_terms.sh.xml: $(EXEHSSUSY_EXE)
$(DIR)/test_lowNMSSM_spectrum.sh.xml: $(EXElowNMSSM_EXE)
$(DIR)/test_lowNUHMSSMSemiAnalytic_spectrum.sh.xml: $(EXElowNUHMSSMSemiAnalytic_EXE) $(EXElowNUHMSSM_EXE)
$(DIR)/test_MSSM_lfv_reference.x.xml: $(EXEMSSM_EXE)
$(DIR)/test_MSSMEFTHiggs.sh.xml: $(EXEMSSMEFTHiggs_EXE) $(EXEHSSUSY_EXE) $(EXEMSSMMuBMu_EXE)
$(DIR)/test_MSSMEFTHiggs_librarylink.sh.xml: $(EXEMSSMEFTHiggs_EXE)
$(DIR)/test_MSSMEFTHiggs_no_bsm_masses.sh.xml: $(EXEMSSMEFTHiggs_EXE)
$(DIR)/test_MSSMNoFVEFTHiggs.sh.xml: $(EXEMSSMNoFVEFTHiggs_EXE) $(EXEMSSMEFTHiggs_EXE)
$(DIR)/test_munuSSMSemiAnalytic_spectrum.sh.xml: $(EXEmunuSSMSemiAnalytic_EXE) $(EXEmunuSSM_EXE)
$(DIR)/test_NMSSM_slha_output.x.xml: $(EXENMSSM_EXE)
$(DIR)/test_NMSSMEFTHiggsTwoScale.sh.xml: $(EXENMSSMEFTHiggsTwoScale_EXE) $(EXElowNMSSM_EXE)
$(DIR)/test_NUHMSSMEFTHiggs.sh.xml: $(EXENUHMSSMEFTHiggs_EXE) $(EXENUHMSSM_EXE)
$(DIR)/test_NUHMSSMaltEFTHiggs.sh.xml: $(EXENUHMSSMaltEFTHiggs_EXE) $(EXENUHMSSMalt_EXE)
$(DIR)/test_NUTNMSSM.sh.xml: $(EXENUTNMSSM_EXE)
$(DIR)/test_SM_decays_without_loop_library.sh.xml: $(EXESM_EXE)
$(DIR)/test_SM_invalid_point_output.sh.xml: $(EXESM_EXE)
$(DIR)/test_SM_observable_problems.sh.xml: $(EXESM_EXE)
$(DIR)/test_SM_run_decays.sh.xml: $(EXESM_EXE)
$(DIR)/test_SMEFTHiggs.sh.xml: $(EXESMEFTHiggs_EXE) $(EXESMHighPrecision_EXE)
$(DIR)/test_SMEFTHiggs_problems_once.sh.xml: $(EXESMEFTHiggs_EXE)
$(DIR)/test_SMEFTHiggs_sm_input_error.sh.xml: $(EXESMEFTHiggs_EXE)
$(DIR)/test_SMSemiAnalytic_spectrum.sh.xml: $(EXESMSemiAnalytic_EXE) $(EXESM_EXE)
$(DIR)/test_SplitMSSMEFTHiggs.sh.xml: $(EXESplitMSSMEFTHiggs_EXE)
$(DIR)/test_SSMSemiAnalytic_spectrum.sh.xml: $(EXESSMSemiAnalytic_EXE) $(EXESSM_EXE)
$(DIR)/test_THDMII_GM2Calc.sh.xml: $(EXETHDMII_EXE)
$(DIR)/test_FlavorAligned2HDM_THDMII.sh.xml: $(EXEFlavorAligned2HDM_EXE) $(EXETHDMII_EXE)
$(DIR)/test_THDMIIEWSBAtMZSemiAnalytic_spectrum.sh.xml: $(EXETHDMIIEWSBAtMZSemiAnalytic_EXE) $(EXETHDMII_EXE)
$(DIR)/test_THDMIIMSSMBCFull_approximation.sh.xml: \
	$(EXETHDMIIMSSMBC_EXE) $(EXETHDMIIMSSMBCApprox_EXE) \
	$(EXEHGTHDMIIMSSMBC_EXE) $(EXEHGTHDMIIMSSMBCApprox_EXE)
$(DIR)/test_VCMSSM_spectrum.sh.xml: $(EXEVCMSSM_EXE) $(EXECMSSM_EXE)

ifeq ($(ENABLE_LIBRARYLINK),yes)
$(DIR)/test_CMSSM_librarylink.m.xml: $(LLCMSSM_LIB)
$(DIR)/test_CMSSM_librarylink_parallel.m.xml: $(LLCMSSM_LIB)
$(DIR)/test_CMSSM_librarylink_slha.sh.xml: $(LLCMSSM_LIB)
$(DIR)/test_CMSSM_unitarity.m.xml: $(LLCMSSM_LIB)
$(DIR)/test_CMSSMCPV_librarylink.m.xml: $(LLCMSSMCPV_LIB)
$(DIR)/test_HSSUSY_uncertainty.m.xml: $(LLHSSUSY_LIB)
$(DIR)/test_MSSMEFTHiggs_librarylink.sh.xml: $(LLMSSMEFTHiggs_LIB)
$(DIR)/test_MSSMEFTHiggs_uncertainty.m.xml: $(LLMSSMEFTHiggs_LIB)
$(DIR)/test_multiple_librarylinks.m.xml: $(LLSM_LIB) $(LLSMEFTHiggs_LIB)
$(DIR)/test_NUHMSSMNoFVHimalaya_uncertainty.m.xml: $(LLNUHMSSMNoFVHimalaya_LIB)
$(DIR)/test_SM_librarylink_errors.m.xml: $(LLSM_LIB)
$(DIR)/test_SM_librarylink_higgs_constraints.m.xml: $(LLSM_LIB)
$(DIR)/test_SM_librarylink_invalid_paths.m.xml: $(LLSM_LIB)
$(DIR)/test_SM_librarylink_missing_pole_masses.m.xml: $(LLSM_LIB)
$(DIR)/test_SM_librarylink_no_convergence.m.xml: $(LLSM_LIB)
$(DIR)/test_SM_observable_problems.m.xml: $(LLSM_LIB)
endif

$(DIR)/test_CMSSM_NMSSM_linking.x: $(LIBCMSSM) $(LIBNMSSM)

ifeq ($(ENABLE_LOOPTOOLS),yes)
ifneq ($(OPERATING_SYSTEM),Darwin)
$(DIR)/test_pv_fflite.x: $(DIR)/test_pv_crosschecks.cpp src/logger.cpp $(DIR)/pv.cpp $(LIBFFLITE)
		@$(MSG)
		$(Q)$(CXX) $(CXXFLAGS) $(CPPFLAGS) -o $@ $(call abspathx,$^) $(BOOSTTESTLIBS) $(THREADLIBS) $(FLIBS)

$(DIR)/test_pv_looptools.x: $(DIR)/test_pv_crosschecks.cpp $(LIBPV) | $(filter-out -%,$(LOOPFUNCLIBS))
		@$(MSG)
		$(Q)$(CXX) $(CXXFLAGS) $(CPPFLAGS) -o $@ $(call abspathx,$^) $(LOOPFUNCLIBS) $(THREADLIBS) $(BOOSTTESTLIBS) $(FLIBS)

$(DIR)/test_pv_softsusy.x: $(DIR)/test_pv_crosschecks.cpp src/numerics.o src/divided_difference.o $(LIBPV) | $(filter-out -%,$(LOOPFUNCLIBS))
		@$(MSG)
		$(Q)$(CXX) $(CXXFLAGS) $(CPPFLAGS) -o $@ $(call abspathx,$^) $(LOOPFUNCLIBS) $(BOOSTTESTLIBS) $(GSLLIBS) $(FLIBS)
endif
endif

$(DIR)/test_CMSSMNoFV_benchmark.x.xml: $(EXECMSSMNoFV_EXE) $(RUN_SOFTPOINT_EXE)

$(DIR)/test_compare_ewsb_solvers.x: \
	$(LIBCMSSMGSLHybrid) $(LIBCMSSMGSLHybridS) $(LIBCMSSMGSLBroyden) \
	$(LIBCMSSMGSLNewton) $(LIBCMSSMFPIRelative) $(LIBCMSSMFPIAbsolute) \
	$(LIBCMSSMFPITadpole)

$(DIR)/test_loopfunctions.x: $(LIBCMSSM)

$(DIR)/test_sfermions.x: $(LIBCMSSM)

$(DIR)/test_looplibrary_softsusy.cpp: $(DIR)/test_looplibrary.cpp.in
	@cp $< $@
$(DIR)/test_looplibrary_softsusy.x: CPPFLAGS += -DLIBRARY_TYPE=0

ifeq ($(ENABLE_COLLIER), yes)
$(DIR)/test_looplibrary_collier.cpp: $(DIR)/test_looplibrary.cpp.in
	@cp $< $@
$(DIR)/test_looplibrary_collier.x: CPPFLAGS += -DLIBRARY_TYPE=1
endif

ifeq ($(ENABLE_LOOPTOOLS), yes)
$(DIR)/test_looplibrary_looptools.cpp: $(DIR)/test_looplibrary.cpp.in
	@cp $< $@
$(DIR)/test_looplibrary_looptools.x: CPPFLAGS += -DLIBRARY_TYPE=2
endif

$(DIR)/test_%_uv_finiteness.cpp: $(DIR)/test_uv_finiteness.cpp.in
	@sed 's/@ModelName@/$*/g' $< > $@

$(foreach M,$(UV_FINITENESS_MODELS),$(eval $(DIR)/test_$(M)_uv_finiteness.x: $$(LIB$(M))))

ifeq ($(ENABLE_FFLITE), yes)
$(DIR)/test_looplibrary_fflite.cpp: $(DIR)/test_looplibrary.cpp.in
	@cp $< $@
$(DIR)/test_looplibrary_fflite.x: CPPFLAGS += -DLIBRARY_TYPE=3
endif

# Creates a test source file $@ from the Mathematica script $<.  The
# output of Mathematica (SARAH, FlexibleSUSY, ...) goes to a log file
# and is printed only if $@ isn't created, so that a successful step
# prints only its "Building" line, as the others.  With make -j, several test
# sources are created at once; $(RUN_MATHEMATICA) waits for a free
# licence.
TEST_META_SRC_LOG = $(@:.cpp=.meta.log)
CREATE_TEST_META_SRC = \
	rm -f $@; \
	$(RUN_MATHEMATICA) --log=$(TEST_META_SRC_LOG) "$(MATH)" "$<"; \
	if [ ! -f $@ ]; then \
		cat $(TEST_META_SRC_LOG); \
		echo "Error: $< didn't create $@ (output in $(TEST_META_SRC_LOG))"; \
		exit 1; \
	fi

ifeq ($(WITH_SM),yes)

$(DIR)/test_SM_cxxdiagrams.o $(DIR)/test_SM_cxxdiagrams.d: CPPFLAGS += -Itest/SOFTSUSY $(MODtest_INC) $(BOOSTFLAGS) $(EIGENFLAGS)
$(DIR)/test_SM_cxxdiagrams.x: $(LIBSM) $(LIBSOFTSUSY) $(MODtest_LIB) $(LIBTEST) $(LIBFLEXI) $(filter-out -%,$(LOOPFUNCLIBS))
$(DIR)/test_SM_cxxdiagrams.cpp : $(DIR)/test_SM_cxxdiagrams.meta $(DIR)/test_SM_cxxdiagrams.cpp.in $(META_SRC) $(METACODE_STAMP_SM)
	@$(MSG_GENERATE)
	@$(CREATE_TEST_META_SRC)

endif

ifeq ($(ENABLE_FEYNARTS) $(ENABLE_FORMCALC),yes yes)

ifeq ($(WITH_MRSSM2),yes)
ifeq ($(ENABLE_COLLIER),yes)

$(DIR)/test_MRSSM2_l_to_l_conversion.o $(DIR)/test_MRSSM2_l_to_l_conversion.d: CPPFLAGS += $(MODtest_INC) $(BOOSTFLAGS) $(EIGENFLAGS)
$(DIR)/test_MRSSM2_l_to_l_conversion.x: $(LIBMRSSM2) $(LIBSOFTSUSY) $(MODtest_LIB) $(LIBTEST) $(LIBFLEXI) $(filter-out -%,$(LOOPFUNCLIBS)) $(FUTILIBS)
$(DIR)/test_MRSSM2_l_to_l_conversion.cpp : $(DIR)/test_MRSSM2_l_to_l_conversion.meta $(DIR)/FFMassiveVFormFactors.meta $(DIR)/test_MRSSM2_FFMassiveV_form_factors.hpp.in $(DIR)/test_MRSSM2_l_to_l_conversion.cpp.in $(META_SRC) $(METACODE_STAMP_MRSSM2)
	@$(MSG_GENERATE)
	@$(CREATE_TEST_META_SRC)

endif
endif

ifeq ($(WITH_SM),yes)

$(DIR)/test_SM_npointfunctions.o $(DIR)/test_SM_npointfunctions.d: CPPFLAGS += $(MODtest_INC) $(BOOSTFLAGS) $(EIGENFLAGS)
$(DIR)/test_SM_npointfunctions.x: $(LIBSM) $(LIBSOFTSUSY) $(MODtest_LIB) $(LIBTEST) $(LIBFLEXI) $(filter-out -%,$(LOOPFUNCLIBS))
$(DIR)/test_SM_npointfunctions.cpp : $(DIR)/test_SM_npointfunctions.meta $(DIR)/test_SM_npointfunctions.cpp.in $(META_SRC) $(METACODE_STAMP_SM)
	@$(MSG_GENERATE)
	@$(CREATE_TEST_META_SRC)

$(DIR)/test_SM_matching_selfenergy_Fd.o $(DIR)/test_SM_matching_selfenergy_Fd.d: CPPFLAGS += $(MODtest_INC) $(BOOSTFLAGS) $(EIGENFLAGS)
$(DIR)/test_SM_matching_selfenergy_Fd.x: $(LIBSM) $(LIBSOFTSUSY) $(MODtest_LIB) $(LIBTEST) $(LIBFLEXI) $(filter-out -%,$(LOOPFUNCLIBS))
$(DIR)/test_SM_matching_selfenergy_Fd.cpp : $(DIR)/test_SM_matching_selfenergy_Fd.meta $(DIR)/test_SM_matching_selfenergy_Fd.cpp.in $(META_SRC) $(METACODE_STAMP_SM)
	@$(MSG_GENERATE)
	@$(CREATE_TEST_META_SRC)

endif
ifeq ($(WITH_MSSM),yes)

$(DIR)/test_MSSM_npointfunctions.o $(DIR)/test_MSSM_npointfunctions.d: CPPFLAGS += $(MODtest_INC) $(BOOSTFLAGS) $(EIGENFLAGS)
$(DIR)/test_MSSM_npointfunctions.x: $(LIBMSSM) $(LIBSOFTSUSY) $(MODtest_LIB) $(LIBTEST) $(LIBFLEXI) $(filter-out -%,$(LOOPFUNCLIBS))
$(DIR)/test_MSSM_npointfunctions.cpp : $(DIR)/test_MSSM_npointfunctions.meta $(DIR)/test_MSSM_npointfunctions.cpp.in $(META_SRC) $(METACODE_STAMP_MSSM)
	@$(MSG_GENERATE)
	@$(CREATE_TEST_META_SRC)

$(DIR)/test_MSSM_matching_selfenergy_Fd.o $(DIR)/test_MSSM_matching_selfenergy_Fd.d: CPPFLAGS += $(MODtest_INC) $(BOOSTFLAGS) $(EIGENFLAGS)
$(DIR)/test_MSSM_matching_selfenergy_Fd.x: $(LIBMSSM) $(LIBSOFTSUSY) $(MODtest_LIB) $(LIBTEST) $(LIBFLEXI) $(filter-out -%,$(LOOPFUNCLIBS))

$(DIR)/test_MSSM_lfv_decoupling.x: $(LIBMSSM)
$(DIR)/test_MSSM_lfv_reference.x: $(LIBMSSM)
$(DIR)/test_MSSM_matching_selfenergy_Fd.cpp : $(DIR)/test_MSSM_matching_selfenergy_Fd.meta $(DIR)/test_MSSM_matching_selfenergy_Fd.cpp.in $(META_SRC) $(METACODE_STAMP_MSSM)
	@$(MSG_GENERATE)
	@$(CREATE_TEST_META_SRC)

endif
endif

$(DIR)/test_MSSM_FlexibleDecay.x: $(LIBMSSM)

$(DIR)/test_MSSM_beta_function_benchmark.x: $(LIBMSSM)

$(DIR)/test_MSSM_cxx_qft_fields.x: $(LIBMSSM)

$(DIR)/test_MSSM_gluon_self_energy.x: $(LIBMSSM)

$(DIR)/test_MSSM_self_energy_matrices.x: $(LIBMSSM)

$(DIR)/test_MSSM_FlexibleDecay_ward.x: $(LIBMSSM)
$(DIR)/test_BLSMVectorDecays_FlexibleDecay.x: $(LIBBLSMVectorDecays)
$(DIR)/test_LRLR_gauge_couplings.x: $(LIBLRLR)
$(DIR)/test_LRLR_FlexibleDecay.x: $(LIBLRLR)

$(DIR)/test_MSSMCPV_FlexibleDecay.x: $(LIBMSSMCPV)

$(DIR)/test_MSSMCPV_gluino_phase.x: $(LIBMSSMCPV)

$(DIR)/test_MSSMCPV_amm_complex.x: $(LIBMSSMCPV)

$(DIR)/test_MSSMCPV_rephasing_invariance.x: $(LIBMSSMCPV)

$(DIR)/test_MSSMCPVEFTHiggs_rephasing_invariance.x: $(LIBMSSMCPVEFTHiggs)

$(DIR)/test_MSSMCPV_unitarity.x: $(LIBMSSMCPV)

$(DIR)/test_MSSMCPV_rephasing_observables.x: $(LIBMSSMCPV)

$(DIR)/test_MSSMCPV_mu_e_conversion.x: $(LIBMSSMCPV)

$(DIR)/test_CMSSM_database.x: $(LIBCMSSM)

$(DIR)/test_CMSSM_gluino.sh: $(RUN_SOFTPOINT_EXE)

$(DIR)/test_MRSSM2_FlexibleDecay.x: $(LIBMRSSM2)

$(DIR)/test_GrimusNeufeld_Fv_masses.x: $(LIBGrimusNeufeld)

$(DIR)/test_GrimusNeufeld_ewsb.x: $(LIBGrimusNeufeld)

$(DIR)/test_GrimusNeufeld_slha_mixing_blocks.x: $(LIBGrimusNeufeld)

$(DIR)/test_UMSSM_pmns.x: $(LIBUMSSM)

$(DIR)/test_UMSSM_slha_gauge_blocks.x: $(LIBUMSSM)

$(DIR)/test_GrimusNeufeldLFV_seesaw.x: $(LIBGrimusNeufeldLFV)
$(DIR)/test_S3LFV_lfv.x: $(LIBS3LFV)
$(DIR)/test_S3_delta_vb.x: $(LIBS3)
$(DIR)/test_ScalarLeptoquarksLFV_lfv.x: $(LIBScalarLeptoquarksLFV)
$(DIR)/test_InertLFV_br_l_to_3l_tree.x: $(LIBInertLFV)

$(DIR)/test_MRSSM2_normalized_effc.x: $(LIBMRSSM2)

$(DIR)/test_MRSSM2_amm.x: $(LIBMRSSM2)

$(DIR)/test_MRSSM2_gluon_self_energy.x: $(LIBMRSSM2)

$(DIR)/test_CMSSM_mass_eigenstates_decoupling_scheme.x: $(LIBCMSSM)

$(DIR)/test_MRSSM2_mw_calculation.x: $(LIBMRSSM2)

$(DIR)/test_MRSSM2_l_to_lgamma.x: $(LIBMRSSM2)

$(DIR)/test_MRSSM2CKM_b_to_s_gamma.x: $(LIBMRSSM2CKM)

$(DIR)/test_CMSSMCKM_b_to_s_gamma_internal_spectrum.x: $(LIBCMSSMCKM)

$(DIR)/test_CMSSMCKM_real_charged_Higgs_mixing.x: $(LIBCMSSMCKM)

$(DIR)/test_CMSSMCKM_super_ckm_input.x: $(LIBCMSSMCKM)

$(DIR)/test_CMSSM_model.x: $(LIBCMSSM)

$(DIR)/test_CMSSMGSLBroyden_ewsb_failure.x: $(LIBCMSSMGSLBroyden)

$(DIR)/test_CMSSM_symmetric_beta.x: $(LIBCMSSM)

$(DIR)/test_CMSSM_info.x: $(LIBCMSSM)

$(DIR)/test_CMSSM_ewsb_fallback.x: $(LIBCMSSM)

$(DIR)/test_CMSSM_two_loop_spectrum.x: $(LIBCMSSM)

$(DIR)/test_CMSSM_mw_calculation.x: $(LIBCMSSM)

$(DIR)/test_CMSSM_beta_function_benchmark.x: $(LIBCMSSM)

$(DIR)/test_CMSSM_initial_guesser.x: $(LIBCMSSM)

$(DIR)/test_CMSSM_higgs_iteration.x: $(LIBCMSSM)

$(DIR)/test_CMSSM_high_scale_constraint.x: $(LIBCMSSM)

$(DIR)/test_CMSSM_low_scale_constraint.x: $(LIBCMSSM)

$(DIR)/test_CMSSM_susy_scale_constraint.x: $(LIBCMSSM)

$(DIR)/test_CMSSM_slha_output.x.xml: $(EXAMPLES_EXE) $(DIR)/test_CMSSM_slha_output.in.spc $(RUN_SOFTPOINT_EXE)
$(DIR)/test_CMSSM_slha_output.x: $(LIBCMSSM)

$(DIR)/test_CMSSM_slha_input.x: $(LIBCMSSM)

$(DIR)/test_CMSSM_slha.x: $(LIBCMSSM)

$(DIR)/test_CMSSM_spectrum.x: $(LIBCMSSM)

$(DIR)/test_CMSSMCKM_beta_covariance.x \
$(DIR)/test_CMSSMCKM_high_scale_constraint.x \
$(DIR)/test_CMSSMCKM_low_scale_constraint.x \
$(DIR)/test_CMSSMCKM_tree_level_spectrum.x: \
	 $(LIBCMSSMCKM)

$(DIR)/test_CMSSMCKM_spectrum.sh: $(RUN_SOFTPOINT_EXE)

$(DIR)/test_CMSSM_weinberg_angle.x: $(LIBCMSSM)

$(DIR)/test_CMSSM_weinberg_angle_meta.x: $(LIBCMSSM)

$(DIR)/test_CMSSMMassWInput_spectrum.x: $(LIBCMSSMMassWInput)

$(DIR)/test_CMSSMLowPrecision.x: $(LIBCMSSMLowPrecision)

$(DIR)/test_CMSSMCPV_ewsb.x: $(LIBCMSSMCPV)

$(DIR)/test_CMSSMCPV_edm.x: $(LIBCMSSMCPV)

$(DIR)/test_CMSSMCPV_hermitian_beta.x: $(LIBCMSSMCPV)

$(DIR)/test_CMSSMCPV_mw_calculation.x: $(LIBCMSSM) $(LIBCMSSMCPV)

$(DIR)/test_CMSSMCPV_tree_level_spectrum.x: $(LIBCMSSM) $(LIBCMSSMCPV)

$(DIR)/test_NMSSMEFTHiggs.x: $(LIBNMSSMEFTHiggs)

$(DIR)/test_NMSSMEFTHiggs_NUHNMSSMHimalaya_HSSUSY.x: $(LIBHSSUSY) $(LIBNMSSMEFTHiggs) $(LIBNUHNMSSMHimalaya)

$(DIR)/test_NUHMSSMNoFVHimalaya.x: $(LIBNUHMSSMNoFVHimalaya)

$(DIR)/test_SplitMSSM_gluino_threshold.x: $(LIBSplitMSSM)

$(DIR)/test_NUHMSSMNoFVHimalayaEFTHiggs.x: $(LIBNUHMSSMNoFVHimalayaEFTHiggs)

$(DIR)/test_NUHMSSMNoFVHimalaya_NUHNMSSMHimalaya.x: $(LIBNUHMSSMNoFVHimalaya) $(LIBNUHNMSSMHimalaya)

$(DIR)/test_NUHNMSSMHimalaya.x: $(LIBNUHNMSSMHimalaya)

$(DIR)/test_MSSMEFTHiggs_lambda_threshold_correction.x: $(LIBMSSMEFTHiggs)

$(DIR)/test_SMEFTHiggsTopDown.x: $(LIBSM) $(LIBSMEFTHiggsTopDown)

$(DIR)/test_NMSSMCPV_ewsb.x: $(LIBNMSSMCPV)

$(DIR)/test_NMSSMCPV_tree_level_spectrum.x: $(LIBNMSSM) $(LIBNMSSMCPV)

$(DIR)/test_NMSSM_beta_functions.x: $(LIBNMSSM)

$(DIR)/test_NMSSM_ewsb.x: $(LIBNMSSM)

$(DIR)/test_NMSSM_high_scale_constraint.x: $(LIBNMSSM)

$(DIR)/test_NMSSM_initial_guesser.x: $(LIBNMSSM)

$(DIR)/test_NMSSM_low_scale_constraint.x: $(LIBNMSSM)

$(DIR)/test_NMSSM_one_loop_spectrum.x: $(LIBNMSSM)

$(DIR)/test_NMSSM_self_energies.x: $(LIBNMSSM)

$(DIR)/test_NMSSM_spectrum.x: $(LIBNMSSM)

$(DIR)/test_NMSSM_susy_scale_constraint.x: $(LIBNMSSM)

$(DIR)/test_NMSSM_tree_level_spectrum.x: $(LIBNMSSM)

$(DIR)/test_NMSSM_benchmark.x.xml: $(EXENMSSM_EXE) $(RUN_SOFTPOINT_EXE)

$(DIR)/test_NMSSM_slha_output.x.xml: $(EXAMPLES_EXE) $(DIR)/test_NMSSM_slha_output.in.spc $(RUN_SOFTPOINT_EXE)
$(DIR)/test_NMSSM_slha_output.x: $(LIBNMSSM)

$(DIR)/test_SMSSM_beta_functions.x: $(LIBSMSSM)

$(DIR)/test_SMSSM_ewsb.x: $(LIBSMSSM)

$(DIR)/test_SMSSM_one_loop_spectrum.x: $(LIBSMSSM)

$(DIR)/test_SMSSM_tree_level_spectrum.x: $(LIBSMSSM)

$(DIR)/test_SSMMhInput_spectrum.x: $(LIBSSMMhInput)

$(DIR)/test_NUTNMSSM_spectrum.x: $(LIBNUTNMSSM)

$(DIR)/test_CMSSMNoFV_beta_functions.x: $(LIBCMSSM) $(LIBCMSSMNoFV)

$(DIR)/test_CMSSMNoFV_tree_level_spectrum.x: $(LIBCMSSM) $(LIBCMSSMNoFV)

$(DIR)/test_CMSSMNoFV_two_loop_spectrum.x: $(LIBCMSSMNoFV)

$(DIR)/test_CMSSMNoFV_low_scale_constraint.x: $(LIBCMSSM) $(LIBCMSSMNoFV)

$(DIR)/test_SM_beta_functions.x: $(LIBSM)

$(DIR)/test_SM_amm.x: $(LIBSM)

$(DIR)/test_SM_higgs_loop_corrections.x: $(LIBSM)

$(DIR)/test_SM_low_scale_constraint.x: $(LIBSM)

$(DIR)/test_SMnoGUT_initial_guesser.x: $(LIBSMnoGUT)

$(DIR)/test_SMNoFV_top_pole_mass.x: $(LIBSM) $(LIBSMNoFV)

$(DIR)/test_SM_mass_eigenstates_interface.x: $(LIBSM)

$(DIR)/test_SM_mass_eigenstates_decoupling_scheme.x: $(LIBSM)

$(DIR)/test_SM_tree_level_spectrum.x: $(LIBSM)

$(DIR)/test_SM_FlexibleDecay.x: $(LIBSM)

$(DIR)/test_SM_one_loop_spectrum.x: $(LIBSM)

$(DIR)/test_SM_no_convergence_output.x: $(LIBSM)

$(DIR)/test_SM_observable_problems.x: $(LIBSM)

$(DIR)/test_SM_three_loop_spectrum.x: $(LIBSM)

$(DIR)/test_SM_two_loop_spectrum.x: $(LIBSM)

$(DIR)/test_SM_mw_calculation.x: $(LIBSM)

$(DIR)/test_SM_yukawa_convention.x: $(LIBSM)

$(DIR)/test_SM_cxxvertices.x: $(LIBSM)

$(DIR)/test_SM_weinberg_angle.x: $(LIBSM)

$(DIR)/test_SM_unitarity.x: $(LIBSM)

$(DIR)/test_SM_weinberg_angle_meta.x: $(LIBSM)

$(DIR)/test_CMSSMNoFV_weinberg_angle_meta.x: $(LIBCMSSM) $(LIBCMSSMNoFV)

$(DIR)/test_SMHighPrecision_two_loop_spectrum.x: $(LIBSMHighPrecision)

$(DIR)/test_SMRealCKM_ckm.x: $(LIBSMRealCKM)

$(DIR)/test_SMSU3_low_scale_constraint.x: $(LIBSMSU3)

$(DIR)/test_NSM_low_scale_constraint.x: $(LIBNSM)

$(DIR)/test_InertMSSM_inert_charginos.x: $(LIBInertMSSM)

$(DIR)/test_VCMSSM_ewsb.x: $(LIBVCMSSM) $(LIBCMSSM)

$(DIR)/test_CMSSM_unitarity.x: $(LIBCMSSM)

$(DIR)/test_CMSSMSemiAnalytic_ewsb.x: $(LIBCMSSMSemiAnalytic)

$(DIR)/test_CMSSMSemiAnalytic_consistent_solutions.x: $(LIBCMSSMSemiAnalytic) $(LIBCMSSM)

$(DIR)/test_CMSSMSemiAnalytic_ewsb_solution.x: $(LIBCMSSMSemiAnalytic) $(LIBCMSSM)

$(DIR)/test_CMSSMSemiAnalytic_precision_goal.x: $(LIBCMSSMSemiAnalytic)

$(DIR)/test_CMSSMSemiAnalytic_semi_analytic_solutions.x: $(LIBCMSSMSemiAnalytic)

$(DIR)/test_CMSSMSemiAnalyticTemporary_boundary_values.x: $(LIBCMSSMSemiAnalyticTemporary)

$(DIR)/test_CMSSMCPVSemiAnalytic_ewsb.x: $(LIBCMSSMCPVSemiAnalytic)

$(DIR)/test_CMSSMCPVSemiAnalytic_semi_analytic_solutions.x: $(LIBCMSSMCPVSemiAnalytic)

$(DIR)/test_CNMSSM_ewsb.x: $(LIBCNMSSM)

$(DIR)/test_CNMSSM_semi_analytic_solutions.x: $(LIBCNMSSM)

$(DIR)/test_CNMSSM_sign_vS.x: $(LIBCNMSSM)

$(DIR)/test_CNMSSM_consistent_solutions.x: $(LIBCNMSSM) $(LIBNMSSM)

$(DIR)/test_CE6SSM_ewsb.x: $(LIBCE6SSM)

$(DIR)/test_CE6SSM_amm.x: $(LIBCE6SSM)

$(DIR)/test_CE6SSM_semi_analytic_solutions.x: $(LIBCE6SSM)

$(DIR)/test_CE6SSM_consistent_solutions.x: $(LIBCE6SSM) $(LIBE6SSM)

$(DIR)/test_lowNMSSM_spectrum.sh: $(RUN_SOFTPOINT_EXE)

$(DIR)/test_lowNMSSM_2loop_singlet_sign.x: $(LIBlowNMSSM)

$(DIR)/test_lowNUHMSSMSemiAnalytic_ewsb.x: $(LIBlowNUHMSSMSemiAnalytic)

$(DIR)/test_lowNUHMSSMSemiAnalytic_semi_analytic_solutions.x: $(LIBlowNUHMSSMSemiAnalytic)

$(DIR)/test_lowNUHMSSMSemiAnalytic_consistent_solutions.x: $(LIBlowNUHMSSMSemiAnalytic) $(LIBlowNUHMSSM)

$(DIR)/test_munuSSM_amm.x: $(LIBmunuSSM)

$(DIR)/test_munuSSM_slha_yukawa.x: $(LIBmunuSSM)

$(DIR)/test_munuSSM_mz.x: $(LIBmunuSSM) $(LIBmunuSSMSemiAnalytic)

$(DIR)/test_munuSSMSemiAnalytic_ewsb.x: $(LIBmunuSSMSemiAnalytic)

$(DIR)/test_munuSSMSemiAnalytic_semi_analytic_solutions.x: $(LIBmunuSSMSemiAnalytic)

$(DIR)/test_SMSemiAnalytic_ewsb.x: $(LIBSMSemiAnalytic)

$(DIR)/test_SMSemiAnalytic_semi_analytic_solutions.x: $(LIBSMSemiAnalytic)

$(DIR)/test_SMSemiAnalytic_consistent_solutions.x: $(LIBSMSemiAnalytic) $(LIBSM)

$(DIR)/test_SSMSemiAnalytic_ewsb.x: $(LIBSSMSemiAnalytic)

$(DIR)/test_SSMSemiAnalytic_semi_analytic_solutions.x: $(LIBSSMSemiAnalytic)

$(DIR)/test_SSMSemiAnalytic_consistent_solutions.x: $(LIBSSMSemiAnalytic) $(LIBSSM)

$(DIR)/test_THDMII_FlexibleDecay.x: $(LIBTHDMII)

$(DIR)/test_THDMII_unitarity.x: $(LIBTHDMII)

$(DIR)/test_THDMIIVEVOutput_ewsb.x: $(LIBTHDMIIVEVOutput)

$(DIR)/test_THDMIIEWSBAtMZSemiAnalytic_ewsb.x: $(LIBTHDMIIEWSBAtMZSemiAnalytic)

$(DIR)/test_THDMIIEWSBAtMZSemiAnalytic_semi_analytic_solutions.x: $(LIBTHDMIIEWSBAtMZSemiAnalytic)

$(DIR)/test_THDMIIEWSBAtMZSemiAnalytic_consistent_solutions.x: $(LIBTHDMIIEWSBAtMZSemiAnalytic) $(LIBTHDMII)

# test rule for files which depend on pv #######################################
ifneq ($(OPERATING_SYSTEM),Darwin)
# test_pv_crosschecks.cpp is built only as test_pv_{fflite,looptools,softsusy}.x
# (see test_pv_crosschecks.sh), with their own rules.
PV_DEP_EXE := \
		$(DIR)/test_pv.x

PV_DEP_OBJ := $(patsubst %.x, %.o, $(PV_DEP_EXE))

PV_DEP_DEP := $(patsubst %.x, %.d, $(PV_DEP_EXE))

$(PV_DEP_EXE): %.x: %.o $(LIBPV)
		@$(MSG)
		$(Q)$(CXX) -o $@ $(call abspathx,$^) \
		$(filter -%,$(LOOPFUNCLIBS)) $(BOOSTTESTLIBS) $(THREADLIBS) $(GSLLIBS) $(FLIBS) $(LIBPV)

$(PV_DEP_OBJ) $(PV_DEP_DEP): CPPFLAGS += $(BOOSTFLAGS) $(EIGENFLAGS)

endif
################################################################################

# adding libraries to the end of the list of dependencies
$(TEST_EXE): $(LIBSOFTSUSY) $(MODtest_LIB) $(LIBTEST) $(LIBFLEXI) $(filter-out -%,$(LOOPFUNCLIBS)) $(FUTILIBS) $(LIBPV)

# general test rule
$(DIR)/test_%.x: $(DIR)/test_%.o
		@$(MSG)
		$(Q)$(CXX) -o $@ $(call abspathx,$^) \
		$(filter -%,$(LOOPFUNCLIBS)) $(GM2CALCLIBS) $(HIMALAYALIBS) $(BOOSTTESTLIBS) $(THREADLIBS) $(GSLLIBS) $(SQLITELIBS) $(TSILLIBS) $(FLIBS) $(HIGGSTOOLSLIBS) $(PYTHONLIBS)

# add boost and eigen flags for the test object files and dependencies
$(TEST_OBJ) $(TEST_DEP): CPPFLAGS += -Itest/SOFTSUSY $(MODtest_INC) $(BOOSTFLAGS) $(EIGENFLAGS) $(GSLFLAGS) $(TSILFLAGS)

ifeq ($(ENABLE_SHARED_LIBS),yes)
$(LIBTEST): $(LIBTEST_OBJ)
		@$(MSG)
		$(Q)rm -f $@
		$(Q)$(MODULE_MAKE_LIB_CMD) $@ $^ $(GSLLIBS)
else
$(LIBTEST): $(LIBTEST_OBJ)
		@$(MSG)
		$(Q)rm -f $@
		$(Q)$(MODULE_MAKE_LIB_CMD) $@ $^
endif

ALLDEP += $(LIBTEST_DEP) $(LIBPV_DEP) $(TEST_DEP)
ALLLIB += $(LIBTEST) $(LIBPV)
ALLTST += $(TEST_EXE) $(PV_DEP_EXE)
ALLMODDEP += $(MODtest_DEP)
