# Notes for Claude: physics conventions of the generated code

Read together with the root `CLAUDE.md`. These notes cover the C++ templates and the parts of `src/`
they use (pole masses, EWSB, SLHA conversion, RG running, observables).

## Pole masses and tadpoles

- **Tadpoles enter only through EWSB:** the VEVs vd, vu are fixed and are the minimum of the
  loop-corrected potential, so no tadpole diagrams are added to self-energies. The loop tadpoles
  enter through the `EWSBOutputParameters` (soft Higgs masses, or μ, κ, vS, ... depending on the
  model), solved at `FlexibleSUSY[5]` loops.
- **Which parameters go where:** `get_mass_matrix_X()` in the pole-mass equation uses the
  loop-level EWSB solution. Masses and mixings inside the loops come from
  `calculate_DRbar_masses()`, which re-solves the EWSB at tree level and restores the
  loop-level values afterwards. W, Z, gluino and top start from those stored running masses.
  This is consistent at one loop; other choices differ at two loops.
- **QCD corrections to the top pole mass (`calculate_MFu_pole()`, `meta/LoopMasses.m`):** the 1-loop
  gluon (with `UseMSSMYukawa2Loop` also gluino) self-energy of the top is replaced by the analytic
  1- to 4-loop (S)QCD corrections `qcd_1l` ... `qcd_4l`. In a 3x3 up-quark mass matrix this is done in
  the tree-level mass eigenstate basis (`fermion_mass_eigenstate_part`, `src/mixings.hpp`), because with
  flavour mixing in Yu (CKM models: CMSSMCKM, MRSSM2CKM, S3) the top isn't element (2,2) of the
  interaction basis. The other elements keep the full 1-loop self-energy, so at 1 loop the result equals
  the full 1-loop self-energy (checked in CMSSMCKM).
- **Small VEVs:** if an EWSB output multiplies a small VEV (e.g. the singlet and triplet of the
  MRSSM, vS, vT ~ 1 GeV), the tadpoles enter as t/v and the two-loop differences between codes
  that solve for different parameters (SPheno: mS2, mT2; FS: vS, vT) can be large. Compare at
  the same Lagrangian parameters.
- **Parameters re-solved for the masses in the loops:** `calculate_DRbar_masses()` (and the
  decoupling-scheme model of the decays) re-solves the tree-level EWSB for `FSSolveEWSBTreeLevelFor`,
  by default the soft Higgs masses that appear in exactly one EWSB equation, not for the
  `EWSBOutputParameters`. If such a mass multiplies a small or negative VEV (ms2 with vS in the
  SMSSM/GNMSSM), the masses in the loops differ from the loop-level vacuum by t/v: the result then
  depends on the frame of the singlet shift S -> S + delta (exact symmetry of models with linear
  singlet terms), and points with small |vS| or vS < 0 get spurious "running tachyon" flags. With a
  linear soft term, set `FSSolveEWSBTreeLevelFor = {mHd2, mHu2, L[L1]}`: L[L1] doesn't enter the
  mass matrices, so the loops then use the loop-level vacuum and the spectrum is frame independent.
  It isn't the automatic choice on purpose: where the loops stabilize a direction, the tree-level
  mass at the loop-level vacuum is tachyonic, which re-solving the soft mass hides (DiracGauginos'
  example point gets "running tachyon hh" with L[L1]). Details in `doc/tadpoles.rst` (once merged).
  With ms2 as EWSB output (NUTSMSSM), |vS| of a few GeV is ill-conditioned whatever is re-solved:
  ms2 enters the tadpole only as vS ms2, so the 1-loop EWSB conditions can have two genuine roots
  (at vS = 3 GeV: ms2 = -2.0e4 and +1.25e5), all solvers find the one nearer their start, and no
  problem is flagged. Not a solver bug: use a frame with larger |vS| or L[L1] as EWSB output.

## Conventions and pitfalls

- **Goldstones in a Higgs multiplet (`Ah`, `Hpm`, and `hh` in models with CP violation):** `calculate_DRbar_masses()` and
  the pole mass functions sort by mass, and only `reorder_DRbar_masses()` / `reorder_pole_masses()` move the Goldstones to
  the front. Generated code that skips Goldstones by index (`GetDimensionStartSkippingGoldstones`) needs the reordered
  masses. At tree level m_h < M_Z in the MSSM, so without it `hh(0)` is h and h is skipped (bug in the CPV models' M_W and
  weak mixing angle, fixed 2026-12). `FlexibleSUSY[22]` (`higgs_idx`) counts physical Higgs bosons: read their masses with
  `TreeMasses`CallSMLikeHiggsMassGetterFunction` (`get_MHiggs()`, `get_MHiggs_pole()`), which don't depend on the order.
  The FlexibleEFTHiggs matching still uses `Mhh(idx)` directly (no shipped EFT model has a Goldstone in `hh`).
- **Semi-analytic solver (`RGFlow<Semi_analytic>`):** the outer iteration (soft-parameters constraint) determines the
  coefficients of the semi-analytic solutions by RG running of trial points from the input to the output scale
  (`calculate_trial_data`, the largest cost: ~55 % in CE6SSM) and solves the EWSB for the boundary values; the inner
  two-scale loop runs the low, high and SUSY constraints. Since #1125 the SM-like Higgs mass for M_W/theta_W is
  calculated in the outer constraint when the EWSB is imposed at the SUSY scale. Since #1128 trial points of different
  datasets are merged where each dataset's basis row stays the same (`SemiAnalytic`GetSharedTrialInputs`); since #1130
  each dataset is an association with its basis. Don't use generic points with all boundary values non-zero: small
  coefficients (m0Sq) then come from differences of large ones (m12^2) and lose the RG precision, although the condition
  number of the basis matrix is fine.
- **SLHA conversion (`<M>_slha` class, `templates/model_slha.cpp.in`):** the Yukawas, trilinears
  and soft masses are rotated to the super-CKM basis with `ZDL_slha`, `ZDR_slha`, ... (fermions
  f_L -> vL f_L, f_R -> vR^* f_R, e.g. `md2_slha = ZDR^* md2 ZDR^T`; SARAH's right-handed sfermion
  block in the basis (SdL, SdR) is `md2` itself). Everything written next to them must use the same
  basis (sfermion mixings: z -> z diag(vL^dagger, vR^T), PR #802). To check an SLHA output, rebuild
  Z^dagger m^2 Z from the mixing and MASS blocks at tree-level pole masses (`FlexibleSUSY[4] = [5] = 0`)
  and compare it with the soft-mass blocks; mixing matrices must be unitary including their `IM` blocks.
  A Yukawa matrix that has no mixing matrices of its own dimension (`WriteOut`CanConvertYukawaToSLHA`: NoFV models, U1xMSSM3G,
  Ye of munuSSM) isn't rotated: `Y_slha` is then the full matrix in the interaction basis, not an array of singular values.
  Inputs in the super-CKM basis must be rotated with the same matrices: `SLHA[ZDL]` in a model file becomes
  a local copy of `model->get_ZDL_slha()` after `calculate_fermion_mixings_slha()` (SVD of the current Yukawas, then
  `to_pdg_convention`), which the constraint calls first (#940; `Constraint.m` replaces `SLHA[m]` by a symbol before the C++
  conversion, which would turn `Conj[SLHA[ZDR]]` into `Conj(SLHA)(ZDR)`). The plain `ZDL` in a constraint is the stored matrix of
  the last `calculate_DRbar_masses()`, i.e. of another scale (M_SUSY in a GUT-scale constraint) and with the phases of
  the diagonalization.
- **CKM matrix:** the built-in SM (`model_specific/SM/standard_model.cpp`) has a unit CKM matrix:
  `initialise_from_input(qedqcd)` puts the running masses on the diagonal of the Yukawa matrices and
  ignores the CKM matrix of `qedqcd`. The same holds for every model with `{Yu, Automatic}` (SM, MSSM,
  THDM, ...). Only models whose low-scale input uses it (`{Yu, Sqrt[2] MatMul[upQuarksDRbar, CKM]/vu}`:
  CMSSMCKM, MRSSM2, MRSSM2CKM, S3) have quark flavour mixing. Masses and the Higgs-mass matching don't
  depend on the CKM matrix (it doesn't change the singular values of the Yukawa matrices), but never take
  the CKM matrix of a BSM model from the built-in SM: use `qedqcd.get_complex_ckm()`, as the low-scale
  constraint does (the decays in the decoupling scheme don't yet: PR #776).
- **Quark phases of mass eigenstates:** the phases of the model's quark mass eigenstates come from
  the diagonalization and are arbitrary, so a flavour-changing amplitude (b -> s) can't be normalized
  with the CKM matrix of `qedqcd` (PDG convention): in CMSSMCKM V_tb V_ts^* from `ZUL ZDL^dagger` is
  +0.041, in MRSSM2CKM -0.041 (PDG: -0.042 + 0.0008 i). Rephase (PR 633 adds `ckm_rephasing_phase()`
  in `src/ckm.hpp`) or normalize with the model's CKM.
- **RG running and rounding noise:** the RK stepper (`src/rk.hpp`) controls the relative error of
  each parameter separately (yscal = |y| + |h dy/dx| + 1e-16). A parameter that is analytically zero
  but filled with rounding noise can't be integrated: it runs out of steps, reported as "RG
  integration failed (too many steps) ..., step size limited by <par>" (#786; before, "non-perturbative
  <par>"). Keep such parameters exactly zero rather than nearly zero: the beta functions of hermitian
  soft masses are made exactly hermitian for this reason (#785; before, most CP-violating points failed),
  and those of real soft masses exactly symmetric.
  Don't fix this with an absolute floor relative to the whole parameter vector: it mixes mass
  dimensions, so GUT- or seesaw-scale masses would ruin the precision of small couplings; a floor would
  have to be per parameter matrix.
- **FFV form factors (`templates/FFV_form_factors.cpp.in`, `src/ffv_loop_functions.cpp`):** analytic, at q² = 0 and
  leading order in the external masses (hep-ph/9510309), valid when the heaviest loop particle is much heavier than the
  external fermions, also with a massless scalar and a heavy fermion (#306, PR #845). A1 (coefficient of q² γ^μ, the
  photon penguins) is dF₁/dq² at q² = 0, which LoopTools/Collier can't give (derivatives of B functions only); A2 is the
  dipole. They don't apply with a light fermion and a massless boson (photon/gluon exchange) or for A1 from a massless
  charged scalar (IR divergent). The A1 and A2 formulas of all six diagram classes are also in `test/FFV_form_factors_analytic.m`
  (A2 also in Passarino-Veltman form), which `test/test_FFV_form_factors_analytic.m` checks against Package-X diagrams
  stored in `test/FFV_form_factors_PackageX.m` (regenerated by `test/make_FFV_form_factors_PackageX.m`), including the
  relative normalization of A1 and A2 in each class; change the template and that file together.
- **Chirality-flip terms of the FFV form factors:** the loop functions were derived with Package-X (#216); the PV forms are
  in `test/FFV_form_factors_analytic.m`, with denominators {k, m0}, {k+p1, m1}, {k+p2, m2} (p1 incoming, p2
  outgoing fermion). With this routing the fermion of the W-W diagram (`FFV_VVF`) carries -k, so its numerator is
  (-kslash + mF); writing (+kslash + mF) gave the wrong sign of the m_F-enhanced term (bug fixed in #1063). Matching the
  overall sign to the SM W loop can't catch such an error: the W couples to left-handed fermions only, so the flip term
  vanishes there. The flip terms need a model where the loop fermion couples with both chiralities (vector-like
  leptons, neutralino-neutrino mixing as in munuSSM, W_R) and a reference: Lavoura's general formulas
  (hep-ph/0302221), SARAH's SPheno per diagram, or FeynArts.
- **Sign of the photon coupling:** in the generated models the electron's photon vertex is +e
  (`unit_charge(context) > 0`, i.e. D = ∂ + i Q e A), while many papers use D = ∂ - i Q e A
  (e.g. Kitano et al. for mu -> e conversion). Coefficients from photon exchange (∝ e²) don't depend
  on this, but dipole coefficients (form factor A2, C7) change sign under A -> -A. A formula from a
  paper that combines a dipole with something charged (the field of the nucleus in the overlap integral
  D, the leptons in l -> 3l) needs the sign of `unit_charge(context)`; forgetting it flipped the
  dipole-monopole interference in `LToLConversion` (factors up to 270 in the rate). Cross-check such
  observables component by component (dipole, monopole, four-fermion) with SPheno's FlavorKit.
- **Sign of the gluon coupling and colour normalization of FFV form factors:** the quark-gluon vertex holds the
  coefficient of lambda^a, -g3/2, i.e. -g3 T^a, the same convention as the photon (-Q e): D = ∂ + i e Q A + i g3 T G,
  as in the b -> s gamma basis (O7, O8) of Misiak et al. and flavio. `ExtractColourFactor` turns `c Lam` into `2c`,
  so gluon form factors (`calculate_form_factors<F, F, VG>`) are coefficients of T^a: divide by g3 to get a
  chromo-dipole with g_s factored out (checked against the gluino CEDM, `NeutronEDM`). With
  `discard_SM_contributions = false` they are NaN, because diagrams with massless gluons in the loop divide by m_V
  (`x = Power2(mF/mV)`); pass `true`.
