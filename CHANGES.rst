FlexibleSUSY 2.9.1 [November, ?? 2026]
===================================

New features
------------

* The code generation checks formulas that are written by hand in the
  model file numerically against the model's tree-level mass matrices,
  and warns if they disagree: VEVs set from the Z mass (``MZDRbar``,
  ``MZMSbar``) in the boundary conditions, and ``EffectiveMu`` and
  ``EffectiveMASqr`` when the MSSM or NMSSM higher-order corrections
  that use them are switched on.  It also checks the conventions that
  the SM, MSSM and NMSSM higher-order corrections assume: the relation
  between the third-generation fermion masses, Yukawa couplings and VEVs
  (e.g. :math:`m_t = y_t v_u/\sqrt{2}`), and in the MSSM and NMSSM the
  mass matrices of the third-generation squarks and sleptons, which
  these corrections recompute with the MSSM formulas.  Before, a wrongly
  normalized formula (e.g. a factor :math:`\sqrt{2}` in a VEV, or the
  wrong sign of :math:`\mu`) silently gave a wrong electroweak scale or
  wrong Higgs mass corrections.

* The code generation warns when the tree-level Higgs potential of a model
  violates CP but the SARAH model treats the CP-even and CP-odd Higgs states
  separately, because its VEVs are real.  This happens, for example, when
  ``Lambda5`` and ``M12`` of a 2HDM are made complex (``RealParameters = {}``
  in the model file) with a SARAH model without a phase of a VEV field.  The
  tree-level Higgs masses and mixings then drop this CP violation.  The check
  counts the CP-violating phases that can't be removed by redefinitions of the
  fields, so it doesn't warn for phases that are only conventions, such as a
  complex :math:`B\mu` in the MSSM.  None of the shipped models is affected.

* ``BrLTo3L`` runs the dipole and four-lepton Wilson coefficients from
  the scale of the model down to the mass of the decaying lepton in the
  weak effective theory, with the one-loop QED and QCD anomalous
  dimensions (as in ``wilson`` and ``flavio``), the b and c quarks
  integrated out at their masses.  Before, the BR was calculated with
  the coefficients at the scale of the model.  The running lowers the
  BRs by about 10-25% where the dipole contributes much (the leading QED
  logarithm of the dipole and alpha at the lepton mass), e.g. BR(mu ->
  3e) by 20% at the MSSM point of ``test_MSSM_lfv_reference``, and
  changes them by a few percent where the four-lepton vector operators
  dominate.  In
  models with ``BrLTo3L``, ``BrLToLGamma`` runs its dipoles in the same
  way, together with the four-lepton coefficients that mix into them,
  instead of the leading-logarithmic QED factor (+0.4% at that point).
  The coefficients written to ``FWCOEF`` are still those at the scale
  of the model.  ``LToLConversion`` isn't run yet.  See
  ``doc/model_file.rst``.

* The loop libraries Collier and LoopTools can change the UV divergence
  :math:`\Delta_{\text{UV}}` at run time
  (``Loop_library::get().set_delta_uv(delta)``, which returns ``false`` for
  the softsusy library).  New tests use it to check that the observables of
  several models (MSSM, MSSMCPV, NMSSM, MRSSM2, DiracGauginos, S3,
  ScalarLeptoquarks, GrimusNeufeld) don't depend on
  :math:`\Delta_{\text{UV}}`.

* FlexibleDecay calculates the decays also without COLLIER or LoopTools
  (loop library 0 = softsusy or 3 = fflite in ``FlexibleSUSY[31]``, or
  FlexibleSUSY configured without them): only the loop-induced decays,
  such as h -> gamma gamma, h -> g g and h -> Z gamma, need these
  libraries and are then skipped, with a warning in ``DCINFO``, together
  with the outputs built from them (``EFFHIGGSCOUPLINGS``, the
  normalized effective couplings, HiggsTools and Lilith).  Before, no
  decays were calculated at all without these libraries, and FlexibleSUSY
  configured without them didn't generate the decays.

* HiggsBounds (``FlexibleDecay[7] = 1``) now applies the searches for
  decays of a neutral Higgs boson into other Higgs bosons, such as
  A -> Z H, H -> h h and h -> a a (with the daughters decaying into
  b quarks, tau leptons, photons, muons, ...).  Before, these decays
  were passed to HiggsBounds as undetected, so the corresponding
  limits were never applied and points excluded by them (e.g. 2HDM
  points with a large BR(A -> Z H)) could be reported as allowed.

* In the boundary conditions of a model file, ``SLHA[ZDL]`` (and
  likewise ``ZDR``, ``ZUL``, ``ZUR``, ``ZEL``, ``ZER``) is the fermion
  mixing matrix of the super-CKM basis of the SLHA output, calculated
  from the Yukawa couplings at the scale of the boundary condition.
  It reads soft-breaking parameters given in the super-CKM basis, e.g.
  ``{mq2, MatMul[Adj[SLHA[ZDL]], LHInput[mq2], SLHA[ZDL]]}``.  In
  models with three neutrinos (e.g. UMSSM, MSSMD5O), ``SLHA[ZVL]``
  (``SLHA[UV]`` for Majorana neutrinos) is likewise the neutrino mixing
  matrix of the super-PMNS basis (with ``SLHA[ZVR]`` for right-handed
  Dirac neutrinos), and ``SLHA[ZEL]``, ``SLHA[ZER]`` are
  rephased so that the PMNS matrix is in the PDG convention.  See
  ``doc/model_file.rst``.

* UMSSM builds the neutrino Yukawa couplings from the PMNS matrix of
  the input (block ``UPMNSIN``) and the neutrino masses (``SMINPUTS``
  8, 12, 14), as the CKM models build the up-quark Yukawa couplings
  from the CKM matrix, so that the ``UPMNS`` output gives the input
  PMNS matrix back.  Before, ``UPMNSIN`` was ignored and the neutrino
  Yukawa couplings were diagonal.  The parameters of UMSSM are real: a
  CP phase delta of the input is replaced by 0 or pi, with a warning,
  and the Majorana phases, which aren't physical for Dirac neutrinos,
  are ignored.  Without ``UPMNSIN`` the results don't change.  In
  other models, the PMNS matrix can be used in the low-scale
  constraint of the model file as ``PMNS`` (see
  ``doc/model_file.rst``).

* The code generation now warns when ``FSWeakMixingAngleInput =
  Automatic`` can't calculate the weak mixing angle from the Fermi
  constant and falls back to the W pole mass, which is less precise,
  and names the reason (e.g. more than 3 neutrino mass eigenstates, or
  an SM-like VEV that isn't defined through the VEVs of the model).
  Before, this happened silently.  The shipped models where the Fermi
  constant can't be used (BLSM, BLSMlightZp, GrimusNeufeld, LRLR,
  munuSSM, munuSSMSemiAnalytic, U1xMSSM3G) now set
  ``FSWeakMixingAngleInput = FSMassW`` explicitly; their results don't
  change.

* FlexibleSUSY ships a skill for Claude Code (Anthropic's coding
  assistant), ``.claude/skills/create-model/``, which helps to create a
  new model interactively from a physics description: the SARAH model
  files, the FlexibleSUSY model file and an SLHA input, followed by code
  generation and validation.  Its helper script
  ``check_sarah_model.m`` checks a SARAH model (tadpoles, mass
  matrices, massless states, the SM-like VEV) and can be used on its
  own.  See ``doc/create_model_with_claude.rst``.

* For development with Claude Code, the repository has notes
  (``CLAUDE.md`` in the root and in ``meta/``, ``src/decays/``,
  ``templates/`` and ``config/``), a skill for cross-checks with SARAH,
  SPheno, CalcHEP and other codes, a hook that formats the edited C++
  code, and scripts that check only the changed lines:
  ``utils/tidy-check.sh`` (clang-tidy), ``utils/wl-check.sh``
  (CodeInspector for the Mathematica code) and ``utils/wl-leaks.sh``
  (variables the Mathematica code doesn't localize).  The scripts can be used
  without Claude Code.  See ``doc/claude_code.rst``.

* Decays of scalars into a massless fermion-antifermion pair that has
  only one chirality, such as h -> nu nubar in the SM, are no longer
  generated: their width is zero at every order.  This shortens the code
  generation and the decay calculation (SM: 8% of the run time with
  decays) and removes the zero entries of these channels from the
  ``DECAY`` blocks when the minimum branching ratio to print
  (``FlexibleDecay[1]``) is 0.

* The code generation checks a user-defined ``TreeLevelEWSBSolution``
  numerically against the tree-level EWSB equations of the model
  (including the loop tadpoles), and warns if it doesn't solve them.
  Before, a wrong solution (e.g. with a differently normalized
  hypercharge coupling) was used without notice, so that the EWSB
  conditions were solved wrongly or not at all.

* FlexibleDecay can calculate tree-level three-body decays of fermions
  and scalars (on by default; ``FSEnableThreeBodyDecays = False`` in
  the model file switches them off, and a list of particles such as
  ``{Chi, Cha, Glu}`` restricts them to these particles): F -> F f f' (e.g. neutralino, chargino and gluino
  decays in compressed spectra), S -> S' f f' (e.g. stop -> b sneutrino
  l) and S -> f f' V with a massive vector (e.g. stop -> b W neutralino),
  with all diagrams with one propagator and their interference.  A
  three-body final state is calculated if none of its propagators can be
  on shell; otherwise it is a two-body decay followed by a decay.  As in
  CalcHEP, the propagators have the total two-body widths near the pole
  only.  Where all two-body decays
  are closed, the widths agree with CalcHEP in the MSSM within 2e-4.
  Decays of the Higgs boson into a W or Z boson and SM fermions remain
  part of h -> ZZ and h -> WW, which keep the SM decays of the W and Z;
  with BSM fermions (e.g. h -> Z neutralino neutralino through an
  off-shell Z) they are three-body decays.  h -> Z LSP LSP with
  Z -> nu nubar is added to the invisible width of the Higgs boson passed
  to HiggsTools and Lilith.  The three-body decays are calculated in
  parallel (new entry ``FlexibleDecay[10]``: number of threads, default
  0 = automatic from the available cores and the load).  The widths are
  integrated to 1e-4 relative precision, or to 1e-6 of the two-body width
  of the decaying particle, whichever is larger.

* MSSMCPV now also calculates BR(mu -> 3e) and the mu -> e conversion rate
  in aluminium (``FlexibleSUSYLowEnergy`` entries 31 and 41), as MSSM
  does, so that these lepton flavour violating observables can be studied
  with complex parameters.

* Moved to C++20. This increased the minimal supported version of compilers to
  g++ >= 10.1.0 or clang++ >= 10.0.0 with libstdc++ >= 10.

* ``configure`` now checks all stated requirements, and the README states
  what ``configure`` checks:

  * the C++ standard library must support C++20 (``<concepts>``, ``<span>``,
    ``<numbers>``), which catches clang++ used with the libstdc++ of g++ < 10;
  * Boost >= 1.62 (was 1.37), except 1.64, whose odeint doesn't compile;
  * Eigen >= 3.3 (was a warning, older versions don't compile);
  * GM2Calc >= 2.1.0 also when found via ``pkg-config``.

  The classic Intel compiler icpc (stated as icpc >= 18.0.0) is no longer
  supported, as it lacks the needed C++20 features; Intel's LLVM-based icpx
  is treated as clang++.

* Added the corresponding 1D p-values for the :math:`$\chi^2$` computed by
  HiggsSignals and Lilith. Previously available 2D p-values are marked
  accordingly.

* The spectrum generators now check at each parameter point that the
  mixing angles from which the vertices are calculated, such as the weak
  mixing angle and the Z-Z' mixing angle (``ThetaW``, ``ThetaWp``),
  reproduce the mixing matrix of the neutral gauge bosons from which they
  are derived, and give the warning "mixing angles inconsistent with ZZ"
  (``SPINFO`` 3) otherwise.  This catches an angle with the wrong sign,
  as in the Z' models with SARAH's default definition of ``ThetaWp``
  (wherever the Z-Z' mixing angle is negative): the Z and Z' of the
  vertices are then not the mass eigenstates, and couplings and decays
  involving them are wrong.

* The code generation now checks the PDG codes of the model, which
  FlexibleSUSY uses to identify particles in the SLHA output and in the
  decay tables: it stops if a physical mass eigenstate has the PDG code 0
  or if two particles or antiparticles share a code, and it warns if a
  Goldstone boson has a non-zero code.  All models shipped with
  FlexibleSUSY pass; LRLR prints the warning, because SARAH's model file
  gives one of the three neutral Goldstone bosons the code 36.

* The code generation now checks the observables requested in
  ``ExtraSLHAOutputBlocks`` of the model file before it starts, and stops
  with an error message that names the observable and the problem (issue
  #71): an unknown or misspelt observable (such as the removed
  ``FlexibleSUSYObservable`aMuon``), an observable without the
  ``FlexibleSUSYObservable``` context, one with arguments of the wrong
  form (e.g. ``BrLTo3L`` without the loop order), or one with a field or
  generation index that the model doesn't have (e.g. ``AMM[Fe[4]]``).
  Before, such observables weren't checked.  A ``BrLToLGamma`` of fields
  other than leptons and a photon is now an error instead of a warning.
  The description of the observables in ``doc/model_file.rst``, which
  still listed removed observables, was updated.

* Lilith is no longer accessible only via the command-line interface (see
  footnote 2 of [`2603.12119 <https://arxiv.org/abs/2603.12119>`_]).
* The shell tests no longer need the program ``numdiff``, which many
  distributions don't package. They use the script ``utils/numdiff.sh``
  instead, which needs only ``sh`` and ``awk``.

* ``configure`` stops each Mathematica kernel it starts (to check
  Mathematica, SARAH, FeynArts, FormCalc and the model files) after
  300 s, so that a hanging kernel no longer blocks it.  The time limit
  is set with ``--with-math-timeout=<seconds>`` (0 = no limit).  It
  needs the ``timeout`` command (``gtimeout`` from GNU coreutils on
  macOS); without it, there is no limit.

* FlexibleDecay no longer generates decays of a scalar into a scalar and
  a photon or gluon (e.g. H -> h gamma, A -> h gamma, squark -> squark
  gluon, sneutrino -> sneutrino gamma).  These widths vanish at every
  order and were always 0 in the output.  This makes the generated decay
  code smaller (about 17% in the THDM-II, 14% in the MSSM).

* FlexibleDecay no longer generates decays that violate CP in models with
  separate CP-even and CP-odd Higgs bosons (e.g. h -> h A, A -> h h,
  A -> A A, H -> h Z, A -> A Z).  They were computed at 1 loop, where their
  widths are 0 up to numerical noise (branching ratios below 1e-17).  With
  COLLIER this cancellation could give NaN, which made ``run_LRLR.x`` abort
  at the example point.  The generated decay code of LRLR is 33% smaller.
  Models with a CP-violating Higgs sector (e.g. MSSMCPV) are not affected.

* FlexibleDecay now calculates the decays of all BSM particles by default
  (``FSDecayParticles = Automatic``): besides the Higgs bosons also e.g.
  sfermions, neutralinos, charginos and the gluino in the MSSM, and Z'
  bosons in U(1)' models.  BSM states that share a multiplet with SM
  particles (e.g. heavy neutrinos mixing with the light ones) aren't
  included.  Scalars and fermions decay at tree level or, if a decay
  doesn't exist at tree level, at 1 loop (see below); vector bosons decay
  at tree level.
  The tree-level widths agree with CalcHEP at the same parameters (e.g.
  the MSSM and the B-L-SM within 1e-4, except channels with a final-state
  Z boson, for which FlexibleDecay uses the Z pole mass).  The generated
  decay code is larger and takes longer to generate and compile; to
  restrict the decays to the Higgs bosons as before, set
  ``FSDecayParticles = {hh, Ah, Hpm}`` (with the model's names) in the
  model file.

* FlexibleDecay now calculates loop-induced decays of fermions at 1 loop, as
  for scalars: decays of a fermion that don't exist at tree level get the
  1-loop amplitude.  In the MSSM these are the radiative decays
  Chi(j) -> Chi(i) gamma and Cha(2) -> Cha(1) gamma and the decays
  Glu -> Chi(i) g (and Chi(i) -> Glu g); in the MRSSM also
  Glu -> Chi(i) + sgluon.  Before, these channels were missing from the
  output, except Cha(2) -> Cha(1) gamma, which had width 0.  The widths of
  decays into a photon or gluon are calculated from the gauge-invariant
  (dipole) part of the amplitude; the Ward identity of the amplitudes is
  checked in the tests.  Compared with SARAH's SPheno at the same parameters,
  the widths agree within 40% when the same (pole) masses are used inside
  the loops; with FlexibleDecay's running masses at the scale of the
  decaying particle they differ by up to a factor 3 in channels where the
  top mass enters through the higgsino couplings, a difference of higher
  order.  SARAH's SPheno gives a larger Cha(2) -> Cha(1) gamma width (a
  factor 3 at our test point), because it calculates the width from the
  gauge-dependent part of its amplitude.

* The generated decay code is now split into several files of at most
  about 20000 lines, so that large models compile faster in parallel and
  with less memory.  In the MRSSM2, the largest decay file took 4 minutes
  and 4.2 GB of memory to compile with g++ (74 s and 2.0 GB with
  clang++); now the largest takes 17 s and 1.3 GB (9 s and 0.6 GB with
  clang++).  The results don't change.

* Faster code generation of the tree-level unitarity constraints
  (``FSUnitarityConstraints = True``, the default) in models with many
  scalars: the step takes about 30 s instead of 4.5 minutes in the
  MRSSM2 and 4 s instead of 41 s in the NMSSM.  The generated
  expressions can look different, but the results don't change (the
  scattering matrices agree to 1e-16).

* Faster decays of Higgs bosons into quarks and gluons: the SM
  parameters at the decay scale (alpha_s, running quark masses) were
  calculated by running the SM inputs from MZ separately for every
  channel (d, s, b, u, c, gg), and are now run to each scale once.  A
  point with decays is calculated about 15% faster in the SM and 10%
  faster in the THDMII.  The results don't change.

* Faster semi-analytic solver: the SM-like Higgs pole mass that enters
  the W mass (and so the weak mixing angle) is calculated once per
  iteration of the boundary-value parameters instead of in every inner
  iteration, when the EWSB conditions are imposed at the SUSY scale.  A
  spectrum point (without decays) is calculated about 1.3-1.7 times
  faster in CE6SSM, CMSSMCPVSemiAnalytic and CMSSMSemiAnalytic.  The
  results change within the requested precision.

* Faster semi-analytic solver: the coefficients of the semi-analytic
  solutions are determined from fewer RG runs, as one trial point now
  serves several groups of parameters (e.g. the soft masses and B mu).
  A spectrum point (without decays) is calculated about 1.1-1.5 times
  faster in CE6SSM, CMSSMCPVSemiAnalytic, CMSSMSemiAnalytic and
  lowNUHMSSMSemiAnalytic.  The results change within the requested
  precision.

* Faster calculation of the pole masses: the 1-loop self-energy matrices
  now calculate each loop function and each coupling once per matrix
  instead of once per matrix element.  A spectrum point (without decays)
  is calculated about 3 times faster in the MSSMCPV, 2 times faster in
  the MRSSM2 and 25% faster in the MSSM.  The results don't change.  The generated
  ``<Model>_mass_eigenstates.cpp`` is about 30% larger and takes about
  50% longer to compile.

* More precise weak mixing angle: with ``FlexibleSUSY[7] = 2`` the
  calculation from the Fermi constant now includes the complete 2-loop
  and the leading 3-loop corrections of the Standard Model
  [arXiv:1411.7040].  Before, only the 2-loop corrections of O(alpha
  alpha_s) and O(G_F^2 m_t^4) were included.  In the SM,
  sin^2(theta_W)(M_Z) now agrees with arXiv:1411.7040 to about 1e-5
  (before: 1.5e-4).  g_2 decreases by about 0.03%, and m_h changes by
  -15 to -19 MeV in the CMSSM, -5 to -15 MeV in the MSSMEFTHiggs, +10
  MeV in the SM and +15 to +30 MeV in the THDMII.  The predicted W boson mass changes by less than
  0.1 MeV and still approaches the SM prediction for heavy BSM
  particles.  The corrections are valid for m_t, m_h and alpha_s(M_Z)
  near their measured values (see ``doc/slha_input.rst``).

* Faster calculation of the weak mixing angle: the BSM box, vertex and
  external wave-function corrections to the muon decay (Δr), which
  depend on the model but not on the iterated sin(theta_W), are now
  calculated once per determination of theta_W instead of in every
  iteration.  This makes a spectrum point about 30% faster in the MSSM
  and MRSSM2 and 20% faster in the MSSMCPV.  The results don't change.

* The determination of the weak mixing angle no longer calculates the
  Z self-energy at M_Z and the W self-energy at zero momentum twice.
  This makes a point about 3-5% faster in the SM, THDMII and MSSM.  The
  results don't change.

* HiggsTools: the HiggsBounds and HiggsSignals datasets are now loaded
  once per process and path, and reused by later calls.  In the
  Mathematica interface (``FS<Model>CallHiggsTools``) a call now takes
  about 1 ms instead of 0.5 s (HBDataSet 1.7) after the first one,
  which speeds up parameter scans.  The results don't change.  Changes
  of the dataset files are only seen after restarting the kernel.

* Faster calculation of the weak mixing angle: the BSM vertex and box
  corrections to the muon decay (Δr) now calculate each coupling and
  loop function once instead of in every iteration of the innermost
  sum.  This makes the Δr calculation about 1.8 times faster and a
  spectrum point about 10% faster in the MSSM and MSSMCPV (8% in the
  MRSSM2).  The results don't change.

* Faster RG running: each beta function now calculates the matrix
  products that several of its terms start with (such as
  ``Yd.adjoint()*Yd``) once and builds the longer products from them,
  instead of multiplying out every product again.  The RG running needs
  about 45% fewer instructions in the MSSM with 3-loop beta functions
  (a spectrum point about 30% fewer), 20% fewer in the MSSMCPV.  The
  results change only at the level of rounding errors.

* Models that fix a parameter with ``FSFindRoot`` or ``FSMinimize``
  from the Higgs pole mass at the SUSY scale (e.g. SSMMhInput, where λ
  is fixed by the input Higgs mass) no longer calculate the Higgs pole
  mass a second time at the end of the SUSY-scale constraint: the last
  evaluation of the root finder or minimizer has already calculated
  it.  This makes a spectrum point of SSMMhInput 3-8% faster.  The
  results don't change.

* Faster calculation of the anomalous magnetic moments a_l: they are
  calculated at the mass of the lightest charged BSM particle, and the
  model is now run to this scale once and shared among all a_l and their
  uncertainties, instead of once per a_l.  In the MSSM (a_e, a_mu,
  a_tau) this saves 2 of 3 identical RG runs.  The results don't
  change.  The new functions ``<Model>_amm::run_to_amm_scale()``,
  ``calculate_amm_at_amm_scale()`` and
  ``calculate_amm_uncertainty_at_amm_scale()`` calculate several a_l
  from one run model.  The lepton flavour violating observables
  l -> l' gamma, l -> 3l' and l -> l' conversion, calculated at the same
  scale, now share this run model too (see the fix below); the generated
  LFV functions take an optional last argument ``run_to_msusy``
  (default ``true``).

* The programs are no longer linked with the Python library when Lilith
  is not enabled (Lilith is the only part of FlexibleSUSY that embeds
  Python).  This saves about 0.5 ms and 1.6 MiB per program start (about
  10% of the run time of ``run_SM.x`` for one point), and a static link
  (``--enable-static``) no longer needs a static Python library unless
  Lilith is used.

* Faster lepton flavour violating observables calculated with
  NPointFunctions (``BrLTo3L``, ``LToLConversion``): couplings, masses
  and loop functions are calculated in the outermost loop over the
  particles in which they are fixed, and contributions with a vanishing
  coupling are skipped as early as possible.  In the MRSSM2, mu -> e
  conversion is calculated about 1.9 times faster and mu -> 3e 1.6
  times faster.  The results don't change.

* Faster loop function B0 of the softsusy loop library
  (``FlexibleSUSY[31] = 0``) at non-zero momentum: it now needs complex
  arithmetic only between the two thresholds, |m1 - m2| < p < m1 + m2.
  B0 is about 2.7 times faster, and a spectrum point about 12% faster in
  the SM and about 9% faster in the MSSM.  B0 is also more precise now (see
  "Fixed bugs").

* Faster loop functions at zero momentum (B0, C0, D0, C00, D00 and the
  derivative of B0 in the softsusy library): their divided differences
  now evaluate each logarithm once instead of once per path of the
  recursion, use x*x instead of std::pow, and truncate the Taylor series
  for nearly degenerate masses where the remaining terms are negligible.
  This makes a spectrum point about 17% faster in the MSSM and 10%
  faster in the MSSMCPV.  The results change only at the level of
  rounding errors.

* Faster and more precise flavour violating observables with COLLIER and
  LoopTools (``FlexibleSUSY[31] = 1, 2``): the 3- and 4-point loop
  functions at zero external momenta, which the diagrams of ``BrLTo3L``,
  ``LToLConversion`` and the other NPointFunctions observables need, are
  now calculated in closed form instead of by the loop library's tensor
  reduction.  A spectrum point with all observables and decays is about
  2.3 (COLLIER) and 2.7 (LoopTools) times faster in the MRSSM2.  COLLIER's
  values were off by up to 2e-9 for nearly degenerate masses.  With
  LoopTools, loop functions with two or more massless propagators (for
  example neutrinos or massless quarks in the loop) were NaN, so that
  observables of models with such diagrams, e.g. the leptoquark model S3,
  were NaN; and D0 was wrong when three masses in the loop were equal.
  With COLLIER, the 4-point function with three massless propagators was
  0.  These infrared divergent functions are now evaluated in dimensional
  regularization with the infrared scale equal to the renormalization
  scale, like the softsusy loop library (see above).

* Faster double off-shell decays of Higgs bosons into W and Z bosons,
  h -> V* V* (``FlexibleDecay[4] = 1, 2``), which are calculated for
  Higgs masses below about twice the W or Z mass: the integral over
  the two virtualities is now calculated about 15 times faster.  A
  spectrum point with decays is about 30% faster in the SM, 35% in the
  THDMII and 5% in the MSSM.  The widths change by less than 1e-6
  relative, well below the precision of the integration (1e-3).

* When the RG running stops because the integrator cannot reach the
  target scale (step size too small or too many steps) while all
  parameters are still finite, the problem is now reported as ``RG
  integration failed (too many steps) at Q = ... GeV, step size limited
  by <parameter> = <value>`` (in the Mathematica interface:
  ``FailedRGIntegration``) instead of ``non-perturbative``.  The
  parameter that limited the step size tells the cause: a large value
  points to a Landau pole, a tiny one (e.g. ``Im(mu2(2,2)) = 5e-15``) to
  a numerical problem.  ``non-perturbative`` is still reported when a
  parameter becomes infinite or NaN, or exceeds a perturbativity limit.

* ``make`` shows its progress: each build step is printed as
  ``[<step>/<total>] Building <file>``, where ``<total>`` is the number
  of steps still to be done when the compilation starts
  (`#104 <https://github.com/FlexibleSUSY/FlexibleSUSY/issues/104>`_).
  The counter is switched off with ``make PROGRESS=0``.

* FlexibleDecay writes the warning about a violated Ward identity in
  loop-induced decays into two vectors (e.g. ``h -> gamma gamma``,
  ``h -> gamma Z``, ``h -> g g``) into the ``DCINFO`` block of the SLHA
  output, with the decay channel, e.g. ``hh(1) -> VP VP: Ward identity
  violated by 18% due to higher-order effects``.  Before, it was only
  printed on the terminal and didn't name the decay.

* The decay channels in the ``DECAY`` blocks of the SLHA output are still
  sorted by their partial width, but channels with equal widths (e.g. the
  many channels with zero width printed with ``FlexibleDecay[1] = 0``, or
  H -> W+ H- and H -> W- H+) now appear in a fixed order, by the PDG
  codes of their final state.  Before, their order depended on the
  version of Boost.  The widths don't change.

* When the low-energy observables can't be calculated, the ``OBSINFO``
  block now says why: an error during the calculation shows its message
  instead of "unknown exception thrown", and a failed RG running to the
  scale of the observables is reported as "RG integration failed
  (<reason>) at Q = ... GeV", as in ``SPINFO``, instead of
  "non-perturbative running".  In the Mathematica interface, such a
  failure is flagged as ``FailedRGIntegration`` instead of
  ``NonPerturbative``.

* The unfinished lattice BVP solver has been removed.  It had not been
  compiled since 2014, so no spectrum generator could use it.
  ``configure --with-solvers=lattice`` is now an error, and
  ``--with-solvers=all`` enables the two-scale, semi-analytic and
  shooting solvers.  A model file that requests ``LatticeSolver`` in
  ``FSBVPSolvers`` now stops the code generation with "invalid BVP
  solvers requested".

* The ``tower`` example (``examples/tower/``), which matched the
  MSSMRHN onto the MSSMD5O by hand with the two-scale solver, has been
  removed.  It had not been built or tested for years.

* The ``customized-betas`` example (``examples/customized-betas/``),
  which replaced the generated beta functions of the CMSSM by
  hand-written ones, has been removed, together with the shell test
  ``test_run_examples.sh`` that built and ran it.

* The branching ratios of l -> l' gamma (``BrLToLGamma``) now include
  the leading-logarithmic QED correction between the mass of the
  lightest electrically charged BSM particle and the mass of the
  decaying lepton, as the anomalous magnetic moments already did:
  1 - (4 alpha/pi) ln(M/m_l) in the amplitude.  It lowers
  BR(mu -> e gamma) by 13-18% and BR(tau -> l gamma) by about 8-10%
  for M = 200 GeV to 1 TeV, and brings FlexibleSUSY's results closer to
  those of flavio, which runs the Wilson coefficients down to the lepton
  mass.  The lepton EDMs (``EDM[Fe[i]]``) include the same correction
  now (e.g. -14% for the electron EDM, -8% for the muon EDM and -5% for
  the tau EDM at a CMSSM point with M of a few hundred GeV); the quark
  EDMs don't.

* The interface to HiggsTools and Lilith
  (``decays/experimental_constraints.hpp``,
  ``decays/lilith_interface.hpp``) has moved from the core library
  ``libflexisusy`` to the SM library
  ``model_specific/SM/libmodel_specific_SM``, which every model links.
  Programs that don't calculate decays no longer need HiggsTools and
  Python to link against ``libflexisusy``, also with shared libraries,
  and ``flexiblesusy-config --higgstoolslibs`` and ``--higgstoolsflags``
  (``HIGGSTOOLSLIBS``, ``HIGGSTOOLSFLAGS``) list only HiggsTools again.
  Own programs that call this interface must link
  ``libmodel_specific_SM`` before ``libflexisusy`` and compile with
  ``-Imodel_specific/SM``.

* The models CMSSMNoFV, CMSSMNoFVHimalaya, MSSMNoFV, MSSMNoFVatMGUT and
  MSSMNoFVEFTHiggs write the standard SLHA-2 block ``MASS`` now (sfermion
  masses ordered by mass), and their pole masses in the SLHA-1
  convention (first two sfermion generations as left- and right-handed
  states, without mixing) to a new block ``MASSSLHA1``.  Before, the
  SLHA-1 masses replaced the block ``MASS``, so programs reading the
  output got e.g. the mostly left-handed d-squark mass under PDG code
  1000001 instead of the lighter d-squark mass, and the SM masses as 0
  if they weren't calculated.  Programs that need the SLHA-1 masses must
  read ``MASSSLHA1`` now.  GM2Calc run on the SLHA output of CMSSMNoFV
  now agrees with the GM2Calc embedded in FlexibleSUSY to 1e-8 instead
  of 1e-5.

* The code generation stops with an error message when a self-energy
  or tadpole of the model contains a colour factor that SARAH couldn't
  compute (SARAH writes the number 999 in its place).  No shipped model
  has one.  Before, the number would have entered the self-energy as a
  factor 999 without a warning.

Fixed bugs
----------

* [commit XXXXXXXXX]: The loop functions at zero external momenta of
  the softsusy loop library (``FlexibleSUSY[31] = 0``: C0, D0, C00,
  D00, used e.g. in the box diagrams of the W mass and sin(theta_W)
  calculation and in the observables) lost precision when the squared
  masses differ by about 1% to 100%: up to 1e-8 relative for D0 and
  D00 (6e-9 at the shipped MSSMCPV point), and up to 4e-9 for the
  photon monopole loop function of the vector-scalar-fermion
  contributions to lepton flavour violation (``FO``).  They are now
  precise to about 1e-13.  Spectra and observables change only within
  the precision of the calculation.

* [commit XXXXXXXXX]: Models with the EWSB solver ``FPITadpole`` in
  ``FSEWSBSolvers``: the solver didn't check the tadpoles, but compared
  the EWSB output parameters themselves with the precision goal.  It
  therefore stopped only when the parameters agreed to about 14 digits,
  which rounding errors can prevent, and then wrongly reported that no
  EWSB solution was found (e.g. in the CMSSM with
  :math:`\tan\beta = 40` and SUSY masses of several TeV).  No model in ``model_files/`` uses this
  solver by default.

* [commit XXXXXXXXX]: The beta-function zero threshold
  (``FlexibleSUSY[14]``) is now 0 by default, also in the shipped SLHA
  input files and in the Mathematica interface (``betaZeroThreshold``).
  Before, it was 1e-11: every component of the beta-functions below
  1e-11 was set to zero, whatever the size of the parameter.  Parameters
  with such small beta-functions, e.g. Yukawa couplings below about
  1e-9, did not run at all, and a beta-function close to the threshold
  could make the RG running fail with "RG integration failed (too many
  steps)" (seen in a model with complex flavour violation and a small CKM
  phase, run to the GUT scale).  The threshold was a workaround for
  rounding noise in the imaginary parts of complex parameters at points
  where they vanish (e.g. CMSSMCPV with some phases set to zero).  The RG
  running now measures the error of each entry of a complex parameter or
  matrix relative to the size of the whole parameter, so that this noise
  no longer makes the running fail.  Results change only where a
  beta-function was below 1e-11, and within the precision of the RG
  running elsewhere.

* [commit XXXXXXXXX]: ``HSSUSY`` and other models with
  ``UseSMYukawa2Loop = True`` (with TSIL): the 2-loop corrections
  :math:`O(\alpha_t\alpha_s)` and :math:`O(\alpha_t^2)` to the running
  top quark mass contained three errors.  They now agree with the
  gaugeless limit of [1604.01134].  At the example point of ``HSSUSY``
  the top Yukawa coupling decreases by 0.05% and :math:`M_h` by 67 MeV.
  For a Higgs mass above the top quark mass the
  :math:`O(\alpha_t^2)` correction was not a number; this is fixed, too.

* [commit XXXXXXXXX]: munuSSM, munuSSMSemiAnalytic: the Higgs VEVs were
  fixed from :math:`M_Z` without the contribution of the left-handed
  sneutrino VEVs.  For sneutrino VEVs of a few GeV or more, the W and Z
  masses were too large (by 0.25% for ``vL1Input`` = ``vL2Input`` =
  ``vL3Input`` = 10 GeV).  For realistic values (below about 1 MeV) the
  effect is negligible.  The example SLHA inputs of both models now have
  sneutrino VEVs and neutrino Yukawa couplings that give a neutrino mass
  of about 0.05 eV, SUSY particles in the TeV range and
  :math:`M_h \approx 120` GeV; the previous ones had a 10 MeV neutrino
  and a Higgs boson of 8 GeV.

* [commit XXXXXXXXX]: ``LRLR``: the U(1) gauge couplings ``g1L`` and
  ``g1R`` were set from a wrong formula and were more than 20% too small.  The
  electromagnetic coupling was therefore too small
  (:math:`1/\alpha_{\text{em}} = 177` instead of 128 at the Z mass),
  the Z mass was 88.7 GeV, and the couplings of the photon, Z and Z'
  bosons and the decay widths were wrong.  The gauge couplings and the
  VEV ``vHL`` are now calculated from the input values of
  :math:`\alpha_{\text{em}}`, :math:`\alpha_s`, :math:`M_W` and
  :math:`M_Z`, including the threshold corrections if they are switched
  on; before, these input values had no effect on them.  The shipped
  input file is a new example point with the SM fermion masses, a Higgs
  boson of 125 GeV and new particles above 1.4 TeV (W' at 5.7 TeV); the
  old one had, for example, an electron of 15 GeV.

* [commit XXXXXXXXX]: The renormalization group running is now 10 times
  more precise than the precision goal (``FlexibleSUSY[0]``).  Before, it
  was only as precise as the goal, and its errors could shift the
  spectrum by much more than the goal, independently of the number of
  iterations: at the example point of CMSSMSemiAnalytic with the
  default goal :math:`10^{-4}` by up to 0.3% in the masses (now 0.03%), in
  the CMSSM typically by less than 0.01%, but by up to 0.2% at some points.
  The calculation of the spectrum takes 15-50% longer in models with
  conditions at the GUT scale and is as fast as before in low-scale
  models.

* [commit XXXXXXXXX]: The electroweak symmetry breaking conditions are
  now solved 10 times more precisely than the precision goal
  (``FlexibleSUSY[0]``), and the iteration stops only when the running
  masses change by less than the goal in two consecutive iterations.
  Before, the Higgs mass kept an error of up to about 10 times the goal
  at some points (CMSSMSemiAnalytic with m12 = 2 TeV: 0.1% at the default
  goal :math:`10^{-4}`), and the iteration could stop early after a step
  that was small by accident.  In the CMSSM the typical error of the
  masses is now about 4 times smaller.  This takes about one more
  iteration per point (the spectrum calculation takes 8-15% longer).
  The automatic maximum number of iterations is at least 3.

* [commit XXXXXXXXX]: In models with a complex symmetric mass matrix (e.g.
  the neutralinos of the MSSM and NMSSM with CP violation, or the
  neutrinos in the Grimus-Neufeld model), the mixing matrix of the
  Majorana fermions could be wrong, although unitary, when the mass
  matrix was real (no CP violation).  This happened at random for a small
  fraction of the matrices (in tests with random matrices for up to 0.1%).
  The masses were not affected.  The overall sign of a row of these
  mixing matrices, which has no physical meaning, can differ from before.

* [commit XXXXXXXXX]: ``HSSUSY``: two terms used for the uncertainty
  estimate of the Higgs pole mass were wrong:

  - The variation of the matching scale (``EXTPAR[203]``, ``Qmatch``)
    for ``LambdaLoopOrder`` 1 and 2.  For example, for a SUSY scale of
    2 TeV and ``LambdaLoopOrder = 2``, matching at half the SUSY scale
    changed the Higgs pole mass by -0.17 GeV without stop
    mixing (now below 0.01 GeV) and by 0.04 GeV with maximal stop mixing
    (now 0.25 GeV).
  - The re-parametrization in terms of the MSSM top Yukawa coupling
    (``EXTPAR[201]``, ``DeltaYt``) for (nearly) equal masses of the
    stops and the gluino at the SUSY scale, by about 0.1 GeV for
    :math:`X_t = -2 M_{\text{SUSY}}`.

  The Higgs pole mass itself, without these terms, does not change.
  The uncertainties calculated with ``CalcHSSUSYDMh[]`` do.

* [commit XXXXXXXXX]: NMSSM-like models with 2-loop Higgs mass
  corrections: wrong masses of the heavy CP-even and CP-odd Higgs bosons
  (by 10-40%), or a tachyon, if the mixing of the stops or sbottoms was
  exactly zero (:math:`A_t = \mu\cot\beta` or :math:`A_b =
  \mu\tan\beta`) and the right-handed squark was lighter than the
  left-handed one, as at the example point of NMSSMEFTHiggs.

* [commit XXXXXXXXX]: FlexibleEFTHiggs models with the shooting solver
  (NMSSMEFTHiggs, NUHMSSMNoFVHimalayaEFTHiggs): if a matching scale was
  set in ``FlexibleSUSY[19]``, the pole masses of the BSM particles were
  calculated at the matching scale instead of the SUSY scale, and the
  matching scale was written to the output as ``SUSYScale``.

* [commit XXXXXXXXX]: NMSSM models with 2-loop threshold corrections to
  :math:`\alpha_s` (``UseMSSMAlphaS2Loop``, e.g.
  NUHNMSSMHimalaya): the correction assumed that the two lightest CP-even
  and the heaviest CP-odd Higgs bosons are the ones of the MSSM.  With a
  light singlet and small :math:`\tan\beta`, valid points could fail
  with "non-perturbative" problems.  Otherwise the effect was small, about
  :math:`10^{-5}` in :math:`g_3` and 1 MeV in :math:`M_h`.

* [commit XXXXXXXXX]: MSSM and NMSSM models with 2-loop threshold
  corrections to :math:`\alpha_s` (``UseMSSMAlphaS2Loop``; the models
  with Himalaya): the 2-loop correction contained a spurious squared
  logarithm of the SUSY scale over :math:`M_Z`.  The
  :math:`\overline{DR}` coupling :math:`g_3` was too small, by 1.2% at 2
  TeV and 2.5% at 20 TeV, and :math:`M_h` too large, by 0.8 GeV at the
  example point of NUHMSSMNoFVHimalaya and 3 GeV at 20 TeV.

* [commit XXXXXXXXX]: SplitMSSM: the 2-loop contribution of the gluino to
  the running top mass had the wrong sign.  :math:`M_h` was too large, by
  1.7 GeV at the example point and more for a heavier spectrum.

* [commit XXXXXXXXX]: MSSM and NMSSM models with 2-loop SUSY-QCD
  corrections to the top mass (``UseMSSMYukawa2Loop``): the squarks of
  the first two generations were assumed to have the masses of the
  sbottoms.  If they were heavier, :math:`M_h` was too large, e.g. by
  1.7 GeV in NUHMSSMNoFVHimalaya for 10 TeV and stops at 2 TeV.

* [commit XXXXXXXXX]: The loop function B1 of the softsusy loop library
  (``FlexibleSUSY[31] = 0``, the default in the shipped SLHA input files)
  was numerically unstable for small momenta, p < 0.01 m, when the
  squared masses of the two particles in the loop differ by a relative
  1e-4 to 1e-2: its error was up to O(1) at a splitting of 1e-4 and 1e-6
  at 1e-3.  It enters the self-energies of the fermions, so the masses
  of fermions much lighter than two nearly degenerate particles in the
  loop could be affected (e.g. the top quark with a gluino and a stop
  above 17 TeV, or the bottom quark and the tau with such pairs at the
  TeV scale).  B1 also neglected the momentum (error up to 3e-5) for p <
  0.01 m when one of the particles is massless.  B1 is now accurate to
  about 1e-12 in these regions.

* [commit XXXXXXXXX]: The 3- and 4-loop QCD corrections to the top pole
  mass had the wrong sign in non-SUSY (MS-bar) models in which the top
  quark is a field of its own, i.e. doesn't mix with the up and charm
  quarks.  With ``FlexibleSUSY[4]`` >= 3 and ``FlexibleSUSY[13]`` >= 2
  the top pole mass was too small by about 1 GeV, and by about 0.4 GeV
  more with the 4-loop correction.  No model shipped with FlexibleSUSY
  is affected.

* [commit XXXXXXXXX]: ``HSSUSY`` (and ``HSSUSYNoMomIt``,
  ``HSSUSYSQCD``) found no spectrum when :math:`\mu` was equal to
  :math:`-M_1` or :math:`-M_2` but not to both (e.g. ``M1Input = 1000``,
  ``M2Input = 2000``, ``MuInput = -2000``): the 1-loop
  chargino/neutralino threshold correction to the quartic Higgs coupling
  was not a number, and the point was reported as non-perturbative.  In
  a very small region around these points the correction was inaccurate
  (about 1 MeV in the Higgs mass at a 2 TeV point).

* [commit XXXXXXXXX]: The determination of the Standard Model parameters
  from the input, used in the decays, the normalized effective Higgs
  couplings and the initial guess of the shooting solver, could run
  forever for unphysical inputs (e.g. a top quark pole mass above about
  580 GeV or a Higgs pole mass input between about 610 and 700 GeV), or
  return NaN as a result (e.g. a Z pole mass of 60 GeV).  It now stops
  with an error: the decays are not calculated, the normalized
  effective couplings are left out with a warning, and the shooting
  solver reports that it did not converge.

* [commit XXXXXXXXX]: HiggsTools, Lilith (``FlexibleDecay[7]``,
  ``FlexibleDecay[8]``): the total width of the neutral Higgs bosons
  passed to them did not contain the three-body decays, so all branching
  ratios were too large by the ratio of the total to the two-body width.
  This concerns heavy Higgs bosons with sizeable three-body decays; for
  the SM-like Higgs boson the effect is usually negligible.  The
  three-body decays are now part of the total and of the undetected
  width.  Decay channels removed because of a negative or non-finite
  width are no longer counted either.

* [commit XXXXXXXXX]: Several small defects of the spectrum generators:

  - ``FS<model>GetWarnings`` listed ``NoConvergence`` of the solver,
    which is a problem, not a warning (it is given by
    ``FS<model>GetProblems``).
  - ``run_cmd_line_<model>.x`` calculated the observables also for
    invalid parameter points, and didn't write a missing convergence of
    the solver to the ``SPINFO`` block.
  - In models with a low-scale boundary condition only, or with the
    semi-analytic solver, an error during the initial guess could leave
    temporary settings (e.g. tree-level EWSB) switched on for later
    calculations with the same model object.
  - With ``--enable-mass-error-check`` the warning about an imprecise
    pole mass was only given if the last mass of a multiplet was
    imprecise, and the warning about a non-finite 2-loop Higgs
    self-energy could get lost.

* [commit XXXXXXXXX]: The 3-, 4- and 5-loop SM beta functions were
  missing if they were only switched on indirectly, by
  ``UseHiggs3LoopSM``, ``UseHiggs4LoopSM`` or ``UseYukawa4LoopQCD`` in
  the model file, although the code generation reported that it adds
  them.  The same holds for the 3-loop MSSM beta functions with
  ``UseHiggs3LoopMSSM`` or ``UseHiggs3LoopNMSSM``.  Of the shipped
  models only ``LeptoSplitMSSM`` was affected, if the beta functions
  are used beyond 2 loops (``FlexibleSUSY[6]`` > 2, not the default of
  its example input): there the Higgs mass decreases by about 0.1 GeV at
  the example point.  ``UseSM4LoopRGEs`` and
  ``UseSM5LoopRGEs`` had no effect without the flags for the lower loop
  orders, which they now switch on.  The code generation warns if SM
  beta functions are added to a model with fields beyond the SM, whose
  contributions are then missing beyond 2 loops.

* [commit XXXXXXXXX]: After a failed test, repeating ``make
  execute-tests`` (or ``execute-compiled-tests``, ``execute-meta-tests``,
  ``execute-shell-tests``) didn't run the failed test again and reported
  that all tests passed.  Failed tests are now repeated until they pass.
  With ``--disable-meta``, ``make execute-meta-tests`` now says that no
  tests were run, instead of that all passed.

* [commit XXXXXXXXX]: FlexibleDecay: in loop-induced decays, diagrams
  with a loop of two identical charged particles that run in the same
  direction, as in ``H-- -> (H- H-) -> H--``, were counted twice.  Such
  loops need a particle that couples to two identical charged particles,
  e.g. a doubly charged Higgs boson.  Of the shipped models checked,
  only ``LRLR`` has such diagrams, and its decay widths don't change,
  because there these loops vanish or cancel.  Widths in other models
  with doubly charged particles can change.

* [commit XXXXXXXXX]: Several smaller problems were fixed:

  - If the SLHA output file couldn't be written (e.g. the directory
    doesn't exist or the disk is full), the spectrum generator returned
    the exit status 0.  It now prints an error with the file name and
    returns a non-zero exit status.
  - The scale of an SLHA block written without a space after the equal
    sign (``Block MSOFT Q=1000``) was silently read as 0.
  - Numbers in the SLHA input that are too small for double precision
    (e.g. ``1e-320``) stopped the program with an error; they are now
    read as (almost) zero.  Settings in the blocks ``FlexibleSUSY`` and
    ``FlexibleDecay`` that are ``nan`` or ``inf`` are now rejected.
  - Masses or parameters that became NaN counted as converged in the
    iteration of the spectrum generator and of the pole masses, unless
    another problem was found.  Such points are now reported as not
    converged.
  - The convergence test skips the comparison of the parameters when the
    scale has changed too much since the last iteration, but it did so
    only when the scale had increased.  With a precision goal of 0.8 or
    larger (``FlexibleSUSY[0]``) no iteration was done at all.
  - The RG running to higher scales didn't stop at the minimum step size
    when it approached a Landau pole, in contrast to the running to lower
    scales.
  - The momentum derivative of the B0 function in the loop library
    ``softsusy`` was wrong for particles lighter than 10 MeV.  It is used
    in the FlexibleEFTHiggs matching, where the effect is negligible
    because of the small Yukawa couplings.
  - The Fermi constant calculated in the SM was reported as not converged
    if it converged in the last allowed iteration.

* [commit XXXXXXXXX]: ``./configure --enable-higgstools`` without
  ``--with-higgstools-libdir=`` wrote broken linker flags
  (``-L -lHiggsTools``) when it found the HiggsTools library in a default
  path or in ``LD_LIBRARY_PATH``, so the executables didn't link.  Now the
  directory in which the library was found is used.

* [commit XXXXXXXXX]: After a change of a SARAH model (e.g. a new field or
  coupling), the code generation continued to use the amplitudes of
  ``BrLTo3L``, ``LToLConversion`` and ``BrDLToDL`` that were stored in
  ``Output/`` for the model before the change, so the contributions of new
  fields to these observables were silently missing.  They are now
  recalculated when the SARAH model files or the SARAH version change.
  If you changed a SARAH model without deleting its directory in
  ``Output/``, generate its code again.

* [commit XXXXXXXXX]: Packages exported with ``make install-src`` can be
  configured with any loop library. Before, the source files for
  COLLIER, LoopTools and fflite were only exported if the library was
  enabled during the export. The packages also contain the documentation
  of the observables and of the loop libraries now.

* [commit XXXXXXXXX]: After an upgrade of FeynArts or FormCalc,
  ``configure`` didn't remove the amplitudes calculated with the old
  version from ``Output/`` if the name of the FlexibleSUSY model differs
  from the one of its SARAH model (e.g. ``CMSSM``, ``MSSMNoFV``,
  ``THDMII``), and after an upgrade of FormCalc for no model. The
  observables calculated with them (``BrLTo3L``, ``LToLConversion``,
  ``BrDLToDL``) were then generated from the old amplitudes. Now all
  cached amplitudes are removed when one of the versions changes or is
  unknown (as in the first ``configure`` run or after ``make
  distclean``); they are recalculated in the next code generation.

* [commit XXXXXXXXX]: ``configure`` didn't report that Himalaya is
  required for models which enable the 3-loop corrections only with
  ``UseHiggs3LoopMSSM`` or ``UseHiggs3LoopNMSSM``
  (``CMSSMSemiAnalyticHimalaya``, ``NMSSMEFTHiggs``,
  ``NUHNMSSMHimalaya``). Without Himalaya these models were built, but
  the calculation failed at run time. ``configure`` now stops with an
  error message in this case.

* [commit XXXXXXXXX]: Fixed wrong 2-loop corrections in the MSSM and its
  extensions at points with (nearly) equal SUSY masses.  Affected were
  the 2-loop corrections to the Higgs masses and the electroweak symmetry
  breaking conditions of :math:`O(\alpha_t\alpha_s)`,
  :math:`O(\alpha_b\alpha_s)` and :math:`O(\alpha_\tau^2)` for equal stop,
  sbottom or stau masses, and the corrections to the top and bottom Yukawa
  couplings and to :math:`\alpha_s` (``UseMSSMYukawa2Loop``,
  ``UseMSSMAlphaS2Loop``) if two of the gluino, squark and higgsino masses
  coincide.  Close to such points the corrections lost all their digits,
  and exactly on them they could be NaN or silently 0.  In
  ``NUHMSSMNoFVHimalaya`` with all SUSY masses at 2 TeV, for example,
  :math:`M_3 = 2008` GeV gave no spectrum ("non-perturbative Yd").  The
  2-loop correction to :math:`\alpha_s` was also off by up to 6% for a
  gluino within 1% of a stop mass.  Such points now take slightly
  longer, as the corrections are interpolated there.  Also fixed: NaN in
  the 2-loop Higgs mass corrections for :math:`\lambda = 0` in the NMSSM
  and for a massless bottom quark in the SM.

* [commit XXXXXXXXX]: Fixed the 2-loop corrections of
  :math:`O((\alpha_t + \alpha_b)^2)` to the Higgs masses and the
  electroweak symmetry breaking conditions in the MSSM and NMSSM for
  (nearly) equal stop or sbottom masses together with (nearly) vanishing
  squark mixing.  There the corrections lost their digits: for equal
  stop masses the self-energies were off by up to the size of the whole
  correction, and for equal sbottom masses by much more.  With a non-zero
  :math:`X_b`, which :math:`\mu\tan\beta` usually gives, only the
  first case matters, and in the MSSM points that were checked it changed
  the Higgs masses by at most :math:`10^{-5}` GeV.

* [commit XXXXXXXXX]: ``THDMIIMSSMBC`` and ``HGTHDMIIMSSMBC`` (2HDM
  matched to the MSSM) had two errors in the 1-loop threshold
  corrections of the quartic Higgs couplings.  For different left- and
  right-handed stop masses and a non-zero stop mixing, the corrections
  of :math:`\lambda_6` and :math:`\lambda_7` were wrong, which changed
  the light Higgs mass by up to about 13 GeV (``THDMIIMSSMBC`` with
  :math:`\tan\beta = 5`, :math:`m_{Q_3} = 1` TeV, :math:`m_{U_3} = 2` TeV,
  :math:`A_t = 3` TeV).  The
  contributions of the Higgs field renormalization to
  :math:`\lambda_1,\ldots,\lambda_4` had the wrong sign, also for equal
  masses, which changed the light Higgs mass by about 1-2 GeV for
  large stop mixing or for gauginos and higgsinos much lighter than the
  sfermions.

* [commit XXXXXXXXX]: ``THDMIIMSSMBC`` and ``HTHDMIIMSSMBC`` (2HDM
  matched to the MSSM) at 2 loops (``LambdaLoopOrder = 2``): the
  difference between the top Yukawa couplings of the MSSM and the 2HDM
  due to stop-gluino loops was missing in the threshold corrections of
  the quartic Higgs couplings.  For :math:`\tan\beta = 20`, SUSY masses
  of 2 TeV and maximal stop mixing (:math:`A_t \approx \pm\sqrt{6}
  M_{\text{SUSY}}`), the light Higgs mass changes by about +1 GeV for
  positive and -1 GeV for negative :math:`A_t`, and the size of the
  2-loop correction now agrees with ``HSSUSY``.
  Also, the 2-loop corrections of :math:`\lambda_3` and
  :math:`\lambda_4` in these models and in ``HGTHDMIIMSSMBC`` were too
  small by a factor 2 (a mistake in Eq. (61) of `arXiv:1508.00576
  <https://arxiv.org/abs/1508.00576>`_), which only matters for small
  :math:`\tan\beta`.

* [commit XXXXXXXXX]: ``THDMIIMSSMBC`` and ``HTHDMIIMSSMBC`` at 2 loops
  (``LambdaLoopOrder = 2``): :math:`A_t` and :math:`\mu` are now the
  DR-bar parameters of the MSSM, as in ``HSSUSY`` and at 1 loop.
  Before, the 2-loop corrections assumed the MS-bar scheme.  For SUSY
  masses of 2 TeV the light Higgs mass changes by up to 0.06 GeV for
  :math:`\tan\beta = 20` and by up to about 0.6 GeV for
  :math:`\tan\beta = 1.5` and large negative :math:`A_t`.  The 2-loop
  correction now agrees with ``HSSUSY`` within 0.06 GeV if all Higgs
  bosons except the light one are heavy.  Also, the 2-loop corrections of
  :math:`\lambda_3`, :math:`\lambda_4` and :math:`\lambda_5` are now
  separately correct (before, only their sum), which affects the mass
  splitting of the heavy Higgs bosons.

* [commit XXXXXXXXX]: Matching to the MSSM at 2 loops
  (``LambdaLoopOrder = 2``): the :math:`O(\alpha_t^2\alpha_s)`
  corrections of the quartic Higgs couplings didn't fit the particle
  content below the SUSY scale.  ``LeptoSplitMSSM``, which has no
  gluino, used the formula for a light gluino, and the input parameter
  ``M3Input`` (``EXTPAR`` entry 3) had no effect.  It now uses the
  formula of ``HSSUSY``, which depends on ``M3Input``, so this parameter
  must be set to a non-zero value.  The light Higgs mass changes by
  +0.7 GeV for the example input and by -1.3 GeV for the opposite sign
  of :math:`A_t`.  ``HGTHDMIIMSSMBC``, which contains the gluino, used
  the formula for a heavy one; the effect is up to 0.3 GeV for SUSY
  masses of 2 TeV.  Also, the 1-loop conversion of the quartic
  couplings from the DR-bar to the MS-bar scheme was missing in
  ``HGTHDMIIMSSMBC``, which lowers the light Higgs mass by about 0.25
  GeV.

* [commit XXXXXXXXX]: Some errors in the functions of the Mathematica
  interface (all except ``FS<model>CallHiggsTools`` and
  ``FS<model>CallLilith``) terminated the Mathematica kernel.  Now every
  error gives a message ``FS<model><function>::error`` and the result
  ``$Failed``.  ``FS<model>CalculateSpectrum``, ``FS<model>ToSLHA`` and
  the ``FS<model>Get...`` functions gave ``$Failed`` without a message
  in the notebook before, e.g. for an unknown handle.  This holds also
  for an argument of the wrong type, e.g. ``FS<model>ToSLHA[foo]``,
  which gave a ``LibraryFunctionError`` before; a real number was
  rounded and used as handle.

* [commit XXXXXXXXX]: The SQLite database output
  (``--database-output-file=``, ``utils/scan-database.sh``) left out
  parameter points for which one of the values was not a number (NaN),
  with only an SQL error message on the screen.  These points are now
  written, with ``NULL`` for such values.  If the database file could not
  be opened (e.g. for lack of write permission), or if FlexibleSUSY was
  configured without SQLite, the spectrum generator crashed; it now
  prints an error message and continues.  Values read back from a
  database are no longer rounded to 15 digits.

* [commit XXXXXXXXX]: ``configure`` recognized the Fortran compiler only
  if ``--with-fc`` was literally ``gfortran...`` or ``ifort...``. With a
  path (``/usr/bin/gfortran``), a prefixed name or a wrapper
  (``mpifort``) the flags for thread-safe code and the Fortran run-time
  libraries were missing. The compiler is now identified by its version
  message, and Intel's ifx and LLVM's flang are recognized too.
  ``-fPIC`` is now also added to ``CXXFLAGS`` for shared libraries if
  the C++ compiler is given with its path.

* [commit XXXXXXXXX]: ``configure`` always linked ``libquadmath``
  together with LoopTools, which fails on platforms without this
  library. It is now only linked if LoopTools uses it.

* [commit XXXXXXXXX]: In models with Majorana neutrinos (e.g.
  ``GrimusNeufeld``, ``BLSM``, ``MSSMRHN``) the SLHA output contained the
  imaginary part of the neutrino mixing matrix (e.g. ``IMUn``) without
  its real part (``Un``) when the SM masses weren't calculated
  (``FlexibleSUSY[3] = 0``) and the Majorana masses were forced to be
  positive (``FlexibleSUSY[16] = 1``) or the mixing was complex.  Now
  both blocks are written only if the SM masses are calculated, as for
  the other SM mixing matrices.

* [commit XXXXXXXXX]: Several model file settings that no shipped model
  uses gave wrong code, code that doesn't compile, or were ignored:

  - Elements of vectors and matrices (e.g. ``Yu[3,3]``) in
    ``MatchingScaleInput``, ``EWSBInitialGuess`` and
    ``TreeLevelEWSBSolution``, and those of input parameters in
    ``EWSBSubstitutions``, ``ExtraSLHAOutputBlocks`` and the boundary
    conditions of the semi-analytic solver referred to the next element
    (index too large by 1, for the last one outside of the matrix), or
    the code generation stopped.
  - ``LHInput[p]`` didn't work in ``MatchingScaleInput``, nor in
    ``InitialGuessAtSUSYScale`` for parameters that aren't read with
    ``LHInput`` elsewhere.
  - With the semi-analytic solver, soft-breaking parameters fixed in
    ``LowScaleInput`` gave code that doesn't compile.
  - In the Mathematica interface, input parameters with three indices
    were filled with wrong elements (``[[i,j,i]]`` instead of
    ``[[i,j,k]]``).
  - Entries with three indices in ``ExtraSLHAOutputBlocks`` were left out
    of the output.
  - ``UseSMYukawa2Loop`` and ``UseMSSMYukawa2Loop`` switched on together
    gave code that doesn't compile.

  The code generation now stops with an error if
  ``FSAuxiliaryParameterInfo`` has a wrong format, or if both
  ``TwoScaleSolver`` and ``ShootingSolver`` are chosen for a
  ``FlexibleEFTHiggs`` model (one silently overwrote the matching code of
  the other).

* [commit XXXXXXXXX]: ``RGIntegrate`` (``meta/RGIntegrator.m``) lost the
  factor :math:`\log(Q_1/Q_2)` of terms with a constant logarithm in the
  beta function, and terms of higher order if the beta functions were
  given at different loop orders.

* [commit XXXXXXXXX]: ``flexiblesusy-config`` didn't know the options
  ``--gm2calcflags`` and ``--gm2calclibs`` listed in its help, and
  ``--cppflags`` and ``--compile-cmd`` lacked the include directories of
  COLLIER and LoopTools. New options: ``--enable-collier``,
  ``--enable-lilith``, ``--lilithflags``, ``--pythonflags`` and
  ``--pythonlibs``.

* [commit XXXXXXXXX]: Fixes in the helper scripts:
  ``utils/scan-slha.sh`` and ``utils/scan-database.sh`` accept matrix
  elements in the scan range (``--scan-range=Yu[3:3]=1~2:10``) and 0
  steps, and report an invalid scan range;
  ``utils/print_slha_block.awk`` and ``utils/scan-slha.sh`` no longer
  take decay tables for a part of the block before them;
  ``utils/slha_sort_blocks.sh`` prints blocks that occur several times
  only once, and the decay tables at the end; ``install-sarah --force``
  works if SARAH is already installed, and the default version is SARAH
  4.15.5; ``examples/new-observable/make-observable`` with an unknown
  argument prints its usage instead of changing files, which triggered
  the code generation of all models; ``make install-src`` stops if a
  file can't be installed.

* [commit XXXXXXXXX]: ``configure`` failed with ``sed: unterminated `s'
  command`` if ``python3-config`` returned two different include
  directories. ``configure`` now also prefers ``python3-config`` to the
  ``python3.x-config`` it finds first, and searches only the directories
  in ``$PATH``, not their subdirectories.

* [commit XXXXXXXXX]: The sign of the gluino mass parameter :math:`M_3`
  was ignored in the higher-order SUSY-QCD corrections of the MSSM and
  NMSSM and their extensions: the 2- and 3-loop corrections to the Higgs
  masses (including Himalaya) and the 2-loop corrections to the top and
  bottom Yukawa couplings and to :math:`\alpha_s`
  (``UseHiggs2LoopMSSM``, ``UseHiggs2LoopNMSSM``, ``UseHiggs3LoopMSSM``,
  ``UseHiggs3LoopNMSSM``, ``UseMSSMYukawa2Loop``,
  ``UseMSSMAlphaS2Loop``).  Results for :math:`M_3 < 0` were wrong: at
  points with TeV-scale squarks and large stop mixing the lightest Higgs
  mass was off by 0.5-4 GeV.  Results for :math:`M_3 > 0` don't change.
  In models with complex parameters (``cCMSSM``, ``complexMSSM``) these
  corrections still don't include CP phases; they now use the sign of
  the real part of :math:`M_3`.  In ``HSSUSY`` the 3-loop correction from
  Himalaya failed for ``M3Input < 0``.

* [commit XXXXXXXXX]: FlexibleDecay:

  - The program ``run_decays_<M>.x`` ignored the block
    ``FlexibleSUSYInput`` (e.g. :math:`\alpha_\text{em}(0)` in
    h -> gamma gamma), calculated decays for a spectrum with problems
    (e.g. tachyons) and always asked for COLLIER, also if another loop
    library was chosen or COLLIER wasn't configured.  It now gives the
    same decays as ``run_<M>.x``, reports problems of the spectrum in
    ``SPINFO`` and in its exit status, and stops with a message if the
    input can't be read.  If the chosen loop library can't calculate the
    loop-induced decays, it uses COLLIER or LoopTools if available.
  - ``FlexibleDecay[2]`` accepted values above 99 (e.g. 141), of which
    only the last two digits were used.  They are now an error.

* [commit XXXXXXXXX]: In models with the 3-loop Higgs mass corrections
  from Himalaya (e.g. ``NUHMSSMNoFVHimalaya``), the masses of the Higgs
  bosons were occasionally wrong when FlexibleSUSY ran with threads (the
  default): in about 1 of 2000 runs with the same input the output
  differed.  FlexibleSUSY and Himalaya contain the same 2-loop routines
  and could overwrite each other's intermediate results.  The routines
  in FlexibleSUSY now have their own names.  C++ code that calls the
  functions in ``mssm_twoloophiggs.h`` directly must use the new names,
  e.g. ``ddshiggsfs_`` instead of ``ddshiggs_``.

* [commit XXXXXXXXX]: ``HSSUSY`` (and ``HSSUSYNoMomIt``) with the matching
  scale ``Qmatch`` set and ``LambdaLoopOrder = 1`` found no spectrum when
  :math:`M_1 = -\mu` or :math:`M_2 = -\mu`, e.g. for :math:`M_1 = M_2 =
  -\mu`: derivatives of the threshold loop functions were infinite or not
  a number there.  For :math:`M_1`, :math:`M_2` and :math:`\mu` within a
  few per mille of each other they were inaccurate (up to about 0.1 MeV
  in the Higgs mass at a 2 TeV point).  Results without ``Qmatch`` don't
  change.

* [commit XXXXXXXXX]: The threshold loop function F9, used in the matching
  of the quartic Higgs coupling to the MSSM (e.g. in ``HSSUSY``), was
  wrong by up to a few percent for extreme mass ratios: one stop mass
  parameter within 1% of :math:`|M_3|` and the other one more than 100
  times smaller, or both more than 10000 times smaller than :math:`|M_3|`.
  F6 was wrong by about :math:`10^{-8}` for nearly equal masses.  F8 was
  infinite for one argument equal to 0 and the other one below
  :math:`10^{-5}`, and wrong by about :math:`10^{-6}` for one mass ratio
  within 1% of 1 and the other one below 0.01.  The Higgs mass doesn't
  change for realistic spectra.

* [commit XXXXXXXXX]: ``HSSUSY`` gave no spectrum for a negative gluino
  mass parameter (``M3Input < 0``) when :math:`|M_3|` and both stop mass
  parameters were equal, and with ``DeltaOS = 1`` also when only one of
  them was equal to :math:`|M_3|`.  With the options for the uncertainty
  estimate the Higgs mass was wrong for ``M3Input < 0``: with
  ``DeltaYt = 1`` and ``LambdaLoopOrder = 1`` by about 0.6 GeV at
  TeV-scale points.  Results for ``M3Input > 0`` don't change.

* [commit XXXXXXXXX]: The 2-loop correction
  :math:`O(\alpha_b\alpha_s)` to the quartic Higgs coupling in ``HSSUSY``
  was calculated with the formulas for equal sbottom masses when the two
  stop mass parameters were equal, even if the right-handed sbottom mass
  parameter was different.  The Higgs mass changes by a few MeV at such
  points for large :math:`\tan\beta`.

* [commit XXXXXXXXX]: When the code generation stopped with an error in
  a step that runs on parallel Wolfram subkernels (the decays and the
  C++ vertices), it didn't end but repeated that step on new subkernels
  without end, printing licence errors ("Invalid password") once all
  subkernel licences were taken.  It now stops with the error message
  and a message naming the failed step.  An error while the subkernels
  were set up, or in the subkernel that runs FeynArts and FormCalc for
  the ``BrLTo3L``, ``LToLConversion`` and ``BrDLToDL`` observables, was
  ignored, and the code generation went on without the result of that
  step; it now stops in the same way.

* [commit XXXXXXXXX]: ``FS<model>ToSLHA`` of the Mathematica interface
  and ``run_cmd_line_<model>.x`` wrote the masses, mixings and running
  parameters of points where the solver didn't converge as if they were
  valid, and ``FS<model>ToSLHA`` didn't list the missing convergence in
  the ``SPINFO`` block (in models with FlexibleEFTHiggs also the
  problems of the effective theory).  Now the problem is listed
  (``SPINFO`` entry 4) and the spectrum is only written if the output is
  forced (``FlexibleSUSY[12] = 1``), as ``run_<model>.x`` does.

* [commit XXXXXXXXX]: Outputs of decays that weren't calculated and of
  points with an invalid spectrum (e.g. with tachyons or without
  convergence) were corrected:

  - ``run_<model>.x`` and ``run_cmd_line_<model>.x`` (for points with an
    invalid spectrum) and ``FS<model>ToSLHA`` of the Mathematica
    interface (also for valid points, if ``FS<model>CalculateDecays``
    hadn't been called) wrote ``DECAY`` blocks with a total width of 0,
    as if the particles were stable.  Now the ``DECAY`` blocks and ``DCINFO`` are only written if
    the decays were calculated.
  - ``FS<model>CalculateDecays`` tried to calculate the decays of points
    with an invalid spectrum, and usually failed with an unrelated error
    (e.g. "Down-type quark cannot be massless").  Now it gives an error
    with the problems of the spectrum and returns ``$Failed``, unless the
    output is forced (``forceOutput -> 1``).
  - ``FS<model>ToSLHA`` wrote the block ``FlexibleSUSYUnitarity`` of such
    points without a spectrum.  Now it is only written if the output is
    forced, as in ``run_<model>.x``.

* [commit XXXXXXXXX]: ``FS<model>ToSLHA`` of the Mathematica interface
  left out the block ``FlexibleSUSYUnitarity`` after
  ``FS<model>CalculateUnitarity``, unless
  ``FS<model>CalculateObservables`` had been called too.  Now
  ``FS<model>CalculateUnitarity`` is enough.

* [commit XXXXXXXXX]: Mathematica interface:

  - If the SM or BSM pole masses were switched off
    (``calculateStandardModelMasses -> 0`` is the default),
    ``FS<model>CalculateDecays`` discarded the observables and unitarity
    constraints calculated before, so ``FS<model>ToSLHA`` wrote
    observables equal to 0 and no block ``FlexibleSUSYUnitarity``.  Now
    they are kept.
  - In the same case, ``FS<model>CalculateDecays`` switched
    ``calcNormalizedEffC -> 1`` on in the handle.  Now it leaves the
    FlexibleDecay settings unchanged.  Scripts that call
    ``FS<model>CalculateNormalizedEffectiveCouplings`` must set
    ``fdSettings -> {calcNormalizedEffC -> 1}`` (or ``callHiggsTools``,
    ``callLilith``) themselves, as was already necessary with the pole
    masses switched on.
  - ``FS<model>CalculateObservables`` and ``FS<model>CalculateUnitarity``
    calculated results for points with an invalid spectrum without any
    error.  Now they give an error with the problems of the spectrum and
    return ``$Failed``, unless the output is forced (``forceOutput ->
    1``), as ``FS<model>CalculateDecays`` does.
  - The example script ``run_<model>.m`` of models with decays switches the
    SM pole masses on, so that the spectrum is calculated only once.

* [commit XXXXXXXXX]: With the normalized effective Higgs couplings,
  HiggsTools or Lilith switched on, models whose SM fermion fields
  contain BSM particles (e.g. the charginos in munuSSM, vector-like
  leptons) printed a warning "trying to add an unknown decay channel"
  for every decay of a Higgs boson into such a particle (165 warnings
  at the munuSSM example point), and so did quark flavour violating
  decays such as h -> b s.  These decays are counted as undetected, as
  before, now without a warning.  The warning remains for any other
  channel, as it points to an error in FlexibleSUSY.

* [commit XXXXXXXXX]: With ``FlexibleSUSY[23] = 0`` (no pole masses of the
  BSM particles, as in the example inputs of the FlexibleEFTHiggs models)
  and the decays switched off, the SLHA output listed the BSM particles
  with a mass of zero and mixing matrices filled with zeros.  They are
  now left out, as those of the SM particles with ``FlexibleSUSY[3] =
  0``.  The mass of the W boson is still written, and so are the Higgs
  masses that are calculated nevertheless (the SM-like one in
  FlexibleEFTHiggs models, and all of them for the W mass prediction).
  In models with a Z' boson that mixes with the photon and the Z boson,
  the masses of the photon and the Z boson are now written only with
  ``FlexibleSUSY[3] = 1``.

* [commit XXXXXXXXX]: With ``FlexibleDecay[6] = 1`` (normalized
  effective couplings) and ``FlexibleDecay[5] = 0`` (no
  ``EFFHIGGSCOUPLINGS`` block), and neither HiggsTools nor Lilith
  called, the SM Higgs width in the block
  ``NORMALIZEDEFFHIGGSCOUPLINGS`` (entry ``25 0 0``) was written as 0.
  The normalized couplings themselves were right.  In the Mathematica
  interface, a handle opened with ``calcNormalizedEffC -> 1`` but
  without ``callHiggsTools -> 1`` or ``callLilith -> 1`` passed no
  invisible width (Higgs decays into two lightest neutral BSM
  particles) to ``FS<Model>CallHiggsTools`` and ``FS<Model>CallLilith``,
  which counted it as undetected instead.

* [commit XXXXXXXXX]: A scale determined by a condition in the model
  file (e.g. the GUT scale from ``g1 == g2`` in ``HighScale``) could
  be reset to its first guess (``HighScaleFirstGuess``) when an
  unrelated numerical over- or underflow had happened earlier in the
  calculation.  The spectrum was then calculated with the boundary
  conditions at the first guess instead of at the scale defined in the
  model file.  This was seen in the semi-analytic solver: at the
  ``CMSSMSemiAnalytic`` example point with precision 1e-8 the GUT scale
  was 2e16 GeV instead of 1.998e16 GeV, and the soft mass
  :math:`m_0^2` 1% too large; at precision 1e-4 the outputs changed by
  up to 0.1% in a scan.  A scale that comes out as not-a-number (e.g.
  for equal beta functions in the condition) is now also reset to the
  first guess.

* [commit XXXXXXXXX]: Models with the semi-analytic solver
  (``CMSSMSemiAnalytic``, ``CE6SSM``, ...) converged to a slightly
  wrong solution: in every iteration the soft-breaking parameters
  started from an RG running at a precision of only 10%, and the
  final result kept part of that error, whatever the precision goal
  (``FlexibleSUSY[0]``).  At the shipped points of CMSSMSemiAnalytic
  and CE6SSM, masses and the boundary values determined by the EWSB
  conditions were off by up to 5e-4 and 7e-4 (CE6SSM: a_mu by
  1e-4).  They now converge to the solution within the precision
  goal, and the solver is about 20% faster.

* [commit XXXXXXXXX]: The 2-loop correction of O(G_F^2 m_t^4) to the
  weak mixing angle (``FlexibleSUSY[7] = 2``) was evaluated with the
  Higgs to top mass ratio m_h/m_t instead of its square.  In the SM
  and in the CMSSM g_2 changes by 1e-5 to 2e-5 and m_h by about 1 MeV.
  The effect is larger with a further neutral Higgs boson of about
  300-400 GeV with a large top Yukawa coupling, for which the
  correction was discontinuous in the Higgs mass: up to 3e-4 in g_2
  and 40 MeV in m_h (THDMII at tan(beta) = 1).  The predicted W boson
  mass doesn't change noticeably.

* [commit XXXXXXXXX]: Models with CP violation in the Higgs sector
  (CMSSMCPV, CMSSMCPVSemiAnalytic, MSSMCPV, NMSSMCPV): the neutral
  Goldstone boson was used in place of the lightest Higgs boson in the
  calculation of the weak mixing angle and of the W boson pole mass.
  The predicted M_W was about 13 MeV too large (CMSSMCPV with m_h = 111
  GeV), g_2 changes by 0.02% and m_h by about -8 MeV.  Without CP
  violating phases the CMSSMCPV now gives the same M_W, gauge couplings
  and Higgs mass as the CMSSM.

* [commit XXXXXXXXX]: ``install-sarah`` failed with an unclear error
  when hepforge.org sent a page that checks for a web browser instead
  of the SARAH tarball.  It now says so, and the new option
  ``--tarball=<file>`` installs a tarball downloaded in a browser.  It
  also uses ``curl`` when ``wget`` is missing, and reuses an intact
  tarball left from an earlier run.

* [commit XXXXXXXXX]: The 1-loop self-energies of complex scalars
  missed diagrams, or counted some of them with half their weight,
  when a complex neutral scalar runs in the loop.  This concerns the
  R-Higgs bosons of the models based on SARAH's MRSSM (MRSSM, MRSSM2,
  MRSSM2CKM, MRSSMEFTHiggs): the pole masses of the right-handed
  third-generation squarks and sleptons lacked the loop with the
  R-Higgs, and those of the R-Higgs bosons had half the sfermion
  loops.  At the MRSSM2 benchmark point (``LesHouches.in.MRSSM2``) the
  right-handed stop moves by +0.65 GeV and an R-Higgs by -1.06 GeV;
  the shifts grow with mu_u^2 and mu_d^2.

* [commit XXXXXXXXX]: GrimusNeufeld: the Higgs VEV v was fixed to
  246.22 GeV at the low scale instead of being determined from M_Z and
  the gauge couplings, as in the other models.  The calculated W and Z
  pole masses therefore differed from their inputs by up to 1.5%
  (e.g. M_Z = 90.0 GeV instead of 91.19 GeV with 1-loop threshold
  corrections), and everything that depends on v was shifted too: the
  Yukawa couplings, the Higgs masses (by up to 2%) and the lepton
  flavour violating rates (by up to 4%).  With 1-loop threshold
  corrections (``FlexibleSUSY[7] = 1``) the Z pole mass now agrees with
  its input to better than 0.1%.

* [commit XXXXXXXXX]: On Debian, Ubuntu and their derivatives without
  the ``lsb-release`` package (minimal installations, containers, WSL),
  ``configure`` didn't look for libraries in ``/usr/lib/<arch>-linux-gnu``,
  so it didn't find e.g. the Boost.Test library and the tests couldn't be
  built unless ``--with-boost-libdir=`` was given.  It also stopped when
  ``dpkg-dev`` wasn't installed.  Now it recognizes these systems from
  ``/etc/os-release`` and takes the library directory from
  ``dpkg-architecture`` or, without ``dpkg-dev``, from the compiler.

* [commit XXXXXXXXX]: ``configure`` didn't find the headers of GM2Calc,
  HiggsTools and Himalaya in the default directories (``/usr/include``,
  ``/usr/local/include`` and those in ``CPATH`` and
  ``CPLUS_INCLUDE_PATH``), only in the directory given with
  ``--with-gm2calc-incdir=`` etc.  Installed system-wide, these
  libraries were therefore silently disabled, or ``configure`` stopped
  with an error if they were requested, e.g. with ``--enable-gm2calc``.
  Now they are found and used automatically; ``--disable-gm2calc``,
  ``--disable-higgstools`` and ``--disable-himalaya`` switch them off
  (``--disable-higgstools`` had no effect before if
  ``--with-higgstools-incdir=`` and ``--with-higgstools-libdir=`` were
  given).

* [commit XXXXXXXXX]: ``configure`` and ``--build-info`` showed
  Eigen 5 as version 3.5.0 (Eigen 5 changed its version numbering).

* [commit XXXXXXXXX]: ``install-sarah`` took a Mathematica kernel that
  got no licence (all licensed kernels in use, e.g. by another session
  or a code generation, or a kernel not activated yet) or that crashed
  for "SARAH is not installed", and installed SARAH again, adding a
  second entry to ``init.m``.  Now it stops with an error that says
  why it couldn't check.

* [commit XXXXXXXXX]: FlexibleDecay: in loop-induced decays of a scalar
  into two vector bosons (e.g. ``H+ -> W+ gamma`` in two-Higgs-doublet
  models), the coefficient of the metric tensor ``g^{mu nu}`` was wrong
  and depended on the UV regulator, because the tadpole diagrams were
  missing (the decays use the tree-level vacuum, where the 1-loop
  tadpoles don't vanish).  Widths into a photon or a gluon don't use this
  coefficient and are unchanged, but the Ward-identity check in
  ``DCINFO`` does: in THDMII it reported ``Hm(2) -> VP VWm`` as violated
  by a factor of about 6 even with tree-level masses; now it holds to
  1e-14 there, and the warning remains only for the higher-order effect
  of loop-level pole masses (11% at the default point).  Widths of
  loop-induced decays into two massive vectors can change.  In models
  with two U(1) factors (e.g. the B-L SM) the same coefficient of
  ``h -> gamma Z`` was NaN (a vertex that vanishes by gauge invariance,
  but not numerically, times a singular propagator); the width wasn't
  affected.

* [commit XXXXXXXXX]: In models with the semi-analytic solver (e.g.
  CMSSMSemiAnalytic, CE6SSM, SMSemiAnalytic,
  THDMIIEWSBAtMZSemiAnalytic), the W pole mass in the output (``MASS``
  entry 24, and the W mass in the Mathematica interface) was the input
  value of ``SMINPUTS`` instead of the value predicted by the model,
  which the two-scale solver gives and which is used in the calculation
  of the weak mixing angle (e.g. 80.385 GeV instead of 80.354 GeV in
  SMSemiAnalytic; 7-150 MeV at the test points of the shipped models).
  The rest of the spectrum is not affected.  In models where the W mass
  is an input (``FSWeakMixingAngleInput = FSMassW``), the output is now
  the W pole mass recalculated from the model parameters, as with the
  two-scale solver, instead of the input value.

* [commit XXXXXXXXX]: For SARAH models that exist both in
  FlexibleSUSY's ``sarah/`` directory and in SARAH's ``Models/``
  directory (``THDM`` and ``THDM-II`` with SARAH 4.15.5, used by
  THDMII and THDMIIMSSMBC), ``make`` tracked the changes of SARAH's
  copy, while SARAH reads FlexibleSUSY's.  A change of the model files
  in ``sarah/`` therefore didn't regenerate these models.  Run ``configure`` again to
  get the fix in an existing build.

* [commit XXXXXXXXX]: In the Mathematica interface,
  ``FS<model>CallHiggsTools`` and ``FS<model>CallLilith`` gave wrong
  results without a warning if
  ``FS<model>CalculateNormalizedEffectiveCouplings`` hadn't been called
  after the spectrum: HiggsTools and Lilith then got no Higgs bosons
  (e.g. a HiggsSignals chi^2 of 1322 instead of 152 in the SM, no
  HiggsBounds limits and no Lilith result).  After a second
  ``FS<model>CalculateDecays``, they used the couplings of the previous
  decays.  The same happened, also with
  ``FS<model>CalculateNormalizedEffectiveCouplings``, when the decays
  were calculated without ``callHiggsTools``, ``callLilith`` or
  ``calcNormalizedEffC`` in ``fdSettings`` (the default).  These
  functions now give an error that names the missing setting, and
  ``FS<model>CallHiggsTools`` and ``FS<model>CallLilith`` calculate the
  normalized effective couplings of the current decays if needed.

* [commit XXXXXXXXX]: In the FlavorAligned2HDM model, the input
  ``M122IN`` (``MINPAR`` entry 8) had no effect: m_{12}^2 was set to an
  extra input ``M122Input`` (``HMIXIN`` entry 22, 0 by default) after
  the EWSB conditions had been solved with the given ``M122IN``, so the
  spectrum was calculated from parameters that don't satisfy the EWSB
  conditions.  At the shipped point the charged Higgs mass was 189 GeV
  instead of 214 GeV.  The same happens in any user model with
  ``OnlyLowEnergyFlexibleSUSY = True`` that sets the real and imaginary
  parts of a parameter in different constraints (e.g. ``Re[M122]`` as an
  input and ``Im[M122]`` by the EWSB).

* [commit XXXXXXXXX]: The Wilson coefficients of l -> 3l' (``BrLTo3L``)
  and mu -> e conversion (``LToLConversion``),
  requested in the blocks ``FWCOEF`` or ``IMFWCOEF`` of the model file,
  were written with wrong lepton codes: mu -> e as ``1315`` (mu tau)
  instead of ``1113``, the pair e e of mu -> 3e as ``1313`` instead of
  ``1111``, and keys with tau leptons were malformed.  The values were
  right; the block ``FlexibleSUSYLowEnergy`` wasn't affected.

* [commit XXXXXXXXX]: In models with coloured particles that couple to
  leptons, such as leptoquark models (S3, ScalarLeptoquarks), the loops
  of these particles in the vertex and box corrections to muon decay,
  which enter the W mass and the electroweak couplings determined from
  G_F, were a factor 3 (the number of colours) too small.  The W mass
  of S3 with a top-muon leptoquark coupling of 1 changes by -0.045 GeV
  for a leptoquark mass of 300 GeV, and by less for heavier
  leptoquarks (the effect falls like m_t^2/M^2).  Models without such
  couplings (e.g. SM, THDM, MSSM, NMSSM) are not affected.

* [commit XXXXXXXXX]: The contribution of the one-loop diagram with the
  photon emitted from a charged vector boson (e.g. the W) to the dipole
  form factors had the wrong sign in its part proportional to the mass of
  the fermion in the loop.  This part is only non-zero when the fermion in
  the loop couples to the vector boson with both chiralities, for example
  a heavy neutral lepton mixed with vector-like leptons or neutralinos
  mixed with neutrinos.  It affects a_l, the EDMs, BR(l -> l' gamma)
  and, through the dipole, mu -> e conversion and l -> 3l' in such
  models: in munuSSM (a_l) and in models with vector-like leptons, where
  BR(mu -> e gamma) was up to about 1.8 times too large.  Models in which
  the W couples to left-handed fermions only (SM, THDM, MSSM, NMSSM,
  leptoquark models, ...) are not affected.

* [commit XXXXXXXXX]: A model file with ``ShootingSolver`` in
  ``FSBVPSolvers`` but without ``FlexibleEFTHiggs = True`` and
  ``OnlyLowEnergyFlexibleSUSY = True`` led to C++ code that doesn't
  compile ("use of undeclared identifier '$Failed'"), as the shooting
  solver is only implemented for such models.  The code generation now
  stops at the start with an error message saying so.

* [commit XXXXXXXXX]: The 2-loop beta functions of the soft-breaking scalar
  masses of SUSY models with complex parameters and flavour violation were
  not invariant under flavour rotations and rephasings of the quark and
  lepton fields, because one of the traces taken from SARAH contained the
  complex conjugates of the sfermion soft masses.  This affected the RG
  running at points with complex flavour-violating soft masses (e.g. in
  the MSSM, MSSMCPV or MRSSM2); at a generic such point the 2-loop beta
  functions of the soft masses changed by up to a few per cent.  Real
  parameters and flavour-diagonal Yukawa couplings are not affected.
  The correction is applied with SARAH up to version 4.15.5; with a newer
  SARAH that still writes these conjugates, the code generation warns and
  uses SARAH's traces as they are.

* [commit XXXXXXXXX]: In models with real parameters that set the
  Yukawa couplings from the CKM matrix of the input (``CKM`` in the
  model file, e.g. ``{Yu, Sqrt[2] MatMul[upQuarksDRbar, CKM] / v}`` in
  S3 and MRSSM2), the real part of the complex CKM matrix was
  used, which isn't unitary.  With the CP phase of the input (etabar =
  0.34 in the shipped inputs) the CKM matrix of the output had |V_ub| =
  2.2e-3 instead of 3.99e-3, and V_td was wrong too, which affects
  flavour observables with b -> d transitions and B_d mixing.  These
  models now use the real CKM matrix, with the phase delta replaced by
  0 or pi (with a warning), as for the PMNS matrix.

* [commit XXXXXXXXX]: Models SplitMSSM, SplitMSSMEFTHiggs, SMnoGUT,
  LeptoSplitMSSM, MDM and NSM (and the test model SMSU3): the charged
  Goldstone boson had electric charge -1 instead of +1.  In
  LeptoSplitMSSM the tree-level unitarity constraint therefore missed
  the scattering channels of the charged Goldstone with a slepton (e.g.
  h + sneutrino -> Goldstone + selectron); in the other models the
  results don't change.  The code generation now warns when a Goldstone
  boson's electric charge differs from that of its gauge boson.

* [commit XXXXXXXXX]: The example scan program ``scan_<model>.x``
  wrote the second and further problems of a parameter point on
  separate lines that weren't commented, so that the output table
  couldn't be read by plotting programs.  All problems and warnings of
  a point are now written in one comment at the end of its line.

* [commit XXXXXXXXX]: After an update of FlexibleSUSY, the code
  generation could fail for models whose SARAH output had been cached
  in ``Output/`` by an older version (e.g. ``Part::partd`` at "Creating
  class for model" or "Cannot get the name of fields Sd[gO1, gO2]" at
  "Converting self energies"), because the cached self-energies and
  vertex rules were reused although the newer version writes them
  differently.  They are now recalculated once when FlexibleSUSY's meta
  code or the SARAH version has changed since they were cached; the
  workaround of deleting ``Output/`` is no longer needed.

* [commit XXXXXXXXX]: The SLHA input file ``LesHouches.in.MDM`` shipped
  with the MDM model didn't set the mass parameter of the fermion
  quintuplet (``MINPAR`` entry 2, ``YcIN``), so the example point had
  a massless quintuplet; it contained an unused block ``YchiIN``
  instead.  The example now sets ``YcIN = 250`` (quintuplet pole mass
  about 450 GeV) and the unused block is removed.

* [commit XXXXXXXXX]: Mathematica crashed when it quit after the
  LibraryLink interfaces of two different models had been loaded into
  one kernel (``free(): double free detected``).  The LibraryLink
  libraries now keep their own copies of FlexibleSUSY's global data.
  Existing builds need ``./configure`` and a rebuild of the LibraryLink
  libraries.

* [commit XXXXXXXXX]: After each run of ``configure``, ``make``
  regenerated the code of the model MSSMMuBMu, although nothing had
  changed.  The same happened for any model whose ``FlexibleSUSY.m``
  doesn't end with a newline.  Models created before this fix need
  ``./createmodel -f`` once.

* [commit XXXXXXXXX]: MRSSM models (MRSSM, MRSSM2, MRSSM2CKM,
  MRSSMEFTHiggs): the 1-loop pole masses of the charginos Cha1 used a
  wrong chargino self-energy, which shifted them by up to a few 1e-4
  (0.14 GeV at the MRSSM2 benchmark point, 0.37 GeV at tan(beta) = 2).
  They now agree with SARAH's SPheno at identical parameters.  The other
  charginos Cha2 and all other models are not affected.

* [commit XXXXXXXXX]: The SLHA output contained only the real diagonal
  elements of a Yukawa coupling matrix that can't be diagonalized with
  the fermion mixing matrices, because the fermions mix with other
  particles or have no mixing matrix (e.g. the lepton Yukawa coupling of
  munuSSM, where the leptons mix with the charginos).  Off-diagonal
  elements were written as zeros and imaginary parts were lost.  The
  full matrix is now written, in the interaction basis.  This matters
  for models or boundary conditions with non-diagonal or complex
  couplings of this kind.  At the default point of munuSSM the couplings
  are diagonal, up to elements of about 1e-17 from the RG running.  In
  C++, ``get_Ye_slha()`` etc. return the matrix instead of the array of
  diagonal elements in such models.

* [commit XXXXXXXXX]: The SLHA output of UMSSM didn't contain the
  gauge couplings g1, g2, g3: they were written to the block ``gauge``,
  which was then replaced by the block ``GAUGE`` with the U(1)' coupling
  gp, because SLHA block names are case-insensitive.  A spectrum read
  back from such an output (``<Model>_slha_io::fill()``) therefore had
  vanishing gauge couplings.  All four couplings are now written to one
  block ``gauge``.  The same applies to every model whose parameters are
  assigned to SLHA blocks whose names differ only in case.

* [commit XXXXXXXXX]: FlexibleDecay with ``FlexibleDecay[4] = 1``
  (single off-shell decays h -> V V*): the width of h -> ZZ or h -> WW
  of a Higgs boson was set to zero, with a warning, when a pair of BSM
  particles that the Z or W boson couples to was lighter than m_h - m_V
  (e.g. light neutralinos).  The width is now calculated, with the SM
  decays of the off-shell boson, as with ``FlexibleDecay[4] = 2`` (the
  default); decays into a vector boson and a BSM pair are three-body
  decays of their own.

* [commit XXXXXXXXX]: A model with a field named ``FA``, ``FB``, ...,
  ``FO`` (e.g. a heavy neutral lepton ``FN``) didn't compile when it
  calculated an anomalous magnetic moment, an electric dipole moment
  or a lepton flavour violating observable (l -> l' gamma, l -> 3l,
  mu -> e conversion), because these names clashed with loop functions
  of FlexibleSUSY.

* [commit XXXXXXXXX]: The tree-level branching ratios of lepton
  decays into three leptons of the same flavour (``BrLTo3L`` with
  loop level 0, e.g. ``BrLTo3L[Fe, 2 -> {1, 1, 1}, All, 0]`` for
  mu -> 3e) were 4 times too large.  Decays into leptons of different
  flavours and the one-loop branching ratios (loop level 1) were
  correct.

* [commit XXXXXXXXX]: In models whose up-type Yukawa couplings mix the
  quark flavours, such as the models with a CKM matrix in the Yukawa
  couplings (CMSSMCKM, MRSSM2CKM, S3), the QCD corrections to the top
  pole mass were partly applied to the wrong combination of up-type
  quarks.  The up-quark pole masses (with ``FlexibleSUSY[3] = 1``)
  and especially the pole mixing matrices of the up-type quarks
  (``UULMIX``, ``UURMIX``) were affected: at the CMSSMCKM example
  point, the top pole mass changes by 7 MeV at 1-loop order, and the
  mixing matrices change by up to 1.3e-3 (absolute), mostly at
  2-loop order.  Since the fix, the 2-loop QCD corrections leave the
  mixing matrices unchanged, as they should.  Models without quark
  flavour mixing aren't affected.

* [commit XXXXXXXXX]: In the C++ interface, the parameter classes of
  a model (``<Model>_susy_parameters``, ``<Model>_soft_parameters`` and
  so the model class) reported 0 from ``get_number_of_parameters()``
  after ``clear()``, which the spectrum generators call before solving
  the model.  Code that sized a vector by this number after a spectrum
  calculation thus got an empty vector, while ``get()`` returned all
  parameters.  The spectrum generator results weren't affected.  The
  number of parameters is now kept by ``clear()``.

* [commit XXXXXXXXX]: In models with complex quark mixing
  matrices (e.g. CMSSMCKM), the CKM matrix of the SLHA output and the
  quark mixings in the super-CKM basis had a numerical noise of up to
  about 1e-7 when the CKM phase delta is close to 0 or pi: e.g. for a
  real CKM input (``VCKMIN`` with etabar = 0) the block ``IMVCKM``
  contained values of order 1e-8 instead of 0, and for delta = 1e-6
  the CKM matrix was off by 2e-6.  The CKM matrix is now brought to
  the PDG convention to machine precision for every delta.  Other
  results change only within the precision of the calculation.

* [commit XXXXXXXXX]: In models with complex parameters whose SARAH
  model declares the charged Higgs mixing matrix ZP real (e.g.
  CMSSMCKM, and the models based on SARAH's MSSM or NMSSM without
  CP violation), ZP was stored as a complex matrix, although the
  couplings of these models are only valid for a real ZP.  Its rows
  could thus get arbitrary complex phases, which change observables
  such as b -> s gamma.  In the shipped models the imaginary part of
  ZP was tiny (below 1e-8, from the CKM phase in the loop corrections
  to the pole masses), so the results change only in the last digits.
  ZP is now real and is calculated from the real part of the charged
  Higgs mass matrix; the block ``IMCHARGEMIX`` is no longer written.
  If the mass matrix has a non-negligible imaginary part, which these
  models can't describe, the point gets the warning "imprecise MHpm".

* [commit XXXXXXXXX]: FlexibleEFTHiggs models (e.g. SMEFTHiggs,
  MSSMEFTHiggs, NMSSMEFTHiggs) listed in ``SPINFO`` some problems
  twice, e.g. an error of the SM input parameters (alpha_s(MZ) = 3) or
  a non-perturbative RG running.  Each problem is now listed once.

* [commit XXXXXXXXX]: ``BrLTo3L`` and ``LToLConversion`` left out the
  one-loop Z, Higgs and other vector and scalar penguins whose loop
  contains a field of the external lepton type.  They contribute when
  charged leptons have flavour-violating couplings to neutral bosons
  (e.g. a second Higgs doublet with flavour-violating Yukawa couplings,
  where the effect is below 1e-3 of the rate) and, at the leading order,
  in models that put the charged leptons and other charged fermions into
  one field (e.g. charginos in models with R-parity violation, or
  vector-like leptons).  In the shipped models these diagrams vanish, so
  their results don't change.

* [commit XXXXXXXXX]: Lilith (``FlexibleDecay[8] = 1``) failed with
  "KeyError: 'VBF13'", and no Lilith output was written, when a Higgs
  boson in the mass window 123-128 GeV that isn't CP-even had equal
  couplings to W and Z bosons: e.g. a CP-odd state, or the SM-like
  Higgs boson of a CP-violating model (MSSMCPV, NMSSMCPV, ...).  The
  two couplings are now passed to Lilith 1e-6 apart, which changes the
  likelihood by a negligible amount.

* [commit XXXXXXXXX]: Lilith (``FlexibleDecay[8] = 1``): the SM reference
  likelihood, from which the p-values are calculated, depended on the
  order of the Higgs bosons in the mass window 123-128 GeV when they
  had different CP properties (by about 2e-7), and its coupling to Z
  bosons was 1e-5 too large.  It is now always calculated for the SM
  Higgs boson, which changes it by about 5e-4.

* [commit XXXXXXXXX]: Models based on the same SARAH model share
  SARAH's cached beta functions.  When a model with
  ``FSRGELoopOrder = 1`` was generated before a model with 2-loop beta
  functions (the default), the second model got beta functions without
  their 2-loop terms; generated in the other order, the first model got
  2-loop terms it hadn't asked for.  The beta functions are now
  recalculated when the cached ones have a lower loop order than
  needed, and the 2-loop terms are left out of models with
  ``FSRGELoopOrder = 1``.  None of the shipped models uses
  ``FSRGELoopOrder = 1``.

* [commit XXXXXXXXX]: When the iteration that determines the Standard
  Model parameters at MZ from the ``SMINPUTS`` did not converge (e.g.
  for an unphysical alpha_s(MZ) = 30), the spectrum generator wrote an
  all-zero spectrum, no problem in ``SPINFO`` and exited with status 0.
  The point is now flagged as a problem ("exception thrown" with the
  reason) and the exit status is non-zero.

* [commit XXXXXXXXX]: An input ``Sign[p]`` of an EWSB output parameter
  that is determined numerically (no analytic solution of the EWSB
  equations) was ignored, e.g. the sign of vS (``MINPAR`` entry 4) in
  CNMSSM: both signs gave the same output, and the sign of vS
  (and so of mu_eff) was set by the initial guess.  The numerical EWSB
  solvers now start with the requested sign and reject solutions with
  the other sign; if no solution with the requested sign is found, the
  point is flagged with "no ewsb".  In addition, ``Sign[p]`` in the
  constraints and initial guesses of a model file now means the input
  ``Sign[p]``; before, it was the sign of the current value of the
  parameter p.

* [commit XXXXXXXXX]: CNMSSM missed valid points: its EWSB equations
  have several solutions, and the fixed initial guess (kappa = 0.1,
  vS = 1000 GeV, m0^2 = MZ^2) led to the valid one only at few points.
  At the other points the spectrum was reported with tachyons,
  non-perturbative kappa or no convergence, so scans discarded valid
  points (e.g. on a grid of 180 points with 30 valid solutions, the
  old guess found 2).  The initial guess is now scaled to the inputs
  (vS = Sign[vS] sqrt(2) m12/|lambda|, kappa = lambda/3,
  m0^2 = m12^2) and finds 26 of the 30.

* [commit XXXXXXXXX]: l -> 3l' (``BrLTo3L``) and mu -> e conversion
  (``LToLConversion``) at one loop left out every box diagram with a
  charged lepton, or (in the conversion) a quark of the same type as the
  nucleon's quark, in the loop.  In leptoquark models this removed the
  boxes with a Z boson and a leptoquark and part of the boxes with two
  leptoquarks: in the S3 leptoquark model with couplings to the first
  generation, the one-loop conversion rate was 40% too small.  Boxes
  with charged leptons and a neutral scalar with flavour-violating
  couplings (general two-Higgs-doublet models) were missing too.  They
  are now included, and agree with an independent calculation; models
  without such couplings (e.g. MSSM, GrimusNeufeld) don't change.

* [commit XXXXXXXXX]: in models whose SARAH model has a real field
  named like a FeynArts field class (``S``, ``F``, ``V``, ``U``,
  ``T``), such as the real singlet ``S`` of the shipped
  ScalarLeptoquarks, the observables calculated with NPointFunctions
  (``BrLTo3L``, ``LToLConversion``, ``BrDLToDL``) were wrong without
  any warning: in ScalarLeptoquarks the leptoquark contributions were
  missing entirely (tree-level mu -> e conversion rate 0, at one loop
  only the photon penguin).  These observables are now correct, also
  when the model was generated before: the FeynArts model file is
  written again.  Models without these observables, including the
  shipped ScalarLeptoquarks model file, are not affected.

* [commit XXXXXXXXX]: l -> l' gamma (``BrLToLGamma``), l -> 3l'
  (``BrLTo3L``) and l -> l' conversion (``LToLConversion``) solved the
  electroweak symmetry breaking conditions again, with loop tadpoles, at
  the scale of their calculation (the mass of the lightest charged BSM
  particle), and used the result in the tree-level masses of their loop
  diagrams.  In models whose EWSB output parameters are not the soft
  Higgs masses, e.g. the MSSM with mu and B mu as output, this changed
  mu (by 0.3% at an MSSM test point) and with it the chargino,
  neutralino and sfermion masses, so these observables used a different
  mu than the anomalous magnetic moments and the rest of the output:
  BR(mu -> e gamma) changed by up to 2% per class of diagrams at that
  point.  They now use the DR-bar parameters at that scale as they are,
  like the anomalous magnetic moments.

* [commit XXXXXXXXX]: l -> 3l' (``BrLTo3L``) and mu -> e conversion
  (``LToLConversion``) left out all diagrams with a W or Z boson in the
  loop (only the photon penguins kept them): the Z penguins and the boxes
  with W bosons were missing.  In models where the lepton flavour
  violation comes from the mixing of heavy neutrinos with the light ones
  (type-I seesaw, GrimusNeufeld) these are the leading contributions:
  BR(mu -> 3e) was 6-8 times too small, and the conversion rate 50-150
  times.  They are now included, and both observables
  agree with the analytic results of the type-I seesaw (Alonso et al.,
  1209.2679, Ilakovac, Pilaftsis, hep-ph/9403398) to better than 1%.
  Models whose lepton flavour violation comes only from new scalars and
  fermions (e.g. the MSSM) don't change.

* [commit XXXXXXXXX]: The photon monopole of loops with a W boson (or
  another massive vector boson with its Goldstone boson), which enters
  l -> 3l' (``BrLTo3L``) and mu -> e conversion (``LToLConversion``)
  through the photon penguin, was wrong: the vector-vector-fermion
  contribution used a wrong loop function, and the contributions with a
  W and a Goldstone boson in the loop were missing.  In models where the
  lepton flavour violation comes from the mixing of heavy neutrinos with
  the light ones (e.g. a type-I seesaw), the monopole was 17-25% too
  small.  It now agrees with the standard result (Inami, Lim).  l -> l' gamma,
  the anomalous magnetic moments and the EDMs use only the dipole and
  don't change.

* [commit XXXXXXXXX]: In the models with three Dirac or Majorana
  neutrinos (UMSSM, MSSMD5O), the PMNS matrix of the SLHA output was
  always zero, and the phases of the flavour-violating lepton
  soft-breaking parameters and of the slepton mixing matrices in the
  output weren't those of the super-PMNS basis of SLHA2.  The PMNS matrix is now calculated from the running lepton mixing,
  in the PDG convention (without Majorana phases for Dirac neutrinos,
  with Majorana phases in (-pi, pi] for Majorana neutrinos),
  and the lepton sector of the output is in the super-PMNS basis.
  The PMNS matrix is now written to the blocks ``UPMNS`` and
  ``IMUPMNS`` prescribed by SLHA2, instead of ``VPMNS`` and
  ``IMVPMNS``, in all models with lepton flavour violation
  (``MODSEL 6``); programs that read the old block names must be
  adapted.

* [commit XXXXXXXXX]: Lines of the SLHA output longer than 199
  characters were cut, together with their line break, so that the next
  entry continued on the same line and was lost to SLHA readers.  This
  could happen with long warnings or problem descriptions in ``SPINFO``,
  ``DCINFO`` and ``OBSINFO`` (e.g. the following entry ``5`` with the
  model name was then missing) and with long comments.  Lines are now
  written in full, as the SLHA standard sets no maximum line length, and
  line breaks inside a message are replaced by spaces, so that each
  message stays one entry.

* [commit XXXXXXXXX]: With the loop library COLLIER
  (``FlexibleSUSY[31] = 1``), a loop function that COLLIER can't
  calculate, e.g. a 4-point function at vanishing external momenta with
  three massless propagators and a complex mass, was silently set to 0, because COLLIER
  reports such errors only through a flag that FlexibleSUSY didn't read.
  FlexibleSUSY now reads the flag after each call and prints a warning
  with the arguments of the loop function, once per kind of error.  No
  such error occurs at the example points of the shipped models.

* [commit XXXXXXXXX]: Installing the dependencies with Conan, as
  described in the README, failed: ``conanfile.txt`` was written for
  Conan 1, while ``pip install conan`` installs Conan 2 since 2023.  It
  now works with Conan 2 (``conan install . --build=missing -pr:h
  ./conan_profile``) and installs Boost 1.83, Eigen 3.4, GM2Calc 2.3.1 and
  TSIL 1.45; ``configure`` finds them as before.  Before running the
  tests or programs, ``source conanrun.sh`` adds the libraries to the
  library path.  LoopTools, COLLIER and Himalaya, which the README listed
  too, are not available in Conan's package index.

* [commit XXXXXXXXX]: In the models with a CKM matrix (CMSSMCKM,
  MRSSM2, MRSSM2CKM), the flavour-violating soft-breaking inputs
  (off-diagonal entries of ``MSQ2IN``, ``MSU2IN``, ``MSD2IN``,
  ``MSL2IN``, ``MSE2IN``, ``TUIN``, ``TDIN``, ``TEIN``) were not read
  in the SLHA2 super-CKM basis, although the output of the same
  quantities is in that basis.  With the CKM phase (``VCKMIN 4`` not
  0), an off-diagonal input came out with the opposite sign and an
  extra phase: e.g. ``MSQ2IN(2,3) = +0.2 m^2`` at the output scale gave
  ``MSQ2(2,3) = -0.2 m^2``, ``IMMSQ2(2,3) = +0.004 m^2``, so mass
  insertions taken from the literature interfered with the SM
  amplitude with the wrong sign (b -> s gamma, B_s mixing, ...).  In
  CMSSMCKM the GUT-scale inputs were moreover rotated with the quark
  and lepton mixing of the SUSY scale.  The inputs are now in the
  super-CKM basis of SLHA2 (CKM matrix in the PDG convention), the same
  basis as the output, so that an SLHA output read back as input gives
  the same point.  Input files with off-diagonal soft-breaking entries
  for these models now describe a different point than before;
  flavour-diagonal and universal inputs (e.g. the CMSSM) are not
  affected.

* [commit XXXXXXXXX]: With loop library 0 (softsusy,
  ``FlexibleSUSY[31] = 0``, the default in the shipped SLHA inputs), the
  loop functions C0 and D0 at zero external momenta were set to 0 when
  two particles in the loop are massless.  Observables that use them,
  such as the penguin and box diagrams of l -> 3l' and mu-e conversion,
  then depended on the renormalization scale and could be wrong when
  two massless particles (e.g. neutrinos) run in the loop: in b -> s l l
  of a leptoquark model a neutrino loop gave C10(b s e e) = -0.28 at
  Q = M_Z instead of 0.  They now agree with COLLIER.  Results with
  COLLIER or LoopTools don't change.

* [commit e119023db]: The NPointFunctions observables (l -> 3l',
  mu-e conversion) took the momentum of the Higgs or gauge boson that
  connects a self-energy on an external leg to the other fermion line
  from the external fermion's mass, which differs between the two legs.
  The UV divergences of these diagrams then didn't cancel completely, by
  a relative amount of about (m_1^2 - m_2^2)/m_h^2 of the two external
  fermions.  For leptons this is below 1e-6 (or 2e-4 with a tau) of the
  scalar contributions and has no visible effect; for quarks (b -> s)
  it gave UV-divergent scalar coefficients.  The boson now carries zero
  momentum, as in the other diagrams.

* [commit e119023db]: Changes of the NPointFunctions code or of an
  observable's settings in ``meta/`` didn't invalidate the amplitudes
  cached in ``Output/<model>/.../NPointFunctions/``, so after an update
  of FlexibleSUSY the code generation could reuse amplitudes computed by
  the old version.  The cache now depends on the modification time of
  these files.

* [commit XXXXXXXXX]: The two-scale and semi-analytic solvers could stop
  before the flavour structure of the Yukawa matrices had converged,
  because the default convergence test (``FSConvergenceCheck =
  Automatic``) only compared the masses.  Flavour observables could
  then come from an unconverged point: e.g. in an MSSM with flavour
  violation in the squark sector (large (delta^d_LR)_23), C7 of
  b -> s gamma came out as +0.027 instead of -0.079 at one point of a
  scan, and the electron EDM was 1e5 times too large, while the
  neighbouring points were fine.  The default convergence test now
  also requires the Yukawa matrices to converge.  This can take one
  more iteration; results change within the precision goal.

* [commit XXXXXXXXX]: The semi-analytic solver did not converge at
  tree level (``FlexibleSUSY[4] = [5] = 0``) in parts of the
  focus-point region, although a solution exists there: e.g. in
  CMSSMSemiAnalytic at m12 = 500 GeV, tan(beta) = 10, A0 = 0 all points
  with mu = 150 - 500 GeV were reported with "no convergence".  If the
  iteration does not converge, the solver now starts again with a
  damped iteration of the EWSB output parameters (e.g. m0^2, B mu_0),
  which converges at these points; the solutions agree with the
  two-scale solver.  Points that converged before give exactly the
  same result.

* [commit XXXXXXXXX]: The two-scale solver did not converge in parts
  of the parameter space close to the boundary of electroweak symmetry
  breaking, although a solution exists there.  In the CMSSM this is the
  focus-point region with light higgsinos: e.g. at m12 = 500 GeV,
  tan(beta) = 10, A0 = 0 all points with m0 = 3.7 - 4.1 TeV
  (mu = 120 - 330 GeV) were reported with "no convergence" or even
  "no ewsb", so scans lost this region.  The iteration oscillated
  around the solution.  If the iteration does not converge, the solver
  now starts again with a damped iteration, which converges at these
  points (up to m0 = 4.1 TeV in the example; mu agrees with the
  semi-analytic solver).  Points that converged before give the same
  result; points that still do not converge take about 2.5 times
  longer.

* [commit XXXXXXXXX]: Close to the boundary of electroweak symmetry
  breaking the two-scale solver often reported "no ewsb" (or "no
  convergence"), although a valid solution exists there.  In a scan of
  720 CMSSM points with a known solution at mu = 100 - 400 GeV
  (m12 = 300 - 3000 GeV, tan(beta) = 5 - 50), 449 were reported as
  invalid, most of them with "no ewsb" and mu of about 1 GeV.  The
  iteration overshot to parameters without a solution of the EWSB
  equations and stayed there.  If the iteration ends without a solution
  of the EWSB equations or does not converge, the two-scale solver now
  keeps the EWSB output parameters (e.g. mu and B mu) fixed in the
  iteration and solves the EWSB equations for them with a Newton search
  around the whole iteration.  This finds the solution at 305 of the 449
  points (mu agrees with the semi-analytic solver within 1 GeV at 179 of
  them and within 10 GeV at 279; at 9 points it finds a second solution
  with a smaller mu).  Points that converged before give exactly the
  same result, and so do points at which also the Newton search fails;
  these take about 3 times longer.

* [commit XXXXXXXXX]: Close to the boundary of electroweak symmetry
  breaking the CMSSM can have two solutions for the same input, one of
  them with \|mu\| below about M_Z/2.  Which of them the two-scale solver
  returned could depend on the precision goal: e.g. at m0 = 3000 GeV,
  m12 = 200 GeV, tan(beta) = 10, A0 = 0 it was mu = 16 GeV for the
  precision goals 1e-4 and 1e-10 and mu = 108 GeV for the goals in
  between.  The Newton search for the EWSB output parameters now starts
  close to the solution around which the iteration oscillates, here
  mu = 108 GeV.  It also finds a solution more often: at 270 CMSSM
  points with a known solution at \|mu\| = 100 - 400 GeV, 234 instead of
  212 are valid at the precision goal 1e-4, and 226 instead of 218 at
  1e-5.  A few points that were valid before are now reported as
  invalid (3 of 180 at each of these precision goals).  Points at which
  the iteration converges give the same result as before.

* [commit XXXXXXXXX]: ``./configure --enable-static`` succeeded even when
  the static libraries the executables need (e.g. ``libc.a``,
  ``libgsl.a``) weren't installed, and the build then failed at the end
  with "cannot find -lc", "cannot find -lgsl", ... (issue #638).
  ``configure`` now links a test program statically and stops with the
  names of the missing libraries.  It also refuses ``--enable-static``
  together with Lilith, whose embedded Python can't work in a static
  executable.

* [commit XXXXXXXXX]: Models with the 2-loop NMSSM Higgs mass
  corrections (``UseHiggs2LoopNMSSM``: NMSSM, lowNMSSM, CNMSSM, NUTNMSSM,
  SMSSM, NUTSMSSM, UMSSM, E6SSM, CE6SSM, ...): the 2-loop singlet tadpole
  was wrong.  Its O(alpha_b alpha_s) part was derived from the wrong
  Higgs doublet, and in SMSSM and NUTSMSSM, where the effective mu
  parameter also contains mu, the whole 2-loop singlet tadpole was off by
  the factor lambda v_S / (sqrt(2) mu_eff).  Where the singlet soft mass
  ``ms2`` is an EWSB output, the Higgs masses don't change and only the
  printed ``ms2`` does (lowNMSSM example point: by 3e-4 relative).  In
  SMSSM, CNMSSM and CE6SSM, where other parameters are fixed by the EWSB
  conditions, the Higgs masses change; at the tested SMSSM points by
  less than 1 MeV.

* [commit XXXXXXXXX]: Two settings problems were not reported: a pole
  mass loop order (``FlexibleSUSY[4]``) different from the EWSB loop
  order (``FlexibleSUSY[5]``), which is inconsistent, now gives a
  warning (once per process); and when the decays are skipped because
  the loop library is softsusy or fflite, the ``DCINFO`` block now says
  so (entry 3) instead of being left out.  The warning about the loop
  orders takes into account which loop orders the model has: it is
  given only if a Higgs self-energy is used without the tadpoles of the
  same order or vice versa, and no longer for settings that differ only
  above the available orders, such as ``FlexibleSUSY[4] = 3`` with
  ``FlexibleSUSY[5] = 2`` in the SM, whose 2- and 3-loop Higgs mass
  corrections contain their tadpoles.  It is now also given in
  FlexibleEFTHiggs models (e.g. MSSMEFTHiggs), which had no such
  warning.  ``doc/slha_input.rst`` lists the available orders.

* [commit XXXXXXXXX]: The loop library could be chosen only once per
  process.  A later request for another one (``FlexibleSUSY[31]`` in
  the next SLHA input or Mathematica handle, or
  ``FLEXIBLESUSY_LOOP_LIBRARY``) was ignored silently, so e.g. a second
  handle in the Mathematica interface kept the loop library of the
  first.  The loop library can now be changed at any time: each
  spectrum calculation (an SLHA input, a Mathematica handle) sets the
  one of its settings, which is then used until another one is set, and
  a program can, for example, calculate a spectrum with softsusy and its
  decays with COLLIER.  ``FlexibleSUSY[31] = -1`` without
  ``FLEXIBLESUSY_LOOP_LIBRARY`` keeps the library in use.  A value of
  ``FLEXIBLESUSY_LOOP_LIBRARY`` that isn't an integer (e.g.
  ``collier``) is now reported as invalid; before, it selected softsusy
  silently.

* [commit XXXXXXXXX]: Mathematica interface: ``FS<Model>ToSLHA`` wrote the block
  ``FlexibleSUSYUnitarity`` after ``FS<Model>CalculateObservables``
  even if ``FS<Model>CalculateUnitarity`` hadn't been called, with
  entry 0 = 0 ("unitarity limits not fulfilled"), entry 1 = 0 and
  Q = 0, regardless of the parameter point.  The block is now written
  only if the unitarity constraints have been calculated for the
  current spectrum.

* [commit XXXXXXXXX]: Programs that use FlexibleSUSY's C++ classes
  directly, without choosing a loop library first (e.g. with
  ``Loop_library::set()``), could crash ("double free or corruption",
  segmentation fault) or hang in about 1% of runs, when the loop
  library was first used by several threads at once.  This happens in
  builds with threads enabled (loop library softsusy or fflite only),
  for example in the test ``test_CMSSM_slha``.  The spectrum
  generators ``run_<Model>.x`` and the Mathematica interface were not
  affected, because they choose the loop library before any thread
  starts.

* [commit XXXXXXXXX]: GrimusNeufeld: the 1-loop tadpole entered the
  EWSB condition with the wrong sign, so that the EWSB was not solved at
  1-loop level (``FlexibleSUSY[5] >= 1``).  This shifted the mass
  parameter ``M112`` by twice the 1-loop tadpole and the Higgs pole
  mass (by +78 MeV at the shipped example point, which now gives
  118.75 GeV).  Found with the new check of user-defined EWSB
  solutions.

* [commit XXXXXXXXX]: FlexibleDecay: decays with a Z boson in the final
  state now all use the input Z pole mass (``SMINPUTS`` 4).  The decays of
  a scalar into a scalar and a Z (e.g. A -> h Z, H -> A Z, squark -> squark Z) and of a fermion
  into a fermion and a Z (e.g. neutralino or chargino -> neutralino or
  chargino Z) used the Z pole mass recalculated from the model's
  parameters, which differs from the input at the per-mille level.  The
  phase space of every decay into a Z used the recalculated mass too, also
  where the amplitude already used the input (e.g. A -> Z Z, H+ -> W+ Z).  The
  affected widths change by up to about 1% (e.g. 0.15% for
  chargino(2) -> chargino(1) Z in the MSSM example point).  The check
  whether such a decay is kinematically open now uses the input Z mass
  too, so that a decay just above the threshold is no longer left out
  (or listed with width 0) when the two masses lie on different sides
  of it.

* [commit XXXXXXXXX]: In models with colour-octet scalars (sgluons:
  MRSSM2, MRSSM2CKM, DiracGauginos, ...), FlexibleDecay left out the
  tree-level decays of an octet into two different octets, such as
  sgluon -> gluino anti-gluino.  Where this channel is open it is one
  of the main decays: in MRSSM2 with M_phiO = 2.83 TeV and
  M_Glu = 1.13 TeV, the total width of phiO increases from 103 to
  178 GeV, with BR(phiO -> gluino anti-gluino) = 42%.  Loop-induced
  decays of an octet into two different octets are still not
  calculated (issue #260); the code generation now warns about them.

* [commit XXXXXXXXX]: SMSSM, TMSSM: the sign of the effective mu
  parameter (``MINPAR`` entry 4, ``SignMu``) was only respected by the
  first EWSB solver (fixed-point iteration).  If it failed, the
  fallback root finders could return a solution with the opposite sign
  of mu_eff, without a warning.  Now all EWSB solvers find the solution
  with the sign selected by ``SignMu``.  This applies to every model
  whose user-defined ``TreeLevelEWSBSolution`` selects a root with
  ``Sign[p]``; the code generation warns if it can't be imposed.

* [commit XXXXXXXXX]: With COLLIER installed in a default library path
  and ``./configure --with-loop-libraries=collier`` without
  ``--with-collier-libdir=``, every executable failed to link
  (undefined references to ``set_mu2_uv_impl`` etc.).

* [commit XXXXXXXXX]: The code generation of the tree-level unitarity
  constraints needed a lot of memory in models with many scalars: in
  CSE6SSM the Mathematica kernel grew from 10 to 20 GB in this step, so
  that the code generation could run out of memory.  It now needs about
  1 GB there (CSE6SSM: 8 GB in total) and is faster.  The generated C++
  expressions of the unitarity matrix can look different (up to 15%
  longer), but give the same results.

* [commit XXXXXXXXX]: The tree-level unitarity constraint in the limit
  s -> infinity (block ``FlexibleSUSYUnitarity`` and
  ``FS<Model>CalculateUnitarity``) gave a wrong maximum eigenvalue in
  models with several scalars of the same kind (e.g. two CP-even
  Higgs bosons) or with charged scalars: scattering states of two
  identical particles were counted twice, and the amplitudes into
  charged final states were put in the place of the conjugate final
  state.  The result could be too large or too small (in the THDMII
  example point 0.274 instead of 0.244, at other points 0.224 instead
  of 0.286), so that points could be wrongly excluded or allowed, and
  it depended on the mixing of the scalars.  With complex parameters
  (e.g. MSSMCPV) it also depended on the arbitrary phases of the mass
  eigenstates (by up to 3.5%).

* [commit XXXXXXXXX]: The EWSB solvers ``GSLHybrid``, ``GSLHybridS``,
  ``GSLBroyden`` and ``GSLNewton`` (and ``FSFindRoot`` constraints)
  reported "no ewsb" (or "no root") at points where they had found the
  solution, if the EWSB equations contain very large terms, as in models
  with VEVs of hundreds of TeV.  For example, the example point of
  CSE6SSM failed (issue #316); it is now valid, with Mh = 121.9 GeV.
  The solvers now also accept a solution when the last step changed it by
  less than 1e-10 (relative) and the remaining deviation from zero of the
  EWSB equations corresponds to a change of the solution of at most this
  size.  Other results change at most at this level.

* [commit XXXXXXXXX]: When the EWSB equations could not be solved in an
  iteration, the EWSB output parameters were set to the last point
  reached by the solver, even if it was much farther from a solution
  than the starting point (e.g. soft masses of 1e25 GeV^2 after a
  diverging step).  The rest of the calculation could then fail with
  non-finite parameters, and a point with a valid solution was reported
  with problems such as "no sinThetaW convergence" or "non-perturbative".
  This affected models whose EWSB equations are solved by a single
  root finder, such as CSE6SSM.  The starting point is now kept if no
  solver gets closer to a solution.  In a scan of 200 points around
  the CSE6SSM example point, 18 points failed this way; 11 of them are
  now valid, the others report their actual problems (tachyons, no
  convergence).

* [commit XXXXXXXXX]: A parameter fixed with ``FSFindRoot`` or
  ``FSMinimize`` from a pole mass (e.g. a quartic coupling from
  ``MhInput - Pole[M[hh[1]]]``) was determined with pole masses calculated
  away from the minimum of the potential, because the EWSB conditions
  weren't solved again for each trial value.  The parameter could then
  be wrong or the root finder could fail.  In SSMMhInput the shipped
  example point gave "RG integration failed" (Lambdax ~ 8e4); it now
  gives Lambdax = 0.27 and Mh = 125 GeV.

* The 2-loop Barr-Zee contributions to the anomalous magnetic moment of a
  lepton l_i also included the flavour-violating couplings of the neutral
  scalars to l_i and another lepton l_j, although only the coupling to l_i
  belongs to the diagram.  This changed a_l in models with
  flavour-violating scalar-lepton couplings (e.g. a two-Higgs-doublet
  model of type III); in a test model with Xe(2,3) = Xe(3,2) = 0.01 the
  Barr-Zee contribution to a_mu was -7.1e-10 instead of 6.5e-11.  Models
  with flavour-diagonal scalar-lepton couplings, such as all shipped
  models, are not affected.

* [commit XXXXXXXXX]: A model that requests the mu -> e conversion rate
  (``LToLConversion``) in more than one nucleus, e.g. in aluminium and in
  gold, didn't compile ("redefinition of ...").  No shipped model is
  affected, as each calculates the rate in one nucleus only.

* Models with the semi-analytic solver (``FSBVPSolvers = {
  SemiAnalyticSolver}``) ignored temporary settings (``FSTemporary[]``) in
  the boundary conditions of the soft-breaking parameters: the semi-analytic
  solutions were calculated with the boundary conditions evaluated without
  the temporary values, so the resulting soft parameters didn't satisfy the
  boundary conditions that were imposed.  Such models also failed to
  compile.  No shipped model is affected.

* The zero-momentum loop functions C0, D0 and D00 of the softsusy loop
  library (``FlexibleSUSY[31] = 0``), which are also used in the threshold
  corrections and the box contributions to the muon decay (Delta r), lost
  all digits for nearly degenerate masses (e.g. squarks or sleptons split
  only by the fermion masses): D0 and D00 were wrong by up to 100%, C0 by
  orders of magnitude.  They are now calculated as numerically stable
  divided differences (relative precision better than 1e-13).  This matters
  most for flavour-changing box diagrams, whose GIM cancellation needs these
  functions to high precision.  The same applies to B0, B22, C00 and the
  derivative of B0 at zero momentum.

* The loop function B0 of the softsusy loop library (``FlexibleSUSY[31] =
  0``, used by the shipped SLHA input files) lost precision at non-zero
  momentum exactly at the threshold p = m1 + m2, which occurs in the photon
  and gluon contributions to the pole masses of the SM fermions (relative
  error 5e-4 for the electron, 1e-4 for the up quark, 2e-8 for the top
  quark), and for momenta much larger than the masses (up to a few percent
  for p/m ~ 1e8).  It is now precise to about 1e-13 everywhere.  As a
  result, the pole masses of the light SM fermions change, by up to 7e-5
  (relative) for the up quark and 2e-5 for the electron; other outputs
  change only at the level of 1e-8.

* The one-loop functions FA, FD, FH, FI, FJ, FK, FL, FM and FN of the FFV form
  factors (used for :math:`\ell \to \ell'\gamma`, the anomalous magnetic
  and electric dipole moments, :math:`b \to s\gamma` and the photon
  penguins) lost digits for mass ratios close to 1 (relative error
  :math:`10^{-16}/(1 - r)^4`, i.e. 100% at :math:`|1 - r| = 10^{-4}`); they
  are now expanded in a Taylor series for :math:`|1 - r| < 0.2`, and
  FN(r, s) is calculated as a numerically stable divided difference.  This
  affected the monopole (photon penguin) form factors when a fermion and a
  scalar in the loop have nearly equal masses.

* [commit XXXXXXXXX]: The default ``FSHimalayaInput``, used when a model
  file calls ``FSHimalayaMh23L`` (the 3-loop correction to the quartic Higgs
  coupling from Himalaya) without setting its own ``FSHimalayaInput``, passed
  wrong parameters to Himalaya: the sfermion mixing matrices instead of the
  soft-breaking squark and slepton masses, the trilinear couplings
  :math:`T_f` instead of :math:`A_f = T_f / Y_f`, and it added the
  conversion from the DR-bar' to the MS-bar scheme although the input is
  DR-bar.  Its CP-odd Higgs mass was the vector of all CP-odd masses, so such
  a model didn't compile with Himalaya.  No shipped model was affected
  (HSSUSY sets its own input).

* [commit XXXXXXXXX]: The 2-loop QCD correction to
  :math:`h \to \gamma\gamma` from loops of coloured scalars (e.g. squarks
  or leptoquarks), applied in models with a CP-conserving Higgs sector,
  was wrong in two ways.  Its renormalization scale dependent part was
  ten times too large: at the example points of the MSSM and MRSSM2 this
  increased :math:`\Gamma(h \to \gamma\gamma)` by 0.3%, and the error
  grows with the mass of the coloured scalars.  For Higgs bosons heavier
  than about 0.8 times the mass of a coloured scalar in the loop, the
  correction to that loop was set to zero or taken from an expansion
  outside its range of validity, which gave an unphysical imaginary
  part.  The correction is now calculated exactly for all masses, except
  within 1% of the threshold :math:`m_h = 2 m`, where it is singular and
  switched off.

* [commit XXXXXXXXX]: A model with complex Yukawa couplings or
  trilinear couplings (e.g. with the CKM phase) and
  ``UseMSSM3LoopRGEs = True`` didn't compile: the 3-loop beta functions of
  the soft squark and slepton masses gave a compiler error.  No shipped
  model was affected, as none of them used the 3-loop RGEs with complex
  parameters.  CMSSMCKM now uses the 3-loop MSSM RGEs, as CMSSM does.
  With ``FlexibleSUSY[6] = 3`` this changes its spectrum as in CMSSM
  (e.g. for m0 = 125 GeV, m1/2 = 500 GeV, tan(beta) = 10: squarks and
  the gluino by about -2%, heavy Higgs bosons and higgsinos by -1%); before,
  CMSSMCKM ran with 2-loop RGEs in this case.

* [commit XXXXXXXXX]: The widths of :math:`H \to WW` and :math:`H \to ZZ`
  jumped at the :math:`VV` threshold, :math:`m_H = 2 m_V`.  With
  ``FlexibleDecay[4] = 2`` (the default) the width dropped there from the
  double off-shell value to the on-shell one, which vanishes at the
  threshold: in the SM from 84 to 22 MeV for :math:`WW` and from 61 to
  25 MeV for :math:`ZZ`.  The two only agreed again 1.2 GeV (:math:`WW`)
  and 1.4 GeV (:math:`ZZ`) above the threshold.  With
  ``FlexibleDecay[4] = 1`` the single off-shell width, which diverges at
  the threshold, was used below it: 1 GeV below the threshold the widths
  were 1.4 (:math:`WW`) and 1.5 (:math:`ZZ`) times the double off-shell
  ones.  At exactly :math:`m_H = 2 m_V` the width was 0.  The double
  off-shell width is now used near the threshold, up to where it meets the
  on-shell and the single off-shell widths, so the widths are continuous.
  They change only from about 6 GeV below to 1.4 GeV above the threshold.

* [commit XXXXXXXXX]: When the decay calculation stopped with an error
  (e.g. a failed loop function or diagonalization), the error was written
  to ``DCINFO`` entry 4, but the decays calculated before it were written
  as if the decay table were complete: the particles not yet calculated
  were written with zero width, and the particle being calculated with
  only some of its decay channels.  The Mathematica interface returned
  the incomplete table without a message.  Now such an error counts as a
  problem, as in the spectrum calculation: the ``DECAY`` blocks are only
  written with ``FlexibleSUSY[12] = 1`` (force output), ``DCINFO`` with
  the error is always written, and ``FS<M>CalculateDecays`` reports the
  error and returns ``$Failed``.  A channel with a NaN or infinite width
  is still set to zero and reported in ``DCINFO``, and the decays are
  written as before.

* [commit XXXXXXXXX]: The sfermion mixing matrices in the SLHA output
  (``USQMIX``, ``DSQMIX``, ``SELMIX``, ``SNUMIX``) were given in the
  interaction basis of the model, while the Yukawa couplings, trilinear
  couplings and soft-breaking squared masses in the same output
  (``Yu``, ``TD``, ``MSQ2``, ...) are given in the super-CKM basis, as
  SLHA2 prescribes for the mixing matrices too.  This affects models
  with flavour mixing in the Yukawa couplings, such as CMSSMCKM or
  MRSSM2CKM: e.g. in CMSSMCKM the squark mixing matrices didn't
  diagonalize the squark mass matrices built from the SLHA output.  Now
  the sfermion mixing matrices are written in the super-CKM basis.
  FlexibleSUSY's own results were not affected.

* [commit XXXXXXXXX]: SLHA blocks of non-square matrices were read and
  written with swapped elements, and some input entries were lost.  This
  affects the 3x2 Yukawa couplings ``fu``, ``fd`` and ``hE`` of CSE6SSM
  (input blocks ``ESIXFUYUKIN``, ``ESIXFDYUKIN``, ``ESIXHEYUKIN`` and the
  corresponding output blocks) and any user model with a non-square
  matrix parameter in an SLHA block.  Square matrices were not affected.

* [commit XXXXXXXXX]: FlexibleSUSY now calls Lilith's Python class
  directly instead of through Lilith's C API, which fixes these problems:

  * An error in Lilith (e.g. a database that can't be read) ended the
    program, the Mathematica kernel or the Python interpreter with
    ``exit(1)``.  It is now reported as an error, and the calculation
    continues.  If Lilith couldn't read the input or compute the
    likelihood, it only printed a message, and -1 was used as the likelihood.
  * The memory grew by about 0.6 MB with every call, which mattered for
    scans with the Mathematica interface.
  * The likelihoods were returned in single precision, so that
    ``chi2 - chi2SM`` had only a few significant digits when both are large.

  Lilith is also initialized and its database read only once per
  database file, which makes a call about 40 times faster.

* [commit XXXXXXXXX]: With SM corrections at NLO (``FlexibleDecay[2]`` =
  10 or 11), the decays of neutral Higgs bosons into quarks still included
  the two-loop :math:`O(\alpha\alpha_s)` and top-induced
  :math:`O(\alpha_s^2)` corrections, because the whole setting instead of
  its SM digit was compared with 1.  They are now included only from
  NNLO on (tens digit >= 2).  The default (41) isn't affected.

* [commit XXXXXXXXX]: If FlexibleDecay calculated a NaN or infinite
  partial width (a failed numerical calculation, e.g. a loop function
  returning NaN), the spectrum generator aborted with ``Total width of
  ... is nan`` and a core dump, without writing any output.  Now such a
  channel is set to zero (also in the total width, the branching ratios
  and the input to HiggsTools and Lilith), a problem is written to the
  ``DCINFO`` block, and the spectrum and all other decays are written as
  usual.  The decays calculated before an exception interrupted the decay
  calculation are now cleaned up in the same way.

* [commit XXXXXXXXX]: The Mathematica interface wrote the block
  ``EFFHIGGSCOUPLINGS`` in models with a CP-violating Higgs sector, such as
  MSSMCPV or CMSSMCPV, where ``run_<M>.x`` switches it off.  It now switches
  ``printEffCBlock`` off too, with the same warning (printed once per loaded
  library), and ``FS<M>GetFDSettings[]`` reports ``printEffCBlock -> 0``.

* [commit XXXXXXXXX]: The tests ``test_wrappers``, ``test_SM_FlexibleDecay``
  and ``test_MRSSM2_FlexibleDecay`` didn't compile with clang >= 16 and
  Boost < 1.81, so ``make alltest`` failed with these versions.

* [commit 8f0a015b8]: Fixed ``FS<M>Set[]`` of the Mathematica interface in
  models with decays. Since FlexibleSUSY 2.6.0 it aborted with
  ``minBRtoPrint is not a numeric input value!``, so the settings and
  parameters of an open handle couldn't be changed. ``FS<M>Set[]`` now
  also accepts ``fdSettings``, and the new function
  ``FS<M>GetFDSettings[handle]`` lists the FlexibleDecay settings of a
  handle.

* [commit XXXXXXXXX]: In models with complex neutralino (Majorana fermion)
  mixing matrices, such as MSSMCPV or NMSSMCPV, the SLHA output at points
  without CP violation could contain a wrong neutralino: one row of
  ``NMIX`` was zero (of the order 1e-16) and the sign of that neutralino's
  mass in ``MASS`` was flipped, because a real row with rounding errors in
  its imaginary parts was treated as imaginary.  This happened at most
  points, e.g. in MSSMCPV at tan(beta) = 3 for each value of mu tested.
  Programs reading the SLHA output got a wrong neutralino sector;
  FlexibleSUSY's own results were not affected.  With
  ``FlexibleSUSY[16] = 1`` (positive Majorana masses) the output was
  correct.

* [commit XXXXXXXXX]: At points with CP violation in the neutralino
  (Majorana fermion) sector, e.g. complex mu or gaugino masses in
  MSSMCPV or NMSSMCPV, the SLHA output contained only the real parts of
  the mixing matrices (``NMIX``), so the neutralino mixing couldn't be
  reconstructed from it, and some of the masses in ``MASS`` were
  negative.  The imaginary parts (``IMNMIX``) were only written with
  ``FlexibleSUSY[16] = 1``.  Now, when a mixing matrix can't be made
  real, its masses are positive and its imaginary part is written too,
  as SLHA2 asks for the CP-violating case.  Points without CP violation
  are written as before.

* [commit XXXXXXXXX]: In models with complex sfermion or Higgs mixing
  matrices, such as CMSSMCKM or MSSMCPV, the SLHA output contained only
  the real parts of these mixing matrices (``USQMIX``, ``DSQMIX``,
  ``SELMIX``, ``SNUMIX``, ...), and their rows had arbitrary complex
  phases.  Many rows were therefore printed as (nearly) zero even
  without CP violation, e.g. four of the six rows of ``DSQMIX`` in
  CMSSMCKM at tan(beta) = 40, and programs reading the SLHA output got
  wrong mixing matrices.  Now the phase of each row of a scalar mixing
  matrix is chosen such that its largest element is real and positive,
  which makes the matrix real when CP is conserved.  If a complex
  mixing matrix still has an imaginary part (CP violation), it is
  written to the corresponding SLHA2 block (``IMDSQMIX``, ``IMUMIX``,
  ...).  FlexibleSUSY's own results were not affected.

* [commit XXXXXXXXX]: Reading a spectrum back from an SLHA output
  (``<Model>_slha_io::fill()``, used for example by the FlexibleDecay
  tests) ignored the imaginary parts of complex parameters and mixing
  matrices (``IMHMIX``, ``IMMSOFT``, ``IMNMIX``, ``IMUMIX``, ...), so
  CP-violating points were read as CP-conserving.  They are now read.
  In the CP-violating MSSMCPV test point, the loop-induced decays of
  the light Higgs change by up to 4e-6 relative.  Also, the phases of
  complex scalar mixing matrices in the SLHA output (``USQMIX``,
  ``CHARGEMIX``, ...) are now fixed with ``FlexibleSUSY[16] = 1`` too,
  as they were with the default ``FlexibleSUSY[16] = 0``.

* [commit XXXXXXXXX]: The mu -> e conversion rates (``LToLConversion``)
  had the photon dipole contribution with the wrong sign relative to the
  other contributions (photon monopole, Z penguins, boxes, scalars), so
  their interference had the wrong sign.  This affects all models with
  ``LToLConversion`` (e.g. MSSM, MSSMCPV, MRSSM2) wherever the dipole is
  not the only large contribution.  In the MSSM with mixing of the
  right-handed selectron and smuon (tan(beta) = 3, sleptons at 800 GeV,
  mu = 200 to 3000 GeV) the rate in aluminium was too small by factors 4
  to 27, or too large by factors 3 to 270 where the contributions cancel;
  at tan(beta) = 20 and 50 it was 30% and 15% too small.  The rates now
  agree with those from the Wilson coefficients of SARAH/SPheno
  (FlavorKit) to 10% away from strong cancellations.

* [commit XXXXXXXXX]: The scalar contribution of the strange quark to the
  mu -> e conversion rates (``LToLConversion``) was calculated with the
  coefficient of the down quark.  This changes Higgs-mediated
  contributions, e.g. the rate by 5% in the MSSM at tan(beta) = 50 and
  m_A = 400 GeV.  Also the muon capture rate of gold was that of lead, so
  the conversion rate in gold was 3% too small (in aluminium the rate
  changes by 0.05% from a more precise conversion of the capture rate to
  GeV).

* [commit XXXXXXXXX]: Mu -> e conversion in titanium
  (``LToLConversion[..., Ti, ...]`` in the model file) generated code that
  compiled but threw an exception at run time, as the overlap integrals
  and the capture rate of titanium were missing, so the rate wasn't
  calculated.  They are now taken from hep-ph/0203110.  A nucleus other
  than Al, Au and Ti is now reported during the code generation instead
  of giving C++ code that doesn't compile.

* [commit XXXXXXXXX]: The Z-penguin contributions to mu -> e conversion
  (``LToLConversion``) and l -> 3l (``BrLTo3L``) didn't decouple when the
  new particles are heavy.  This affects these observables with the
  contributions ``All`` or ``Vectors``, e.g. in the MSSM model file.  In a
  CMSSM-like scenario with slepton flavour mixing (m0 = m1/2 = M, A0 = 0,
  tan(beta) = 10) CR(mu -> e, Al) was too large by a factor 11 for
  M = 3 TeV and 1200 for M = 10 TeV, BR(mu -> 3e) by 1.2 and 20; at
  tan(beta) = 40 the errors are larger.  At M = 1 TeV the conversion rate
  changes by 7%.  The results now agree with SARAH/SPheno as well as
  BR(mu -> e gamma) does (10-50%).

* [commit XXXXXXXXX]: ``LToLConversion`` and ``BrLTo3L`` in the blocks
  ``FWCOEF`` or ``IMFWCOEF`` with a list of contributions, e.g.
  ``{Vectors, Boxes}``, produced C++ code that doesn't compile.

* [commit 947f73834]: With LoopTools as loop library (``FlexibleSUSY[31] = 2``)
  the branching ratios of l -> 3l (``BrLTo3L``) and the l -> l conversion
  rates (``LToLConversion``) were NaN as soon as lepton flavour was
  violated.  They now agree with the results obtained with COLLIER.

* [commit 0fa9c3004]: The branching ratios of lepton flavour violating decays
  into three leptons of the same flavour (mu -> 3e, tau -> 3mu, tau -> 3e;
  observable ``BrLTo3L``) were wrong whenever Z penguins or box diagrams
  contribute noticeably: the box diagrams were treated as penguins and
  vice versa.  In the MSSM with lepton flavour violating slepton masses
  BR(mu -> 3e) changes by about 1% where the photon dipole dominates and
  by up to about 10% otherwise (e.g. -11% with me2(1,2) = 1500 GeV^2 and
  tan(beta) = 3).  Decays into leptons of different flavours
  (tau -> mu e e) are unchanged.

* [commit 641ace734]: The code generation failed for models based on a SARAH
  submodel (e.g. ``MSSM/CPV`` in MSSMCPV, ``NMSSM/CPV`` in NMSSMCPV) when
  the model file asked for one of the observables ``BrLTo3L``,
  ``LToLConversion`` or ``BrDLToDL`` ("Model File does not exist!").

* [commit e626fe1ff]: In models with complex Yukawa couplings or soft
  parameters (e.g. CMSSMCPV, MSSMCPV, NMSSMCPV), the RG running could fail
  with a "non-perturbative" problem flagged for the imaginary part of a
  diagonal soft scalar mass, e.g. ``Im(mu2(2,2))``, which is zero, and no
  spectrum was calculated.  Example: CMSSMCPV with m0 = 1400 GeV, m12 =
  3500 GeV, tan(beta) = 10, A0 = -1400 GeV and a phase of 0.1 between the
  Higgs VEVs (etaInput).  Points that worked before are unchanged within
  the RG precision.

* [commit c3a22b444]: ``FS<model>ToSLHA`` of the Mathematica interface now
  writes the results of ``FS<model>CallHiggsTools`` and
  ``FS<model>CallLilith`` to the blocks ``HIGGSSIGNALS``, ``HIGGSBOUNDS``
  and ``LILITH``.  Before, with ``callHiggsTools -> 1`` it wrote a block
  ``HIGGSSIGNALS`` with zeros, with ``callLilith -> 1`` an empty block
  ``HIGGSBOUNDS``, and never a block ``LILITH``.  Non-ASCII characters
  in the output, such as the χ² in comments, are no longer garbled.

* [commit cc0ff4d04]: The 1-loop pole masses of mixing fermions were wrong
  when their mass matrices or couplings are complex, i.e. in models with CP
  violating parameters (e.g. charginos and neutralinos with phases of M1,
  M2, M3, mu or the A-terms in MSSMCPV, NMSSMCPV and CMSSMCPV) or with
  complex Yukawa couplings (e.g. neutrino masses in models with complex
  neutrino Yukawas).  The results then depended on the unphysical phase
  convention.  Example: in MSSMCPV with a phase of 60 degrees on M1, M2, M3
  and the A-terms, the light chargino and the second neutralino were about
  35 GeV (10%) too light.  With real parameters the masses are unchanged.

* [commit 9a905bc7b]: The 2-loop QCD correction to the quark loops of the
  decays of CP-odd (and CP-mixed) Higgs bosons into two photons had a
  wrong coefficient.  This changed Γ(A -> γγ) when the higher-order
  corrections are switched on (FlexibleDecay[2] > 9), by +0.95% in the
  MSSM and +2.9% in the THDM-II at the example points, and by much more
  for CP-odd Higgs bosons lighter than twice the top mass (e.g. a factor
  of 2 at 300 GeV for the top loop alone).

* [commit 45eac7ff3]: The decays of CP-even Higgs bosons into photons could
  print a misleading warning that the 2-loop QCD corrections to A → γγ
  were disabled near the quark threshold.  The results are unchanged.

* [commit 8e39fcf04]: In models with a CP-violating Higgs sector (e.g. MSSMCPV,
  NMSSMCPV), the top-quark induced O(alpha_s^2) correction to the decays
  of the neutral Higgs bosons into up and charm quarks was wrong for the
  CP-odd component: it was missing for (nearly) CP-odd states and could
  be arbitrarily large for states with a small CP-even component.  In
  MSSMCPV the width of the mostly CP-odd heavy Higgs boson into c cbar
  (u ubar) increases by about 2.6% (8%).  Decays into down-type quarks,
  CP-conserving models and CP-even states are not affected.

* [commit 56f41d834]: The 1-loop self-energies of complex scalars (e.g. squarks
  and charged Higgs bosons) contained the contributions of four-scalar and
  scalar-scalar-vector-vector interactions with the indices of the external
  fields interchanged.  With complex parameters (CP violation) these
  contributions entered complex conjugated, so the pole masses depended on
  the unphysical phase convention.  The effect is small: in MSSMCPV with a
  phase of 60 degrees on M1, M2, M3 and the A-terms, the stop masses
  changed by up to 4 MeV.  With real parameters the masses are unchanged.

* [commit b74feccc6]: In models with a complex gluino mass parameter M3 (e.g.
  MSSMCPV, CMSSMCPV with a complex m12, NMSSMCPV), all couplings of the
  gluino had the wrong phase, so the results depended on the unphysical
  phase convention.  This affected the SUSY-QCD corrections to the top
  and bottom Yukawa couplings and thus the Higgs masses, the squark and
  gluino pole masses, and processes with gluinos.  Example: in MSSMCPV
  with a phase of 60 degrees on M1, M2, M3 and the A-terms, the top
  Yukawa coupling was 1% too small, the lightest Higgs boson 0.85 GeV too
  light and the light stop 4 GeV too light.  Real (also negative) values
  of M3 are not affected.
  
* [commit ab1a6bc4b]: In models with CP-violating (complex) parameters, the
  anomalous magnetic moments (e.g. a_mu) could come out as NaN, together
  with the error "Form factor F2 should be real", depending on rounding.
  The calculation now accepts imaginary parts of the form factor at the
  level of rounding errors.

* [commit 65e84fdf7]: If FlexibleDecay calculated a negative partial width
  that was not just a rounding error (an unphysical result, e.g. from an
  inconsistent coupling), the spectrum generator aborted without writing
  any output.  Now such a channel is set to zero (also in the total width,
  the branching ratios and the input to HiggsTools and Lilith), a warning
  is written to the ``DCINFO`` block, and the spectrum and all other decays
  are written as usual.

* [commit 6950ccf0c]: FlexibleDecay: the loop-induced decays (e.g. into two
  photons) of a particle lighter than the Z boson evaluated the loop
  functions at the mass of the particle, while its couplings are taken at
  the Z mass.  Both are now at the Z mass.  Example: in the shipped MRSSM2
  input, the width of the 66 GeV Higgs boson into two photons increases by
  0.2%.  Decays of heavier particles are unchanged.

* [commit 5257d970c]: The static libraries of FlexibleSUSY and the models
  could keep an outdated object file, without any message, when it was
  recompiled within the same second as the previous version (e.g. with
  ``ccache`` or after switching branches).  Executables then used the old
  code.  The libraries are now always updated (``ar cr`` instead of
  ``ar cruU``).

* [commit 33347f593]: ``configure --with-solvers=lattice`` failed if
  ``libboost_system`` was missing, which is common with recent Boost
  versions.  The library was never used.

* [commit dedac5462]: FlexibleDecay: the decays of a particle lighter than
  the Z boson used the BSM parameters at an arbitrary scale (the scale of
  the spectrum, or the mass of the particle whose decays were calculated
  before), while the SM parameters were taken at the Z mass.  Now all
  parameters are at the Z mass for such particles, and at the mass of the
  decaying particle otherwise.  The decays of all particles also no longer
  depend on the order in which they are calculated.  Example: in the shipped
  MRSSM2 input, the width of the 66 GeV Higgs boson into two photons changes
  by 0.03%; in the MSSM and NMSSM inputs the decays change by less than
  1e-7.

* [commit 7cca3f74a]: Loading the Mathematica interface no longer prints
  ``LibraryFunction::libload`` messages for ``FS<M>CallLilith`` and
  ``FS<M>CallHiggsTools`` when FlexibleSUSY is configured without Lilith or
  HiggsTools. Calling them then gives an error message saying so, and
  ``$Failed``.
  
* [commit 3d27e1f6a]: FlexibleSUSY didn't compile if GSL was not in a default
  include path (e.g. installed with Homebrew on macOS): ``model_specific/SM``
  didn't use the GSL include path from ``gsl-config``.

* [commit e750008b0]: With ``--enable-shared-libs``, linking failed with
  "cannot find model_specific/SM/libmodel_specific_SM.a", and executables
  only started from the FlexibleSUSY directory.

* [commit 31fc4bc48]: With the tests enabled (``--with-optional-modules=test``),
  a parallel ``make`` could fail to link ``test/SOFTSUSY/run_softpoint.x``
  or ``run_softsusy.x`` with "no such file:
  model_specific/SM/libmodel_specific_SM.a".

* [commit c5c8f62ab]: ``./configure --help`` (also ``--version`` or an
  invalid option) overwrote ``config.status``, which records the options
  of the last configuration, e.g. for ``./configure $(head -1
  config.status)``.  Running the tests did this too.

* [commit 21cdd8732]: The code generation of models that use NPointFunctions
  could hang forever when no Wolfram subkernel was free, e.g. while
  another code generation ran.  It now waits up to 5 minutes for a
  subkernel and otherwise stops with an error message.

* [commit 18d0c4aa9]: ``configure`` stops again with an error if the meta
  code is enabled and the Mathematica kernel is not found or is older
  than the required version.  Since FlexibleSUSY 2.6.2 it continued and
  failed later with the misleading message "SARAH is not installed
  correctly".

* [commit 888d2e6c3]: Fixed the 2-loop NMSSM Higgs mass corrections
  (``UseHiggs2LoopNMSSM = True``) at large tan(beta). Higgs masses and
  mixings of singlet-like states were wrong there, and a light CP-odd
  singlet could get unphysical couplings to SM particles, which could
  enhance e.g. its decays into photons and gluons by orders of magnitude.

* [commit b4eac7cec]: Fixed the 2-loop NMSSM Higgs mass corrections
  (``UseHiggs2LoopNMSSM = True``) for lambda < 0 (with mu_eff > 0). Such
  points gave Higgs masses different from those of the physically
  equivalent points with lambda > 0, by up to a few GeV for the heavy
  doublet-like states.

* [commit 30d7dfc16]: Updated the 3-loop O(alpha_t^3) contribution to the SM
  Higgs mass to the corrected result of arXiv:1407.4336v3. The Higgs mass
  changes by a few MeV.

* [commit 607e22bf3]: Fixed the generated example ``run_<M>.m``, which set the
  unknown option ``calculateDecays`` instead of ``calculateAMM``
  (``FlexibleSUSY[32]``).

* [commit 62fb30778]: Fixed negative undetected widths of neutral Higgs bosons
  being passed to HiggsTools and Lilith. They are now set to 0, with a
  warning if they are larger than rounding errors.

* [commit dd59eb297]: Fixed ``UseHiggs3LoopNMSSM = True``, which didn't switch on
  the 2-loop NMSSM Higgs mass corrections (``UseHiggs2LoopNMSSM``), unlike
  ``UseHiggs3LoopMSSM`` in the MSSM. The shipped models set both flags.

* [commit 23011a7]: Fixed clean fall-back to 2-loop precision if an
  error in the calculation of the 3-loop contributions occurs in
  FlexibleEFTHiggs.

* [commit 87728f8]: Fixed swapped up- and down-quark entries in the blocks
  ``NORMALIZEDEFFHIGGSCOUPLINGS`` and ``IMNORMALIZEDEFFHIGGSCOUPLINGS``.

* [commit 580274c]: Fixed crashes of the Mathematica kernel when calling Lilith
  through the Mathematica interface. This could happen on the first call, if
  numpy is linked to the system BLAS and LAPACK libraries, and on every later
  call in the same kernel.

* [commit 465e7c5]: Fixed the charged inert higgsinos in the InertMSSM, which
  were mixed across opposite electric charges into Majorana-type states. The
  model now has 2 Dirac inert charginos with mass matrix
  :math:`\mu'^T`, and SARAH no longer reports charge-violating vertices
  (`#563 <https://github.com/FlexibleSUSY/FlexibleSUSY/issues/563>`_).

* [commit 423caf0d5]: Fixed the name of the warning of
  ``FS<M>CalculateDecays`` in the Mathematica interface, which was shown as
  "Message text not found" in models other than the SM.

* [commit 60b35307e]: Fixed a NaN total width, which aborted the
  calculation, when a particle with massless states, such as the light
  neutrinos, is listed in ``FSDecayParticles``. Decays of a massless particle
  into massless particles are now skipped.

* [commit 4cdcf1b2d]: Fixed the error handling of ``FS<M>CallHiggsTools``
  in the Mathematica interface. Some errors (e.g. an empty HiggsBounds path)
  returned ``LibraryFunctionError`` without a message, and its messages showed
  "Message text not found". All errors of ``FS<M>CallHiggsTools`` and
  ``FS<M>CallLilith`` now give a message and ``$Failed``, and a missing
  HiggsSignals or HiggsBounds database gives a warning.

* Fixed ``configure`` with BSD ``sed`` (e.g. on macOS): when a model was
  configured again with other options (loop libraries, FeynArts, FormCalc,
  colors, ``--disable-compile``), the changed settings were appended to
  ``models/<M>/FlexibleSUSY.m`` again at each call, with error messages of
  ``sed``, instead of being replaced.

* Fixed the test result files ``test/*.xml``, which contained the characters
  ``\n`` and ``\t`` instead of line breaks and tabs if ``/bin/sh`` is ``bash``
  (e.g. on openSUSE and Fedora).

* [commit XXXXXXXXX]: in models where FlexibleSUSY finds no soft
  scalar masses to solve the tree-level EWSB equations for (e.g. a
  two-Higgs-doublet model with complex ``M112`` and ``M222``), a failed
  EWSB at loop level was also reported as a failed EWSB at tree level,
  and a real failure at tree level could be missing in the list of
  problems.  Masses and other results don't change.

* [commit XXXXXXXXX]: the spectrum generators of models that have
  neither an analytic solution of the EWSB equations nor soft scalar
  masses to solve them for at tree level (e.g. a two-Higgs-doublet
  model with complex ``M112`` and ``M222`` and the VEVs as
  ``EWSBOutputParameters``) crashed with a segmentation fault.  None
  of the shipped models is affected.

* [commit XXXXXXXXX]: the setting ``FlexibleSUSY[20]``
  (``eftMatchingLoopOrderUp`` in the Mathematica interface), the loop
  order of the upwards matching in FlexibleEFTHiggs models, has been
  removed.  It was documented as a working setting, but had no effect:
  the matching is performed at the loop order given in
  ``FlexibleSUSY[21]`` in both directions.  Results don't change.  Input
  files that still contain the entry are accepted with a warning;
  please remove it from them.  The entry is no longer written to the
  output, and the numbers of the other entries stay the same.  The
  documentation of ``FlexibleSUSY[21]`` now also lists the loop orders 2
  and 3 of the shooting solver.

FlexibleSUSY 2.9.0 [April, 06 2025]
===================================

New features
------------

* Option to validate a neutral Higgs sector of the model by linking
  FlexibleSUSY with HiggsTools_ or Lilith_.

  Example in ``THDMII``::

      HIGGSTOOLS_DIR=/path/to/HiggsTools
      LILITH_DIR=/path/to/Lilith
      HSDATABASE_DIR=/path/to/HiggsSignals/Database
      HBDATABASE_DIR=/path/to/HiggsBounds/Database

      ./createmodel --name=THDMII -f

      ./configure --with-models=THDMII \
         --enable-himalaya \
         --with-higgstools-incdir=${HIGGSTOOLS_DIR}/include \
         --with-higgstools-libdir=${HIGGSTOOLS_DIR}/lib64 \
         --with-lilith=${LILITH_DIR}

      make

      models/THDMII/run_THDMII.x \
         --slha-input-file=models/THDMII/LesHouches.in.THDMII \
         --higgssignals-dataset=${HSDATABASE_DIR} \
         --higgsbounds-dataset=${HBDATABASE_DIR}

  Decays computation requires use of a dedicated loop library (here Collier).
  HiggsTools and Lilith are called only if appropriate flags in FlexibleDecay
  block have been turned on. By default we use a default Lilith database file.
  This can be changed by using the ``--lilith-db`` option of ``run_${MODEL}.x``
  and providing the full path to Lilith's ``.list`` file (e.g. ``run_THDMII.x
  --lilith-db=/path/latestRun2.list``).

* Calculate unitarity constraints in :math:`$s\to \infty$` limit. This is a wrapper
  over SARAH results [`1805.07306 <https://arxiv.org/abs/1805.07306>`_].

* Added shooting algorithm to solve the boundary value problem for
  FlexibleEFTHiggs models. The shooting algorithm allows for
  resummation of certain higher-order contributions (such as
  :math:`$x_t$` in the MSSM) and for the inclusion of 2- and 3-loop
  contributions to the Higgs pole mass in FlexibleEFTHiggs models,
  leading to an improved precision of the lightest Higgs pole mass
  prediction in supersymmetric models such as the MSSM or NMSSM
  [`arXiv:2003.04639 <https://arxiv.org/abs/2003.04639>`_].

  To enable the shooting algorithm for a FlexibleEFTHiggs model, add
  to the FlexibleSUSY model file (see
  e.g. ``NUHMSSMNoFVHimalayaEFTHiggs``)::

      FSBVPSolvers = { ShootingSolver };

  To use 2- and 3-loop contributions to the Higgs boson pole mass in
  the MSSM-limit (in non-minimal supersymmetric models such as the
  NMSSM), add the following lines to the FlexibleSUSY model file (see
  e.g. ``NMSSMEFThiggs``)::

      FSMSSMLimit = {
         {\[Kappa], FSGaugeLess},
         {\[Lambda], FSGaugeLess},
         {vS, Sqrt[2] MuInput/FSGaugeLess},
         {T[\[Lambda]], ALambdaInput FSGaugeLess},
         {T[\[Kappa]], AKappaInput FSGaugeLess}
      };

  Supported models: ``NUHMSSMNoFVHimalayaEFTHiggs`` (3-loop precision,
  requires Himalaya) and ``NMSSMEFTHiggs`` (3-loop precision).

  Example (``NUHMSSMNoFVHimalayaEFTHiggs``)::

      HIMALAYA_DIR=/path/to/Himalaya-4.2.3

      ./createmodel --name=NUHMSSMNoFVHimalayaEFTHiggs -f

      ./configure --with-models=NUHMSSMNoFVHimalayaEFTHiggs \
         --enable-himalaya \
         --with-himalaya-incdir=${HIMALAYA_DIR}/include \
         --with-himalaya-libdir=${HIMALAYA_DIR}/build

      make

      models/NUHMSSMNoFVHimalayaEFTHiggs/run_NUHMSSMNoFVHimalayaEFTHiggs.x \
         --slha-input-file=models/NUHMSSMNoFVHimalayaEFTHiggs/LesHouches.in.NUHMSSMNoFVHimalayaEFTHiggs

  Thanks to Thomas Kwasnitza, Dominik Stöckinger and Alexander Voigt.

Fixed bugs
----------

* Fixed wrong colour factor in decays with an external color octet, triplet,
  anti-triplet combination, e.g. squark to quark and gluino or sgluon to squark
  anti-squark.

* Fixed problem with linking with python3 library if it was installed in
  a non-standard location.

FlexibleSUSY 2.8.0 [February, 23 2024]
======================================

New features
------------

* Added an option to calculate new, user defined observables using
  NPointFunctions module [`2402.14630 <https://arxiv.org/abs/2402.14630>`_].
  Example application is the calculation of leptonic processes :math:`$l \to
  l'$` conversion in the nuclei and :math:`$l \to 3l'$` decay, which now can be
  trivially enabled in all supported models. In general, NPointFunctions allows
  to compute tree-level and loop amplitudes from within FlexibleSUSY and employ
  them in the calculation of a user-requested observable. Potential further
  applications include calculation of amplitudes relevant to :math:`$B_s \to
  \mu^+ \mu^-$` or Higgs boson decays.

* Moved to C++17. This increased the minimal supported version of compilers to
  g++ >= 7.0.0 or clang++ >= 4.0.0 or icpc >= 18.0.0.

* Allow user to calculate the anomalous magnetic moment of the muon
  :math:`$a_\mu$` in 2HDM-like models with `GM2Calc 2`_
  [`2110.13238 <https://arxiv.org/abs/2110.13238>`_]. See the
  FlexibleSUSY model `THDMII` (`model_files/THDMII/FlexibleSUSY.m.in`)
  for an example.

* Allow user to calculate anomalous magnetic moment of electron and tau.

  The old syntax for requesting calculation of muon g-2::

     ExtraSLHAOutputBlock s = {
        {FlexibleSUSYLowEnergy, {
           {21, FlexibleSUSYObservable`aMuon}}
        }
     };

  has been replaced with syntax analogues to requesting calculation of electric
  dipole moments::

     ExtraSLHAOutputBlocks = {
        {FlexibleSUSYLowEnergy, {
           {20, FlexibleSUSYObservable`AMM[Fe[1]]},
           {21, FlexibleSUSYObservable`AMM[Fe[2]]},
           {22, FlexibleSUSYObservable`AMM[Fe[3]]}
        }
     };

* Added 1-loop vector diagram contributions to leptons
  :math:`$(g-2)/2$`, EDMs and to :math:`$b \to s \gamma$`.

  Thanks to Douglas Jacob.

* Added 2-loop Barr-Zee contributions to leptons :math:`$(g-2)/2$`.

  Thanks to Felix Reichenbach and Alexander Voigt.

* SLHA output now includes the `EFFHIGGSCOUPLINGS` block containing
  loop-induced couplings of neutral Higgses. This block can be used by a SARAH
  generated UFO and CalcHEP models (the latter one being also used by
  micrOMEGAs).

Fixed bugs
----------

* [commit 1ffb4f7]: Fixed incorrect quark charge in some higher order QED
  corrections to up-type quark decays of :math:`$H$` and :math:`$A$`.

* [commit c90028444]: Fixed wrong vertex in 2-loop corrections to :math:`$A\to d\bar{d}$`
  (see Eq. 20 of `2106.05038 <https://arxiv.org/abs/2106.05038>`_). Numerical
  impact negligible.

* [commit d5911ca7a]: Higher order corrections to :math:`$A\to gg$` were not applied.

* [commit 626fdf5]: Widths of pseudoscalar and singly charged Higgses were computed
  incorectly for Higgses lighter than respective Goldstone bosons.

FlexibleSUSY 2.7.1 [June, 07 2022]
==================================

Fixed bugs
----------

* [commit b80d8821e]: Fixed compilation error in models with
  semi-analytic RGE solver.


FlexibleSUSY 2.7.0 [June, 06 2022]
==================================

New features
------------

* Improved W boson pole mass prediction with decoupling property, see
  [`2204.05285 <https://arxiv.org/abs/2204.05285>`_]


FlexibleSUSY 2.6.2 [April, 29 2022]
======================================

New features
------------

* Parallelized calculation of decay amplitudes during the mathematica phase.

  Example speedup:

  .. list-table::
   :widths: 25 25 50
   :header-rows: 1

   * - model
     - sequential
     - parallel
   * - `MSSM`
     - 190s
     - 140s
   * - `MRSSM2`
     - 555s
     - 395s

Changes
-------

* [commit ae1eae8e4d]: Mathematica-style indexing (starting from 1) of
  leptons in :math:`$l' \to l \gamma$` via the mathlink interface.

Fixed bugs
----------

* [commit 26f5262ad3]: Branching ratio of :math:`$l' \to l \gamma$`
  was breaking printing of observables via the mathlink interface.

* [commit fd8d59dda8]: Fixed wrong calculation of :math:`$A \to Z \gamma$`.

* [commit b82d0d2123]: Set SSV decay amplitude to zero if vector boson
  is massless.

* [commit 768c092dff]: Handle colour deltas in models where there are
  fundamental (i.e. unconjugated) fields in 3 and -3 representations.

* [commit 102ae79f0f]: Temporarily enforce calculation of pole masses
  in ``FSFindRoot`` and ``FSMinimize``.

* [commit d16a9b68f1]: Use user-provided precision goal in
  ``FSFindRoot`` and ``FSMinimize``.

FlexibleSUSY 2.6.1 [July, 08 2021]
==================================

Changes
-------

* Removed code computing Higgs effective couplings. This code has been
  superseded by FlexibleDecay.
* FlexibleDecay: 2-loop QCD corrections to :math:`$\Phi \to \gamma Z$` applied
  only if :math:`$m_Z/m_\Phi < 0.75$`.

Fixed bugs
----------

* [commit 21ed4cc6b]: Fix error in FFV form factors module cased by models where
  SARAH generates non zero photon (gluon) couplings to QED (QCD) singlets.

* [commit a0bbda569]: Correcting check for required Mathematica version
  11.0, needed by FlexibleDecay.

FlexibleSUSY 2.6.0 [June, 10 2021]
==================================

New features
------------

* FlexibleDecay [`arXiv:2106.05038 <https://arxiv.org/abs/2106.05038>`_]
  - calculation of scalar decays with an emphasis on Higgs decays and
  featuring decoupling behaviour for large BSM masses.

Changes
-------

* GM2Calc_ is now an external (optional) dependency.  It can be installed
  via Conan_.  FlexibleSUSY requires GM2Calc version 1.7.0 or higher.

Fixed bugs
----------

* [commit ab8d412c6]: Fix compilation error in CP-violating models
  where the pole mass of a scalar particle is calculated at
  ``LowPrecision``.

* [commit 8a93671da]: Fix non-convergence of QedQcd::to(scale)
  function when scale is greater than the top pole mass.


FlexibleSUSY 2.5.0 [June, 20 2020]
==================================

New features
------------

* Added support for the `COLLIER <https://collier.hepforge.org/>`_
  [`arXiv:1604.06792 <https://arxiv.org/abs/1604.06792>`_]
  Passarino-Veltman loop function library.  The COLLIER support can be
  activated by the following ``configure`` command::

      ./configure --with-loop-libraries=collier [...]

  See ``./configure --help`` and `README.rst <README.rst>`_ for
  further information.

  Note: COLLIER can be automatically installed via::

      conan install . --build=missing

  The loop function library to use at run-time can be selected by
  setting the flag ``FlexibleSUSY[31]`` accordingly in the SLHA input
  record (0 = SOFTSUSY, 1 = COLLIER, 2 = LoopTools, 3 = FFLite).  In
  the Mathematica interface, chose ``loopLibrary -> [...]``
  accordingly.

  Thanks to Uladzimir Khasianevich.

* Added calculation of :math:`$b \to s \gamma$`.  Currently only
  diagrams with scalars and fermions in the loop are supported.  See
  `doc/observables/b_physics.rst <doc/observables/b_physics.rst>`_ for
  further details.

  Thanks to Kien Dang Tran.

* New calculation of the W boson pole mass with decoupling behaviour
  for large BSM masses.

  Thanks to Markus Bach.

Changes
-------

* [commit c5b7e4a8b]: Rename FlexibleSUSY symbol ``Temporary`` to
  ``FSTemporary`` in order to avoid a conflict with an internal
  mathematica symbol.

* The C++ interface for the one-loop integrals has been changed to
  allow switching between the used loop library at run-time. See
  `doc/add_loop_library.rst <doc/add_loop_library.rst>`_ and
  `src/loop_libraries/loop_library_interface.hpp
  <src/loop_libraries/loop_library_interface.hpp>`_ for further
  technical details.

  Thanks to Uladzimir Khasianevich.

* Changed code organization of ``NPointFunctions`` module: improved
  speed of ``C++`` calculations, improved maintainability of the
  metacode.

* Improved performance of ``flexiblesusy-config`` script.

* Improved performance of 1-loop threshold functions from
  [`arXiv:1407.4081 <https://arxiv.org/abs/1407.4081>`_], used in
  HSSUSY.

* ``make all-test`` now returns early and with a non-zero exit code when a
  test fails.  Use ``make -k all-test`` to force running of all tests.

* When installing the dependencies with Conan_, the `Eigen 3`_ library
  from the Conan repository is preferred over the one installed in the
  system directories.

* Improved performance and compile-time of the 2-loop MSSM threshold
  corrections.

* Improved compile time.

* Updated GM2Calc to version 1.6.0.

Fixed bugs
----------

* [commit 6d4310f6a]: Fix linking error with LoopTools on some
  platforms by linking with libquadmath when necessary.

* Fixed numerical instability of SOFTSUSY's B0 function.

* Fixed run-time error on 32-bit ARM platforms

FlexibleSUSY 2.4.2 [April, 10 2020]
===================================

Fixed bugs
----------

* [commit de7091b0d]: Fixed setting of threshold correction flags with
  clang++ 7.0.

* [commit 23f66e54c]: Fixed compilation error of LibraryLink on
  platforms where `mint = long long`.

FlexibleSUSY 2.4.1 [October, 16 2019]
=====================================

New features
------------

* The 4-loop SM-QCD threshold corrections O(αs^4) to the strong
  coupling `[hep-ph/0512060] <https://arxiv.org/abs/hep-ph/0512060>`_
  can be added by setting ::

      UseSMAlphaS4Loop = True

  in the model file.

* New module ``meta/SM/as_4loop_qcd.m`` with 4-loop SM-QCD threshold
  corrections O(αs^4) to the strong coupling `[hep-ph/0512060]
  <https://arxiv.org/abs/hep-ph/0512060>`_.

* New module ``meta/LoopFunctionsZeroMomentum.m`` with
  Passarino-Veltman 1-loop functions for vanishing external momenta.

Fixed bugs
----------

* [commit c06e57497]: The sign of 2- and 3-loop pure QCD threshold
  corrections for αs in the Standard Model has been corrected.  The
  effect is of the order 50 MeV w.r.t. the Higgs pole mass.

* [commit bedc5b83f]: ``./createmodel`` returned an error when the
  ``models`` directory was empty.


FlexibleSUSY 2.4.0 [August, 04 2019]
====================================

New features
------------

* Implementation of the 4-loop O(αs^4) contributions to the running
  MS-bar top mass of the Standard Model from [`1604.01134
  <https://arxiv.org/abs/1604.01134>`_, `1502.01030
  <https://arxiv.org/abs/1502.01030>`_, `1606.06754
  <https://arxiv.org/abs/1606.06754>`_].  The contributions can be
  enabled in SM-like models by setting the flag::

      UseYukawa4LoopQCD = True

  or::

      UseYukawa4LoopQCD = Automatic

  The 4-loop threshold correction is taken into account at run-time if
  both the global threshold correction loop order flag
  (``FlexibleSUSY[7]`` or ``thresholdCorrectionsLoopOrder``) and the
  individual top Yukawa coupling threshold correction flag
  (``FlexibleSUSY[24]`` or ``thresholdCorrections``) are set to a
  value > 3.

  Example (SLHA input file)::

      Block FlexibleSUSY
          7   4          # global threshold corrections loop order flag
         24   124111321  # individual threshold correction loop orders

  Example (Mathematica interface)::

      fsSettings = {
          thresholdCorrectionsLoopOrder -> 4,
          thresholdCorrections -> 124111321,
          ...
      }

* Implementation of 3-loop contributions O(αb,ατ) to the Standard
  Model beta functions from [`1604.00853
  <https://arxiv.org/abs/1604.00853>`_].

* Implementation of the 2-loop O(αt αs + αt^2) contributions to the
  running MS-bar top mass of the Standard Model from [`1604.01134
  <https://arxiv.org/abs/1604.01134>`_].  The contributions can be
  enabled in SM-like models by setting the flag::

      UseSMYukawa2Loop = True

  Note that FlexibleSUSY must be configured with TSIL_ to use these
  corrections, see `README.rst <README.rst>`_.  Furthermore TSIL_ must
  be compiled with ``-fPIC``, which can be achieved by setting in the
  TSIL_ ``Makefile``::

      TSIL_OPT = -O3 -funroll-loops -fPIC

* The libraries required to build FlexibleSUSY can now be installed
  via the Conan_ package manager, see the `README.rst <README.rst>`_
  for more details.

  Example::

      # install Conan (if not already installed)
      pip install conan

      # add remote repository conan-hep (if not already done)
      conan remote add conan-hep https://api.bintray.com/conan/expander/conan-hep

      # install required libraries
      conan install . --build=missing

* The output of ``make`` is now non-verbose by default.  To enable
  verbose ``make`` output run::

      make VERBOSE=1

* New non-SUSY model LeptoSplitMSSM with light 1st and 2nd generation
  sleptons and light charginos and neutrinos.

  Thanks to Fabian Esser.

Changes
-------

* The C++ language version has been increased to C++14.  As a result,
  a C++14-compatible compiler is required to compile FlexibleSUSY.
  This is the case for

  - g++ >= 5.0.0
  - clang++ >= 3.8.1
  - icpc >= 17.0.0

* The support for BLAS/LAPACK as linear algebra libraries has been
  dropped.

Fixed bugs
----------

* [commit 3b417122]: MSSMD5O model is fixed so that the initial guess
  of WOp does not depend on uninitialized vu.

  Thanks to Andrew Miller.

* [commit c47ef34a]: In function ``SLHA_io::read_entry``, if there is
  more than one entry with the same key in an SLHA block, use the last
  one.  Note, that ``SLHA_io::read_entry`` has not been used in
  FlexibleSUSY so far.

* [commit eac58a54]: Correcting 2-loop O(ατ^2) threshold corrections
  to the quartic Higgs coupling in HSSUSY.

  Thanks to Emanuele Bagnaschi.

* [commits 01c9471e, e9814ffc] Fix linking problem due to libpthread
  not linked on some platforms.

* [commit 41e13c3f] Fix compatibility with SARAH 4.14.2.  The issue
  arose due to a name clash regarding the Mathematica function
  ``CreateParameterList[]``.

FlexibleSUSY 2.3.0 [January, 22 2019]
=====================================

New features
------------

* Implementation of the 5-loop beta function of the strong gauge
  coupling in the SM from [`1606.08659
  <https://arxiv.org/abs/1606.08659>`_].  The 5-loop contribution is
  enabled in all FlexibleEFTHiggs models by default and can be enabled
  in other SM-like models by setting the flag ::

      UseSM5LoopRGEs = True

  in the corresponding model file.

* An internal FeynArts_/FormCalc_ interface has been added, which
  allows for loop calculations inside FlexibleSUSY's meta code.  This
  interface is currently optional and FlexibleSUSY can be run without
  a FeynArts_/FormCalc_ installation.

Changes
-------

* The documentation of FlexibleSUSY has been extended and changed to
  the `reStructuredText <http://docutils.sourceforge.net/rst.html>`_
  format for easier access.  The documentation root file is
  `README.rst <README.rst>`_.  It can be read online at `github
  <https://github.com/FlexibleSUSY/FlexibleSUSY/blob/development/README.rst>`_
  or locally using for example `restview
  <https://mg.pov.lt/restview/>`_::

      restview README.rst

* The unused file ``test/SOFTSUSY/nmssm1loop.f`` has been removed.

* The calculation of the vertices with the ``CXXDiagrams`` module has
  been improved and is now significantly faster.

Fixed bugs
----------

* [commit e5473865]: Take non-standard normalization of VEVs into
  account in FlexibleEFTHiggs models.

* [commit 79651844]: Avoid linker-specific ``--start-group`` and
  ``--end-group`` in order to make the tests build on MacOS.

* [commits 6a4a32324, 2cdd71861, 90ca05d70]: Compatibility fixes for
  SARAH 4.14.0.

* [commits 65aeb9dc, 89b4000b, e7c87c6d]: Ensure phase factors have
  unit modulus when converting a CKM matrix to PDG conventions in the
  case that cos(theta13) vanishes, and add missing Majorana phases in
  the definition of the PMNS matrix.

* [commits 05664d66c, b6073b112]: Refining criterion for the selection
  of the degenerate mass limit of the 2-loop SQCD correction to the
  top mass in the MSSM.  This change improves the numerical precision
  and the stability of the correction for large SUSY scales above 10
  TeV.

* [commits 41d704f05, e0b468e3a]: Correcting implementation of
  analytic ``B00`` function in ``meta/LoopFunctions.m`` for vanishing
  momentum.

* [commits 4a8b249e0, ff0ca140b]: The speed of the conversion of the
  SARAH-generated beta functions to FlexibleSUSY format has been
  improved.  This change is significant for complicated BSM models
  with many couplings.

* [commit e88c1c8ab]: Fix linking with ifort compiled LoopTools_.


FlexibleSUSY 2.2.0 [August, 26 2018]
====================================

New features
------------

* The symbols ``upQuarksDRbar``, ``downQuarksDRbar``, ``downLeptonsDRbar``
  and ``neutrinoDRbar`` are now accessible in all the individual
  low-scale constraint settings (not only in the ones that set the
  SM-like Yukawa couplings ``Yu``, ``Yd``, ``Ye`` and ``Yv``).

* 3-loop corrections of O(αt^2 αs^2) from [`1807.03509
  <https://arxiv.org/abs/1807.03509>`_] to the quartic Higgs coupling
  of the SM can be used in HSSUSY.  To use the corrections,
  FlexibleSUSY must be configured with `Himalaya 2.0.0
  <https://github.com/Himalaya-Library/Himalaya>`_::

      HIMALAYA_DIR=/path/to/Himalaya-2.0.0

      ./configure --with-models=[...] --enable-himalaya \
         --with-himalaya-incdir=$HIMALAYA_DIR/source/include \
         --with-himalaya-libdir=$HIMALAYA_DIR/build

      export LD_LIBRARY_PATH="$HIMALAYA_DIR/build:$LD_LIBRARY_PATH"

Changes
-------

* If unspecified, the pole mass and EWSB loop order is set to 4 and
  the threshold correction loop order is set to 3.  In this way all
  available loop corrections are enable by default.

Fixed bugs
----------

* [commit a9860038a]: Properly treat ``Re[p]`` and ``Im[p]`` in the
  parameter list of ``FSFindRoot[]`` and ``FSMinimize[]``, when the
  parameter ``p`` has indices.

* [commit 85f145a72]: Speed-up the generation of the C++ code in
  models with complicated boundary conditions, like HSSUSY for
  example.

* [commit 00b6798a7]: Speed-up the generation of the C++ code with
  Mathematica 11.3.

  Thanks to Wojciech Kotlarski.

* [commit f2b91c358]: Flag error when non-perturbative corrections
  appear in calculation of Weinberg angle.

* [commits 38e5b30, 5c64b0c]: Pick correct neutrino mass eigenstate
  in Delta_VB calculation in models with neutrino mixing.  This
  avoids a division by zero if neutrinos are strongly mixed.

* [commit 8d508521d]: Correcting 4-loop beta function of the Standard
  Model top Yukawa coupling.  Note: A factor yt is missing in the
  expression betaytl4 in the file
  `ttp16_008.m <https://www.ttp.kit.edu/Progdata/ttp16/ttp16-008/ttp16_008.m>`_.
  This factor yt is present in Eq.(3.5) of
  `1604.00853 <https://arxiv.org/abs/1604.00853>`_.

* [commit a2de8a30d]: Stripping leading/trailing whitespace from
  system directory paths used in the configure script.

* [commit 7da3f384d]: Don't extract local const references from a sum
  of expressions because the sum may accidentally be zero.

* [commit 35d4f1952]: Correcting re-scaling factor of the 2-loop
  singlet tadpole in the NMSSM.

  Thanks to Sebastian Pögel.

* [commit a9047718d]: Disable multi-threading when LoopTools is used
  to avoid race conditions.  Note that LoopTools is thread-unsafe,
  because it accepts the renormalization scale via a global variable.

* [commit e31280702]: Correcting 2-loop O(αt αs) threshold
  corrections in the THDM-like EFTs of the MSSM (THDMIIMSSMBC\*,
  HTHDMIIMSSMBC, HGTHDMIIMSSMBC\*).

  Note: The distribution of the sum

      lambda_{345} = lambda_3 + lambda_4 + lambda_5

  (see Eq.(61) of `1508.00576 <https://arxiv.org/abs/1508.00576>`_)
  onto the individual lambda_{3,4,5} is not unique.  In FlexibleSUSY's
  THDM-like models we now chose the same distribution as in MhEFT_ 1.0
  and 1.1.

  Thanks to Jobst Ziebell.

* [commit 8eba91256]: Correcting ``IsMassless[]`` function for ghost
  fields.

  Thanks to Wojciech Kotlarski.


FlexibleSUSY 2.1.0 [March, 05 2018]
===================================

New features
------------

* Allow user to perform replacements on beta functions,
  self-energies/tadpoles and vertices.  The replacement rules are
  specified as::

      FSBetaFunctionRules = {
          {g1 -> 0, g2 -> 0}, (* applied to 1L beta functions *)
          {g1 -> 0, g2 -> 0}, (* applied to 2L beta functions *)
          {g1 -> 0, g2 -> 0}  (* applied to 3L beta functions *)
      };

      FSSelfEnergyRules = {
          (* applied to 1L self-energies/tadpoles *)
          { (Mass|Mass2)[VZ|gZ] -> 0 }
      };

      (* applied to all vertices *)
      FSVertexRules = { g1 -> 0, g2 -> 0 };

* Adding three new input parameters to the HSSUSY model file which
  can be used to estimate the theoretical uncertainty:

  - By setting ``EXTPAR[201]`` to ``0`` or ``1``, the parametrization of the
    2-loop threshold correction to lambda can be switched between
    yt(SM,MS-bar) and yt(MSSM,DR-bar).

  - By setting ``EXTPAR[202]`` to ``0`` or ``1``, the parametrization of the
    2-loop threshold correction to lambda can be switched between
    DR-bar or on-shell stop mass parameters.

  - A non-zero value of ``EXTPAR[203]`` is interpreted as matching
    scale Q_match.  ``EXTPAR[203] = 0`` corresponds to Q_match =
    MSUSY.

  ================== ==================== ============================
   SLHA input field   Mathematica symbol   Description
  ================== ==================== ============================
   ``EXTPAR[201]``    ``DeltaYt``          0 = yt(SM), 1 = yt(MSSM)
   ``EXTPAR[202]``    ``DeltaOS``          0 = OS stops, 1 = DR stops
   ``EXTPAR[203]``    ``Qmatch``           matching scale
  ================== ==================== ============================

* The Mathematica script
  ``model_files/HSSUSY/HSSUSY_uncertainty_estimate.m`` has been added.
  The script defines the ``CalcHSSUSYDMh[]`` function, which performs an
  uncertainty estimate of the predicted SM-like Higgs mass.  The
  three sources of uncertainty defined in [1504.05200] are taken into
  account: SM uncertainty, EFT uncertainty and SUSY uncertainty.  See
  ``?CalcHSSUSYDMh`` for more information.

* The Mathematica script
  ``model_files/MSSMEFTHiggs/MSSMEFTHiggs_uncertainty_estimate.m`` has
  been added.  The script defines the ``CalcMSSMEFTHiggsDMh[]`` function,
  which performs an uncertainty estimate of the predicted SM-like
  Higgs mass.  Two sources of uncertainty defined in [1609.00371] are
  taken into account: SM uncertainty and SUSY uncertainty.  See
  ``?CalcMSSMEFTHiggsDMh`` for more information.  Note, that there is no
  "EFT uncertainty" in MSSMEFTHiggs, because all 1-loop v^n/MS^n
  terms are included.

* The Mathematica script
  ``model_files/NUHMSSMNoFVHimalaya/NUHMSSMNoFVHimalaya_uncertainty_estimate.m``
  has been added.  The script defines the
  ``CalcNUHMSSMNoFVHimalayaDMh[]`` function, which performs an
  uncertainty estimate of the predicted SM-like Higgs mass.  The
  uncertainty is estimated by:
  1) varying the renormalisation scale,
  2) changing the top Yukawa coupling by higher orders (if available) and
  3) changing the stong coupling by higher orders.

* Implementing 2-loop effective potential contributions to the Higgs
  pole mass in the Standard Model of O((αt+αb)^2 + αb αs + ατ^2).
  These corrections are enabled in all FlexibleEFTHiggs models by
  default and can be enabled in other SM-like models by setting the
  flag
  ::

      UseHiggs2LoopSM = True

  in the corresponding model file.  At run-time these corrections
  (and the O(αt αs) contributions) are enabled when the following
  switches are set in the SLHA input file::

      Block FlexibleSUSY
          4   2   # pole mass loop order
          5   2   # EWSB loop order
          8   1   # Higgs 2-loop corrections O(alpha_t alpha_s)
          9   1   # Higgs 2-loop corrections O(alpha_b alpha_s)
         10   1   # Higgs 2-loop corrections O((alpha_t + alpha_b)^2)
         11   1   # Higgs 2-loop corrections O(alpha_tau^2)

  or in the Mathematica interface::

      FSSMOpenHandle[
         fsSettings -> {
           poleMassLoopOrder -> 2,            (* FlexibleSUSY[4] *)
           ewsbLoopOrder -> 2,                (* FlexibleSUSY[5] *)
           higgs2loopCorrectionAtAs -> 1,     (* FlexibleSUSY[8] *)
           higgs2loopCorrectionAbAs -> 1,     (* FlexibleSUSY[9] *)
           higgs2loopCorrectionAtAt -> 1,     (* FlexibleSUSY[10] *)
           higgs2loopCorrectionAtauAtau -> 1, (* FlexibleSUSY[11] *)
         }, ...
      ];

* Implementation of the strong corrections to the 4-loop beta
  functions of the strong gauge, Yukawa and quartic Higgs couplings
  in the SM from [1508.00912, 1604.00853, 1508.02680].  These 4-loop
  beta function contributions are enabled in all FlexibleEFTHiggs
  models by default and can be enabled in other SM-like models by
  setting the flag
  ::

      UseSM4LoopRGEs = True

  in the corresponding model file.

  Many thanks to Alexander Bednyakov for providing the expression for
  the 4-loop beta function for the strong gauge coupling.

* Implementing 4-loop effective potential contributions to the Higgs
  pole mass in the Standard Model from
  `1508.00912 <https://arxiv.org/abs/1508.00912>`_.  The 4-loop
  contributions are enabled in all FlexibleEFTHiggs models by default
  and can be enabled in other SM-like models by setting the flag
  ::

      UseHiggs4LoopSM = True

  in the corresponding model file.

Fixed bugs
----------

* [commit b85e723]: Fix diagonalization of complex symmetric
  matrices when some of the eigenvalues are degenerate.

* [commit d00b4f5]: Extract electric charge from
  particle-anti-particle-photon vertex if the user has not defined
  the electric charge in SARAH's particles.m file.

* [commits 398bb00, d1699bf]: Correcting CKM mixing of up-type
  quarks at the low-energy scale and of the soft-breaking parameters
  at the GUT scale in the CMSSMCKM.

* [commit c95a9b81]: Fix compilation error in 4-scalar
  couplings in models with scalar color triplets due to an unresolved
  SARAH Clebsch-Gordan coefficient ``CG[__][__]``.

* [commit c053fbab]: Adding missing particle multiplicity
  factor w.r.t. unbroken non-abelian non-SM gauge groups in the
  low-energy 1-loop threshold corrections for αem and αs.
  This bugfix affects BSM models with additional unbroken non-abelian
  gauge groups.

* [commit a1fa5e7f]: Fix multiple local definitions of EWSB
  output parameters in models with complex parameters.

  Thanks to Simonas Drauksas.

* [commit c275b60]: Fix linking error on Darwin platforms.

* [commit dd4292a]: Adding the user-defined ``$(CXXFLAGS)`` to
  the command that creates ``config/depgen.x`` in order to avoid
  linking errors on machines where the ``-parallel`` flag is needed
  during linking.

* [commit 996caef]: Workaround intel compiler / Eigen bug in
  ``allFinite()`` function, which may affect FS output.


FlexibleSUSY 2.0.1 [October, 20 2017]
=====================================

New features
------------

* For each FlexibleSUSY ``<model>`` the TeX file
  ``<model>/<model>_references.tex`` is created, which contains
  ``\cite{}`` commands with references to be cited.  Note, that the
  references to be cited are model-specific due to the different
  switches in the FlexibleSUSY model files.

Fixed bugs
----------

* [commit 682de11c]: Include 2-loop gluino contribution in the
  extraction of yt from the top pole mass in the split-MSSM, Eq.(4.7)
  of `1312.5220 <https://arxiv.org/abs/1312.5220>`_, if
  ``UseHiggs3LoopSplit == True``.

  Thanks to Pietro Slavich.

* [commit a783e318]: Distinguish between tree- and loop-level EWSB
  failures, so problem points where only one fails (but not the
  other) get handled properly.

* [commits 88009cac, 5ac9366c]: Now configure script does not hang
  even if Mathematica fails to find a valid license.  The script does
  not quit even if Mathematica does not meet the version requirement,
  unless ``--enable-meta`` or ``--enable-librarylink`` is given.

  Thanks to Anders Kvellestad.


FlexibleSUSY 2.0.0 [October, 10 2017]
=====================================

New features
------------

* The weak mixing angle can now be calculated from the muon decay
  constant at the full 1-loop level (including flavour mixing
  effects) in a wide range of models.  2-loop corrections of the
  order O(αem αs + αt^2) are taken into account, if
  applicable.

  The method to calculate the weak mixing angle can be chosen in the
  model file by setting the variable ``FSWeakMixingAngleInput`` to
  either Automatic, ``FSFermiConstant`` or ``FSMassW``.  If
  ``FSWeakMixingAngleInput == FSFermiConstant``, then the muon decay
  constant will be used to determine the weak mixing angle.  If
  ``FSWeakMixingAngleInput == FSMassW``, then the W mass will be used.
  If ``FSWeakMixingAngleInput == Automatic`` (this is the default),
  then most precise applicable method is chosen automatically.

  Example::

      FSWeakMixingAngleInput = Automatic; (* recommended *)

  The variable ``FSWeakMixingAngleOptions`` has been removed and can no
  longer be used.

* BSM contributions to the anomalous magnetic moment of the muon, aµ,
  at the 1L level in any given BSM model.  Note: Diagrams with non-SM
  vector bosons are not taken into account.

  In order to let FlexibleSUSY calculate aµ, the symbol
  ````FlexibleSUSYObservable``aMuon```` must be written into an SLHA
  output block in the ``ExtraSLHAOutputBlocks`` variable in the
  FlexibleSUSY model file.

  Example::

      ExtraSLHAOutputBlocks = {
         {FlexibleSUSYLowEnergy,
            {{21, FlexibleSUSYObservable``aMuon}}}
      };

  Thanks to Jobst Ziebell.

* BSM contributions to the electric dipole moment of fermions at the
  1L level in any given BSM model.  Note: Diagrams with non-SM vector
  bosons are not taken into account.

  In order to let FlexibleSUSY calculate the EDM of a fermion F, the
  symbol ````FlexibleSUSYObservable``EDM[F]```` must be written into an
  SLHA output block in the ExtraSLHAOutputBlocks variable in the
  FlexibleSUSY model file.  If F is a multiplet, the field index must
  be specified, for example ````FlexibleSUSYObservable``EDM[F[1]]```` for
  the first field in the multiplet.

  Example::

      ExtraSLHAOutputBlocks = {
         {FlexibleSUSYLowEnergy,
            {{23, FlexibleSUSYObservable``EDM[Fe[1]]},
             {24, FlexibleSUSYObservable``EDM[Fe[2]]},
             {25, FlexibleSUSYObservable``EDM[Fe[3]]} } }
      };

  Thanks to Jobst Ziebell.

* New functions, ``FS<model>GetProblems[]``, ``FS<model>GetWarnings[]``
  and ``FS<model>ToSLHA[]``, have been added to FlexibleSUSY's spectrum
  generator Mathematica interface.  The first two functions return
  details about problems / warnings for the given parameter point.
  The third one formats the output according to the SLHA standard.

* 3-loop beta functions (if available) are calculated in parallel if
  multi-threading is enabled.  This leads to a ~25% speed improvement
  in the MSSM when 3-loop RG running is used.

* Support for SLHA-2 input block ``IMEXTPAR``.

* The full 2-loop O(αs^2) corrections to the DR-bar top and bottom
  Yukawa couplings [hep-ph/0210258, hep-ph/0507139, hep-ph/0707.0650]
  can be added by setting
  ::

      UseMSSMYukawa2Loop = True

  in the model file.

  Thanks to Alexander Bednyakov for providing the expressions.

* The full 2-loop O(αs^2 + αt αs + αb αs) corrections to the strong
  coupling [hep-ph/0509048, arXiv:0810.5101, arXiv:1009.5455] can be
  added by setting
  ::

      UseMSSMAlphaS2Loop = True

  in the model file.

  Thanks to Ben Allanach for providing the expressions, which have
  been extracted from SOFTSUSY 4.0.1.

* The 2- and 3-loop SM-QCD threshold corrections O(αs^2 + αs^3)
  to the strong coupling
  `[hep-ph/0004189] <https://arxiv.org/abs/hep-ph/0004189>`_ can be
  added by setting
  ::

      UseSMAlphaS3Loop = True

  in the model file.

* The SQLite database output now contains the MS-bar/DR-bar mass
  spectrum and mixing matrices, in addition to the pole mass
  spectrum.

* The loop orders of the threshold corrections of the SM(5)
  parameters to the BSM model can now be selected individually by
  using the flag ``FlexibleSUSY[24]`` in the SLHA input file or the
  thresholdCorrections variable in the Mathematica interface.  The
  given value consists of 9 digits, each one representing the
  threshold correction loop order of a parameter, as shown in the
  following table.  The default value is ``123111321``, which
  corresponds to the loop orders given in the table.

  ================== =================================== ==============
   digit position n   default value (prefactor of 10^n)   parameter
  ================== =================================== ==============
   0                  1 (1-loop)                          αem
   1                  2 (2-loop)                          sin(theta\_W)
   2                  3 (3-loop)                          αs
   3                  1 (1-loop)                          m\_Z
   4                  1 (1-loop)                          m\_W
   5                  1 (1-loop)                          m\_h
   6                  3 (3-loop)                          m\_t
   7                  2 (2-loop)                          m\_b
   8                  1 (1-loop)                          m\_τ
  ================== =================================== ==============

* An additional boundary value problem solution algorithm, based on
  expanding the soft SUSY breaking or dimensionful parameters in
  terms of semi-analytic solutions to the RGEs, can now be used to
  calculate the spectrum in a model.

  The boundary value solver algorithms to be used in a model can be
  specified by setting the variable ``FSBVPSolvers`` to be a list
  containing all of the desired solvers in the model file.  By
  default, this is set to ``FSBVPSolvers = { TwoScaleSolver }``,
  corresponding to only the two-scale solver being enabled.

  Example: To enable only the semi-analytic solver instead, the
  model file should contain the setting
  ::

      FSBVPSolvers = { SemiAnalyticSolver };

  Currently, the semi-analytic solver can be used in models where
  all of the parameters to be expanded are fixed in the same
  boundary condition, such as the CMSSM or CNMSSM.

* The 3-loop corrections to the Standard Model Higgs mass of the
  order O(αt^3 + αt^2 αs + αt αs^2) of
  `1407.4336 <https://arxiv.org/abs/1407.4336>`_ can be taken into
  account by setting
  ::

      UseHiggs3LoopSM = True;

  in the FlexibleSUSY model file.  In addition, the pole mass loop
  order must be set to a value greater or equal to 3 to switch the
  corrections on (SLHA input: ``FlexibleSUSY[4]``, Mathematica
  interface: poleMassLoopOrder).  To switch on/off the individual
  3-loop contributions, the SLHA input flags ``FlexibleSUSY[26-29]`` or
  the Mathematica symbols
  ::

      higgs3loopCorrectionAtAsAs
      higgs3loopCorrectionAbAsAs
      higgs3loopCorrectionAtAtAs
      higgs3loopCorrectionAtAtAt

  can be used.

* In the MSSM, the 3-loop corrections O(αt αs^2) and O(αb αs^2) to the
  Higgs pole mass from Ref. `1005.5709
  <https://arxiv.org/abs/1005.5709>`_ can be taken into account.  The
  corrections are taken from the Himalaya package `1708.05720
  <https://arxiv.org/abs/1708.05720>`_.  Himalaya can be downloaded
  from https://github.com/jklappert/Himalaya .

  To build Himalaya, run::

      cd $HIMALAY_PATH
      mkdir build
      cd build
      cmake ..
      make

  where ``$HIMALAY_PATH`` is the path to the Himalaya package.

  To enable the 3-loop corrections in a FlexibleSUSY model, set the
  following flag in the FlexibleSUSY model file::

      UseHiggs3LoopMSSM = True;

  In addition, we strongly recommend to set::

      UseHiggs2LoopMSSM = True;
      EffectiveMu = \[Mu]; (* chose sign convention for mu parameter *)
      UseMSSMYukawa2Loop = True;
      UseMSSMAlphaS2Loop = True;
      UseMSSM3LoopRGEs = True;

  There are already three model files with all these corrections
  enabled: MSSMNoFVatMGUTHimalaya, MSSMNoFVHimalaya,
  NUHMSSMNoFVHimalaya.

  To build the FlexibleSUSY spectrum generator with the 3-loop
  corrections from Himalaya, the location of the Himalaya library and
  the Himalaya header files must be passed to the configure script::

      ./configure --with-models=[...] \
         --enable-himalaya \
         --with-himalaya-incdir=$HIMALAY_PATH/source/include \
         --with-himalaya-libdir=$HIMALAY_PATH/build
      make

  To enable the 3-loop corrections at run-time, the following flags
  should be set in the SLHA input::

      Block FlexibleSUSY
          4   3          # pole mass loop order
          5   3          # EWSB loop order
          6   3          # beta-functions loop order
          7   2          # threshold corrections loop order
          8   1          # Higgs 2-loop corrections O(alpha_t alpha_s)
          9   1          # Higgs 2-loop corrections O(alpha_b alpha_s)
         10   1          # Higgs 2-loop corrections O((alpha_t + alpha_b)^2)
         11   1          # Higgs 2-loop corrections O(alpha_tau^2)
         24   123111221  # individual threshold correction loop orders
         25   0          # ren. scheme for Higgs 3L corrections (0 = DR, 1 = MDR)
         26   1          # Higgs 3-loop corrections O(alpha_t alpha_s^2)
         27   1          # Higgs 3-loop corrections O(alpha_b alpha_s^2)

  In FlexibleSUSY's Mathematica interface, the following settings
  should be used::

      fsSettings -> {
          poleMassLoopOrder -> 3,            (* FlexibleSUSY[4] *)
          ewsbLoopOrder -> 3,                (* FlexibleSUSY[5] *)
          betaFunctionLoopOrder -> 3,        (* FlexibleSUSY[6] *)
          thresholdCorrectionsLoopOrder -> 2,(* FlexibleSUSY[7] *)
          higgs2loopCorrectionAtAs -> 1,     (* FlexibleSUSY[8] *)
          higgs2loopCorrectionAbAs -> 1,     (* FlexibleSUSY[9] *)
          higgs2loopCorrectionAtAt -> 1,     (* FlexibleSUSY[10] *)
          higgs2loopCorrectionAtauAtau -> 1, (* FlexibleSUSY[11] *)
          thresholdCorrections -> 123111221, (* FlexibleSUSY[24] *)
          higgs3loopCorrectionRenScheme -> 0,(* FlexibleSUSY[25] *)
          higgs3loopCorrectionAtAsAs -> 1,   (* FlexibleSUSY[26] *)
          higgs3loopCorrectionAbAsAs -> 1,   (* FlexibleSUSY[27] *)
      }

* Adding complete 1-loop O(ατ + αb) and complete 2-loop O((αt +
  αb)^2 + ατ^2) threshold corrections for lambda(MSUSY) to the HSSUSY
  model file from [arXiv:1703.08166].  Many thanks to Pietro Slavich
  and Emanuele Bagnaschi for providing the expressions.

  Note: 5 new flags are introduced to enable/disable the individual
  2-loop corrections.  In the SLHA input the flags which control the
  inclusion of 2-loop corrections are::

      Block EXTPAR                 # Input parameters
        100   2                    # LambdaLoopOrder
        101   1                    # TwoLoopAtAs
        102   1                    # TwoLoopAbAs
        103   1                    # TwoLoopAtAb
        104   1                    # TwoLoopAtauAtau
        105   1                    # TwoLoopAtAt

  In the Mathematica interface the flags which control the inclusion
  of 2-loop corrections are::

      handle = FSHSSUSYOpenHandle[
         fsModelParameters -> {
            ...
            LambdaLoopOrder -> 2,
            TwoLoopAtAs -> 1,
            TwoLoopAbAs -> 1,
            TwoLoopAtAb -> 1,
            TwoLoopAtauAtau -> 1,
            TwoLoopAtAt -> 1
         }
      ]

* Adding the new input parameter DeltaEFT to the HSSUSY spectrum
  generator to allow the user to estimate the EFT uncertainty.  Each
  1-loop term in the threshold correction for lambda(MS) is
  multiplied by the factor (1 + DeltaEFT v^2/MS^2).  Thus, the
  standard calculation of HSSUSY is obtained by DeltaEFT = 0
  (default).  Set ``DeltaEFT = 1`` to obtain an alternative Higgs pole
  mass with a shifted threshold correction to estimate the effect of
  the missing terms of O(v^2/MS^2).

Changes
-------

* The interface for adding constraints and matching conditions to the
  Two_scale_solver class has been simplified.  Constrains and
  matching conditions are now added using the ``add()`` function.  The
  added constraints and matching conditions are imposed in the given
  order.

  Example: To first impose the low-scale, then the high-scale and
  finally the susy-scale constraint call::

      solver.add(&low_scale_constraint, &model);
      solver.add(&high_scale_constraint, &model);
      solver.add(&susy_scale_constraint, &model);

* The readability of the vertices and the self-energies has been
  improved by using the ``SUM()`` and ``IF()`` macros.

* In FlexibleEFTHiggs models, the Standard Model parameters are
  written to the SLHA output in addition to the BSM parameters.

* The return value of ``FS<model>CalculateSpectrum[]`` and
  ``FS<model>CalculateObservables[]`` has been changed.  They have now
  the structure::

      { <model> -> { model parameters ... } }

  In FlexibleEFTHiggs models, the Standard Model parameters are
  returned in addition and the output has the form::

      { <model> -> { model parameters ... },
        StandardModel -> { ... } }

* In multi-threading mode pole masses are calculated using a thread
  pool instead of spawning threads manually.  This avoids over
  subscription on machines with very few CPU cores.

* The performance of FlexibleEFTHiggs has been improved by around 20%
  by using a faster implementation of the B1 loop function in the
  limit of vanishing momentum and non-zero masses.

* [commit b5cad9e]: Automatically chose the maximum number of EWSB
  and pole mass iterations based on the user-defined precision goal.
  This change leads to a performance improvement for some parameter
  points where the EWSB equations cannot be fulfilled.

* The legacy module and most SOFTSUSY components have been removed.

* All gauge couplings written to the GAUGE block in the SLHA output
  are now unnormalized.  Before, only the hypercharge gauge coupling
  was written as unnormalized in the GAUGE block.  Note: Internally,
  FlexibleSUSY uses normalized gauge couplings only.  In order to
  write the normalized gauge couplings to the SLHA output, a separate
  output block should be created.

  Example::

      ExtraSLHAOutputBlocks = {
         {GAUGENORM, (* contains normalized gauge couplings *)
                 {{1, g1},
                  {2, g2},
                  {3, g3},
                  {4, gN} } }
      };

* [commit 9bfd5f1]: tan(beta)-enhanced contributions to the
  down-lepton Yukawa couplings are now resummed.

* [commit 52faaa7]: The symbol SUSYScaleMatching has been renamed to
  MatchingScaleInput, to express that it is imposed at the matching
  scale, which is in general not equal to the SUSYScale.

* Update to GM2Calc_ 1.3.3.

Fixed bugs
----------

* [commits be8f35b, 3432967]: Improve the stability of the algorithm
  which solves the EWSB conditions.  The more stable algorithm leads
  to a faster convergece of the overall iteration in scenarios where
  the EWSB conditions don't have a solution or the solution is hard
  to find.

  Thanks to Peter Athron and Pat Scott.

* [commit 0cb4042]: Matrix products of the form ``A*B`` in the boundary
  conditions are now interpreted as element-wise products (as in
  Mathematica).  For genuine matrix products use ``MatMul[A,B]`` or
  ``A.B``.

* [commits 9738ba1, 118a9a70]: Catch potential numerical
  instabilities during mass matrix diagonalization, which may result
  in eigenvectors with magnitude larger than 1.


FlexibleSUSY-1.7.5 [September, 05 2017]
=======================================

* Bugfix [commit 03e9265]: Correcting wrong vertex between
  chargino-smuon-neutrino and chargino-muon-sneutrino in muon decay.
  Thanks to Markus Bach.

* Bugfix [commit f3f3850]: Correcting coefficient in complex
  dilogarithm.

* Bugfix [commit d8d8c0c]: Make LibraryLink ``Set[]`` functions accept
  matrix-valued parameters.

* Bugfix [commit 072be7e]: Enable 3-loop RGEs in HSSUSY by default.


FlexibleSUSY-1.7.4 [April, 12 2017]
===================================

* Bugfix [commit f434e30]: Rename internal IndexSum symbol which
  conflicts with SARAH version 4.11.0 and higher.

* Bugfix [commit b8d5dcf]: Correcting gauge-dependent term in 2-loop
  beta function of SM vacuum expectation value after a corresponding
  bugfix in SARAH 4.11.0.  This bugfix affects the Higgs mass
  prediction with FlexibleEFTHiggs by around 10 MeV.


FlexibleSUSY-1.7.3 [February, 27 2017]
======================================

* Change [commit 43bb03a]: FlexibleSUSY now aborts the code
  generation if the user tries to fix an unknown parameter in a
  constraint.  (Before this commit, FlexibleSUSY did only print a
  warning.)

* Change [commit cff40dd]: Catch non-numeric user input to the
  LibraryLink interface functions.

* Bugfix [commit 4a5ada7]: Adding missing return statement in
  function ``recalculate_mw_pole()``.  This bug was only present if the
  W pole mass is used as input (not GF).

* Bugfix [commit bd5ee68]: Correctly handle whitespace in directory
  names inside the configure script and search for headers in
  ``$CPATH`` and ``$CPLUS_INCLUDE_PATH`` .

  Thanks to Joshua Ellis.

* Bugfix [commit bc770ae]: Ensure that phase of (complex) mu
  parameter has magnitude 1 in the CMSSMCPV.
  Thanks to Jobst Ziebell.

* Bugfix [commit beb4683]: Accept SLHA output blocks specified as
  strings (not symbols).
  Thanks to Joshua Ellis.

* Bugfix: Implement missing limits of threshold correction functions
  from arXiv:1407.4081.

* Bugfix [commit 581080f]: Catch further NaNs from inside the MSSM 2L
  Higgs mass routines of Pietro Slavich.


FlexibleSUSY-1.7.2 [December, 15 2016]
======================================

* Feature [commit b052e35]: New flag ``FlexibleSUSY[23]`` to disable
  the pole mass calculation of the non-SM particles.  This flag is
  useful in FlexibleEFTHiggs, when the SUSY scale is so high that the
  non-SM particle masses become unreliable or tachyonic: If a non-SM
  pole mass becomes tachyonic (maybe because the loop corrections
  become too large) FlexibleSUSY would flag the given parameter point
  as unphysical.  However, one might still be interested in the value
  of the SM-like Higgs mass, which is valid in FlexibleEFTHiggs even
  for very large SUSY scales.  In such a case ``FlexibleSUSY[23]``
  could be set to 0 to suppress the calculation of the non-SM pole
  masses.

* Feature [commit 998f11e]: Slightly improved speed of the RG
  running.

* Change [commit 189f508]: Speed-up the calculation of the 2L Higgs
  mass corrections in the MSSM and NMSSM, if multi-threading is used,
  by locking the mutex only for the O(αt αt) corrections.

* Change: The limits sin(2 theta) = 0 and m\_stop1 = m\_stop2 have
  been implemented for the 2L O(αt αs) Higgs pole mass corrections in
  the MSSM to avoid numeric instabilities.

* Bugfix [commit 20f169f]: Re-calculate W pole mass in
  FlexibleEFTHiggs.  Before this commit the electroweak gauge
  couplings in FlexibleEFTHiggs are wrong in scenarios with very
  small αem(MZ) (< 1/1000) and/or a small Z pole mass (< 10 GeV).

* Bugfix [commit 38d17ca]: More reliable convergence criterion for
  FlexibleEFTHiggs for large SUSY scales.  Before this commit, only
  the running BSM masses (at the SUSY scale) have been used as
  convergence criterion.  However, they tend to converge very fast,
  compared to the running SM masses at the electroweak scale.  For a
  more reliable convergence criterion, now both the running BSM and
  SM masses are used.

* Bugfix [commits 5e1b6b3, cc5bfae]: Correction of the 2-loop and
  3-loop QCD corrections to the top pole mass in the Standard Model
  in the MS-bar scheme.  Refs. [hep-ph/9803493, hep-ph/9912391,
  hep-ph/9911434] have expressed the relation between the top pole
  mass and the MS-bar mass in terms of Log[Q^2/Mt^2], where Mt is the
  top pole mass.  Before these commits, FlexibleSUSY used the
  expressions from theses references, but wrote result in terms of
  Log[Q^2/mt^2], where mt is the MS-bar mass, while not accounting
  for the difference between Mt and mt in the logarithms.  This
  bugfix affects the Higgs pole mass at the 3-loop level.

* Bugfix [commit cecff4b]: Flag scalar or vector boson gauge singlet
  tachyons.

* Bugfix [commit 4a3fb5b]: Input tan(beta) at the SUSY scale, instead
  of at the matching scale in the FlexibleEFTHiggs model files.  This
  difference matters when the (unphysical) matching scale is varied
  through ``FlexibleSUSY[19]``.

* Bugfix [commit c35dcb2]: Fixed linking problem of the LibraryLink
  on Mac.

* Bugfix [commits a643be5, cc9ebf1]: Avoid function call ambiguities
  when multiple LibraryLink libraries are loaded into Mathematica at
  the same time.

* Bugfix [commit 1f8e135]: Correcting ``FS<model>Set[]`` function for
  models with matrix-valued parameters.

* Bugfix [commit 4097708]: The generated LibraryLink files are now
  added to the model tarball created by ``make pack-<model>-src``.


FlexibleSUSY-1.7.1 [October, 15 2016]
=====================================

* Change [commit b1efa8c]: Updated to GM2Calc 1.3.0.

* Change [commit 05d8e11]: The loop order of the BSM top Yukawa
  coupling at the scale M_SUSY in FlexibleEFTHiggs is now set
  automatically to match the loop order of the matching condition
  from the SM to the BSM model.

  Before this commit, the user had to set ``FlexibleEFTHiggs[13] = 0``
  and ``FlexibleEFTHiggs[20] = 1`` when yt(BSM) should be calculated
  using 1L QCD corrections.  Analogous, the user had to set
  ``FlexibleEFTHiggs[13] = 1`` and ``FlexibleEFTHiggs[20] = 2`` when
  yt(BSM) should be calculated using 2L QCD corrections.  Now,
  ``FlexibleEFTHiggs[13]`` is set automatically to
  ``FlexibleEFTHiggs[20] - 1`` when yt(BSM) is calculated in
  FlexibleEFTHiggs.

* Change [commit b533d67]: Faster calculation of effective vertices h
  -> photon photon and h -> gluon gluon.

* Bugfix [commit 8b04191]: Improve numerical stability of low-scale
  iteration which determines the SM(5) parameters by using a higher
  RG running precision than the precision goal for the convergence.

* Bugfix [commit 44d2f01]: Print SLHA output even if QedQcd class
  throws an exception.


FlexibleSUSY-1.7.0 [September, 19 2016]
=======================================

* Feature: FlexibleSUSY is now able to generate custom spectrum
  generators using the FlexibleEFTHiggs method described in
  [arXiv:1609.00371].  The following FlexibleEFTHiggs example models
  are provided: CMSSMEFTHiggs, MSSMEFTHiggs, MSSMNoFVEFTHiggs,
  NMSSMEFTHiggs, NUHMSSMaltEFTHiggs, MRSSMEFTHiggs, E6SSMEFTHiggs.  A
  documentation of the new model file options to create a custom
  FlexibleEFTHiggs spectrum generator can be found in
  doc/html/FlexibleEFTHiggs.html .

* Feature: FlexibleSUSY now provides a Mathematica interface for the
  generated spectrum generators.  For each model, an example
  Mathematica script

      models/<model>/run_<model>.m

  is generated, which illustrates the usage.  The documentation of
  the Mathematica interface and several examples can be found in
  FlexibleSUSY's HTML documentation.  Please see the section
  "Creating the soucre code documentation" in the README file for a
  description about how to generate the documentation.

* Change: The configure options for creating dynamic libraries and
  statically linked executable have been changed.  By default, static
  FlexibleSUSY libraries and dynamically linked executables are
  created.

  To generate shared FlexibleSUSY libraries, run::

      ./configure --enable-shared-libs ...

  To generate statically linked executables, run::

      ./configure --enable-static ...

  Please refer to the README file for more information.

* Bugfix [commit 39f8d36]: Fix segfault when multi-threading is used
  in statically linked executables.

* Bugfix [commit 3126ac1]: Catch NaNs from inside the MSSM 2L Higgs
  mass routines of Pietro Slavich.

* Bugfix [commit b6db614]: Correcting 2-loop self energy O(αt^2) in
  the Standard Model.  Before, Eq. (20) of
  `1205.6497 <https://arxiv.org/abs/1205.6497>`_ has been used.
  However, this is incorrect, because it includes 2-loop
  contributions from the momentum iteration of the 1-loop self
  energy, which would be double counted, because FlexibleSUSY already
  does a momentum iteration of the 1-loop self energy.  To fix this,
  Eq. (20) of `1504.05200 <https://arxiv.org/abs/1504.05200>`_ has been
  used, which does not include these 2-loop pieces.


FlexibleSUSY-1.6.1 [August, 28 2016]
====================================

* Bugfix [commit db67c81]: Fix compilation with --disable-threads .


FlexibleSUSY-1.6.0 [August, 27 2016]
====================================

* Feature [commit 4e9ef56]: Allow user to access the beta-functions
  of the model parameters on the r.h.s. of the constraints.  BETA[p]
  represents the beta function of the parameter p using the loop
  level given in the SLHA input.  BETA[l,p] represents the l-loop
  beta function of the parameter p.

  Example in the SM::

      HighScaleInput = {
          {\[Lambda], BETA[g1] + BETA[g2] + BETA[1,Yu][3,3]}
      };

* Feature [commit 5e0bca1]: Allow user to add 3-loop QCD corrections
  of `hep-ph/9912391 <https://arxiv.org/abs/hep-ph/9912391>`_ when
  calculating the top pole mass in non-SUSY models.  The 3-loop QCD
  corrections are added if the flag ``FlexibleSUSY[13]`` is set to 2
  and the pole mass loop order, ``FlexibleSUSY[4]``, is set to a value
  > 2.

  * ``FlexibleSUSY[13] = 0`` and ``FlexibleSUSY[4] > 0``: 1L QCD correction
  * ``FlexibleSUSY[13] = 1`` and ``FlexibleSUSY[4] > 1``: 2L QCD correction
  * ``FlexibleSUSY[13] = 2`` and ``FlexibleSUSY[4] > 2``: 3L QCD correction

* Feature [commits 98bc536, e8fd56a]: Speed up of the RG running in
  models with very complicated beta functions.

* Change [commit 728b5ea]: ``make clean`` no longer removes generated
  source files to avoid the need to re-generate them.  To remove the
  generated files use either::

      make clean-<model>-src # deletes generated files for <model>

  or::

      make clean-generated   # deletes all generated files

* Bugfix [commit a5342eb]: Avoid non-portable use of sed in
  createmodel.  This fixes ``make install-src`` on Mac.

* Bugfix [commit 44b31fa]: Fix potential race condition when
  different model classes that make use of the (N)MSSM 2-loop Higgs
  mass routines of P. Slavich call ``calculate_spectrum()`` at the same
  time.

* Bugfix [commit 0d08b99]: Do not try to generate non-squared unit
  matrices for beta function expressions that must be splitted.
  Non-squared unit matrices did appear for non-squared matrix-valued
  parameters, as for example T[hE] in the SE6SSM.

  Thanks to Dylan Harries.


FlexibleSUSY-1.5.1 [July, 12 2016]
==================================

* Bugfix [commit 63f5361]: Fix numerical instability of SOFTSUSY's B1
  function in parameter regions with p << m1,m2 and m1 close to m2.

* Bugfix [commit fc6d509]: Fix makefile bug in the tarball by
  shipping all .m files that appear in the list of dependencies for
  the generated C++ code.


FlexibleSUSY-1.5.0 [June, 29 2016]
==================================

* Feature: Write phases to SLHA output if a SLHA output block is
  defined for them in the SARAH model file.
  Thanks to Dylan Harries.

* Feature: Allow the user to calculate the pole masses at a fixed
  renormalisation scale at run-time, which is different from the one
  set by the SUSYScale model file variable.  The fixed
  renormalisation scale can be given via the ``FlexibleSUSY[17]`` entry
  in the SLHA input.  ``FlexibleSUSY[17]`` is equivalent to
  ``SPhenoInput[33]`` in SPheno.

* Feature: Updated to GM2Calc 1.2.0.

* Bugfix [commit 9a2d576]: Fix compilation error due to ambiguous
  overload of operator<< .
  Thanks to Dylan Harries.

* Bugfix [commits fc748be, 9654a52]: Fix compilation in case Greek
  Symbols appear in ``If[]`` or ``Which[]`` functions in the model file.
  Thanks to Dylan Harries.

* Bugfix: Fix compilation with g++ 4.4.7.
  Thanks to Dylan Harries.

* Bugfix [commit 6f5e38e]: Correcting convergence criterion in the
  iteration which determines the 1st and 2nd generation running
  fermion masses in the SM(5) at the low-energy scale.  After this
  correction, the running 1st and 2nd generation SM(5) fermion masses
  differ from SOFTSUSY by less than 0.5% at the electroweak scale.


FlexibleSUSY-1.4.2 [May, 09 2016]
=================================

* Bugfix: Correcting handling of spaces in configure script if
  ``/bin/sh`` is ``/bin/dash``.


FlexibleSUSY-1.4.1 [May, 09 2016]
=================================

* Feature: Tab-completion for FlexibleSUSY's spectrum generators and
  scripts in the bash.

  Usage::

      . utils/install-bash_completions.bash

* Feature: For each model an example SLHA input file is generated,
  which is located at models/<model>/LesHouches.in.<model>_generated

* Feature [commit 2b95522]: Allow user to provide specific location
  to libpthread using the --with-pthread-libdir= option.

* Change: The algorithm to determine the running fermion masses and
  gauge couplings has been replaced by a more secure one.  The new
  algorithm performs an iteration between 2 GeV and MZ to fix all
  input parameters at their scale.  The new algorithm leads to
  running 1st and 2nd generation quark masses, which differ from
  SOFTSUSY by around 3%.

* Bugfix [commit 59b867d]: Avoid singularity in the limit MSU^2 /
  M3^2 -> MSQ^2 / M3^2 in HSSUSY.

* Bugfix [commit f3864b8]: Catch exception from SOFTSUSY's QedQcd
  class which are triggered when the input value of Mt_pole is chosen
  to be smaller than MZ_pole.

* Bugfix [commit 077c5b9]: Fixing check for SARAH installation with
  Mathematica 10.

* Bugfix [commit e9954d6]: Fixing numerical instability of SOFTSUSY's
  B0 and B22 functions for very heavy spectra and external small
  momenta.

* Bugfix [commits bcb99bc - 8b5d87e]: Fixing compilation error for
  models which don't have input parameters.

* Bugfix [commits 637d099, 8b3a94f, 2e3a972]: Fixing ``make
  install-src`` in case the path to the FlexibleSUSY contains spaces.

* Bugfix [commits ced2072, 8bc8fdd]: Adding support for further
  debian-based multi-architecture linux distributions in the
  configure script.


FlexibleSUSY-1.4.0 [March, 08 2016]
===================================

* Feature: Allow the user to chose the loop order of the RGEs to be
  generated by SARAH.  This is useful in pure low-energy models,
  where no RGE running is needed, or in very complex models, where
  the generation of the RGEs takes a very long time.

  The RGE loop order can be set in the model file using the
  ``FSRGELoopOrder`` variable.

  Example::

      FSRGELoopOrder = 0; (* no RGEs generated *)
      FSRGELoopOrder = 1; (* only 1-loop RGEs generated *)
      FSRGELoopOrder = 2; (* 1- and 2-loop RGEs generated (default) *)

  Note: The RGE loop order can also be specified at run-time in the
  SLHA input block ``FlexibleSUSY[6]``.

* Feature: FlexibleSUSY no longer requires that the weak mixing angle
  and potential Z-Z' mixing angles are provided in terms of
  Lagrangian density parameters (gauge couplings etc.).  Instead,
  FlexibleSUSY makes use of the DependenceSPheno specification given
  in the SARAH model file to calculate these mixing angles
  numerically.  In this way the effect of gauge boson mixings in
  models with extended gauge groups can be taken into account
  automatically.

  Note: If the weak mixing angle is to be fixed at the low-energy
  scale by the running W and Z masses (see ``FSWeakMixingAngleOptions``
  option) in order to determine the electroweak gauge couplings, then
  an expression for it has to be given in either DependenceNum or
  ``FSWeakMixingAngleExpr`` .

  Example for the MRSSM::

      (* determine weak mixing angle from W and Z masses *)
      FSWeakMixingAngleOptions = FSSetOption[
          FSWeakMixingAngleOptions,
          FSWeakMixingAngleInput -> FSMassW
      ];
      (* need to provide expression for weak mixing angle *)
      FSWeakMixingAngleOptions = FSSetOption[
          FSWeakMixingAngleOptions,
          FSWeakMixingAngleExpr  -> ArcSin[Sqrt[1 - (Mass[VWm]^2 - g2^2*vT^2)/Mass[VZ]^2]]
      ];

  Important note: In the SARAH model file a mass ordering of the
  vector bosons is assumed.  For example, the statement
  ::

      DEFINITION[EWSB][GaugeSector] = {
          {{VB,VWB[3],VBp}, {VP,VZ,VZp}, ZZ},
          ...
      };

  assumes MVP < MZ < MZp.  Thus, the user has to make sure that the
  studied parameter region leads to Photon, Z and Z' masses which are
  in agreement with the relation MVP < MZ < MZp.  Otherwise, the
  calculated Z and Z' masses will be incorrect.  If a parameter
  region shall be studied where MVP < MZp < MZ, then the ordering of
  vector bosons in the SARAH model file has to be changed to
  ::

      DEFINITION[EWSB][GaugeSector] = {
          {{VB,VWB[3],VBp}, {VP,VZp,VZ}, ZZ},
          ...
      };

* Feature: By setting the entry ``FlexibleSUSY[16] = 1`` in the SLHA
  input file, the user can force majorana fermion masses to be
  positive.  In this case, the corresponding mixing matrix is not
  purely real and its imaginary part will be written to the output in
  addition.  Note, that setting ``FlexibleSUSY[16] = 1`` is therefore a
  violation of the SLHA standard.

* Feature: FlexibleSUSY calculates the effective 1-loop couplings of
  the CP-even and CP-odd Higgs -> photon + photon and Higgs -> gluon
  + gluon.
  Author: Dylan Harries

  For each model the <model>_effective_couplings class is generated
  and can be used at the C++ level to calculate the effective
  couplings.  In order to write the effective couplings to the SLHA
  output, extra SLHA output blocks have to defined in the
  FlexibleSUSY model file, which contain the symbols
  ::

      FlexibleSUSYObservable``CpHiggsPhotonPhoton
      FlexibleSUSYObservable``CpHiggsGluonGluon
      FlexibleSUSYObservable``CpPseudoScalarPhotonPhoton
      FlexibleSUSYObservable``CpPseudoScalarGluonGluon

  Example:

  Definition of an extra SLHA output block named ``EFFHIGGSCOUPLINGS``,
  containing the effective 1-loop CP-even and CP-odd Higgs -> photon
  + photon and Higgs -> gluon + gluon couplings::

      ExtraSLHAOutputBlocks = {
         {EFFHIGGSCOUPLINGS,
                 {{1, FlexibleSUSYObservable``CpHiggsPhotonPhoton},
                  {2, FlexibleSUSYObservable``CpHiggsGluonGluon},
                  {3, FlexibleSUSYObservable``CpPseudoScalarPhotonPhoton},
                  {4, FlexibleSUSYObservable``CpPseudoScalarGluonGluon} } }
      };

  The calculation of the effective couplings can be disabled (or
  enabled) by setting the flag ``FlexibleSUSY[15]`` to ``0`` (or ``1``) in
  the SLHA input file.

* Feature: Allow the user to temporarily re-define model parameters
  in the boundary conditions, which are restored to their original
  values after the calculations in the boundary condition has been
  finished.

  Example: Temporarily scale the gauge coupling g1 by a factor 1/2
  and set the up-quark Yukawa coupling to zero::

      LowScaleInput = {
         {FSTemporary[g1], g1 / 2},
         {FSTemporary[Yu[1,1]], 0},
         ...
      };

* Feature: The three THDM-like models, which have been used in
  `1512.07761 <https://arxiv.org/abs/1512.07761>`_, are provided.  The
  models implement the 1- and 2-loop threshold corrections of
  `1508.00576 <https://arxiv.org/abs/1508.00576>`_ and
  `hep-ph/9307201 <https://arxiv.org/abs/hep-ph/9307201>`_.  The models
  are named:

  * THDMIIMSSMBC (THDM with boundary condition to the MSSM)
  * HTHDMIIMSSMBC (THDM + Higgsinos with boundary condition to the
       MSSM)
  * HGTHDMIIMSSMBC (THDM + Higgsinos + gauginos with boundary
       condition to the MSSM)

* Feature: In non-SUSY models the 3-loop (Standard Model) QCD
  corrections to the MS-bar Yukawa coupling of the order O(αs^3)
  [hep-ph/9911434, hep-ph/9912391] are added automatically.  They are
  taken into account at run-time if the threshold correction loop
  (``FlexibleSUSY[7]``) order is set to a value > 2 in the SLHA input
  file.

  The generation of 3-loop QCD corrections can be disabled by setting
  in the model file
  ::

      UseYukawa3LoopQCD = False;

* Change [commit f2f913e, 002c904]: When threshold corrections are
  disabled, the charged lepton and top quark pole masses are used to
  determine the corresponding Yukawa couplings.  Before commit
  f2f913e, the running Standard Model masses were used.  This change
  makes it easier to compare the mass spectrum with SPheno when
  threshold corrections are disabled.

* Change [commit 1c7e4a7]: The 2-loop QCD contribution to the top
  Yukawa coupling [hep-ph/0210258 Eq. (60)-(61), hep-ph/9803493
  Eq. (17)] is taken into account only if the threshold correction
  loop order (flag ``FlexibleSUSY[7]``) is set to a value > 1.  Before
  commit 1c7e4a7 the 2-loop QCD contribution was always taken into
  account and could not be disabled.  This change allows the user to
  consistently disable 2-loop contributions.

* Bugfix [commit f7ff872]: Support models which have couplings
  proportional to the epsilon tensor in color space.

* Bugfix [commit 8c1ca39]: Enabling support to use
  LowEnergyConstant[MZ] as scale for the susy-scale contraint.
  LowEnergyConstant[MZ] will be replaced in the C++ code by the
  user-defined SLHA input value of the Z pole mass.

  Example::

      SUSYScale = LowEnergyConstant[MZ];

* Bugfix [commit 0a7934e]: Fix compilation error in models in which a
  multiplet exists, which consists only of Goldstone bosons.

* Bugfix [commit a87042f]: Rename enum entries for matrices to
  prevent compilation errors in models which have mixing matrices
  larger than 10x10.

* Bugfix [commit 61fb1ca]: Fix compilation errors in models which
  don't contain SM-like neutrinos.

* Bugfix [commit 919347d]: Correcting the phase of Dirac fermion
  singlets if their mass is less than zero: Before commit 919347d,
  the phase of Dirac fermion singlets was set to e^(i Pi/2) if their
  mass is less than zero, which is wrong, because in SARAH only one
  Weyl component of the Dirac spinor receives a phase.  After this
  commit, the phase of Dirac fermion singlets is set to e^(i Pi) if
  their mass is less than zero.

* Bugfix [commits 060b492, a6f7741, 306385b]: Implement massless
  limits in C0, D0 and D27 functions.

* Bugfix [commits d62886d]: Ensure that only Standard Model goldstone
  bosons are removed to obtain "heavy" W and Z self-energies.

* Bugfix [commits 60d68af]: Fix compilation error in models where the
  left-handed electron and neutrino mass matrices are of equal size,
  but larger than 3x3.


FlexibleSUSY-1.3.2 [January, 10 2016]
=====================================

* Bugfix [commit d76ca79]: Fix compilation error with Eigen
  3.3-beta1.


FlexibleSUSY-1.3.1 [January, 08 2016]
=====================================

* Bugfix [commit aa8dc76]: Re-enable the output of gauge eigenstate
  masses of 1st and 2nd generation sfermions in the CMSSMNoFV for
  SLHA-1 compatibility.


FlexibleSUSY-1.3.0 [January, 08 2016]
=====================================

* Feature: The output of the spectrum generator can be written into
  an SQLite database using the ``--database-output-file=`` option.  At
  the C++ level, a ``to_database()`` and ``from_database()`` function is
  provided for each model, which write/read a model object (including
  the DR-bar parameters and the pole mass spectrum) to/from a
  database file.

  Example::

      models/CMSSM/run_CMSSM.x \
        --slha-input-file=model_files/CMSSM/LesHouches.in.CMSSM \
        --slha-output-file= --database-output-file=point.db

  Example using the scan script::

      utils/scan-database.sh \
        --spectrum-generator=models/CMSSM/run_CMSSM.x \
        --slha-input-file=model_files/CMSSM/LesHouches.in.CMSSM \
        --scan-range=MINPAR[3]=1~30:21 \
        --database-output-file=scan.db

* Feature: Models can now be matched to the Standard Model at Q =
  MZ_pole, Q = MT_pole or any other dynamically calculated scale, as
  MT_DRbar for example.
  To match at MZ_pole set in the model file: LowScale = LowEnergyConstant[MZ].
  To match at MT_pole set in the model file: LowScale = LowEnergyConstant[MT].
  To match at MT_DRbar set in the model file: LowScale = M[Fu[3]],
  depending on your chosen name for the top quark.

* Feature: 3-loop beta-functions can now be used in the real MSSM.
  To enable the 3-loop MSSM beta-functions, set UseMSSM3LoopRGEs =
  True; in the model file (enabled by default in all real MSSM models
  that are shipped with FlexibleSUSY).  The expressions have been
  obtained from http://www.liv.ac.uk/~dij/betas/allgennb.log and
  include family mixing.

  Note: The 3-loop beta-functions for the vacuum expectation values
  vu and vd are not available so far.  Furthermore, the 3-loop MSSM
  beta-functions miss the "tadpole" contributions corresponding to
  the renormalisation of the Fayet-Iliopoulos D-term, see the note in
  Section 2, page 4 of
  `hep-ph/0308231 <https://arxiv.org/abs/hep-ph/0308231>`_.

* Feature: The anomalous magnetic moment of the muon, (g-2)/2, can be
  calculated in all MSSM models without sfermion flavour violation
  (e.g. the MSSMNoFV and CMSSMNoFV).  The calculation is performed
  with GM2Calc 1.1.0 [arXiv:1510.08071] up to the 2-loop level
  including tan(beta) resummation.

  In order to enable the calculation of (g-2)/2, the symbols
  ::

     FlexibleSUSYObservable``aMuonGM2Calc
     FlexibleSUSYObservable``aMuonGM2CalcUncertainty

  have to be added to ExtraSLHAOutputBlocks variable in the
  FlexibleSUSY model file (they are already added in the MSSMNoFV and
  CMSSMNoFV example models).  In addition, the SLHA input file entry
  ``FlexibleSUSY[15]`` has to be set to 1 to perform the calculation.
  If ``FlexibleSUSY[15]`` is set to 0, (g-2)/2 is not calculated.

* Change [commit d553af8]: No SLHA output is written if the option
  --slha-output-file= is set to the empty string.  To write the SLHA
  output to stdout, set --slha-output-file=- (this is the default).

* Change [commit ac70fec]: In the SM the Higgs pole mass is no longer
  calculated at the scale Qin (= the scale where lambda is input),
  but at the scale Q = M_top.

* Bugfix [commit 1b4fc20]: Correcting W contribution in beta-function
  of α_em in the SM with 5 active quark flavours.
  Imported from SOFTSUSY [commit 0139daa).

* Bugfix [commit d7dbeb6]: Adding neutrino charge, Qv, to list of
  input parameters in the UMSSM.  This fixes a compilation error with
  SARAH 4.6.0.

* Bugfix [commit f1752a7]: Correcting the trilinear couplings and the
  effective mu parameter in the NMSSMRUN SLHA output block in the
  models: NMSSM, NMSSMCPV, NUTNMSSM, SMSSM and NUTSMSSM.

* Bugfix [commit 9ccdb4d]: Workaround a SARAH issue where the list
  SARAH``Masses[EWSB] contains replacement rules of the form ``0 ->
  MassGiven[X]``, instead of ``Mass[X] -> MassGiven[X]``.  Due to this
  issue some massless particles have been missing in FlexibleSUSY
  before commit 9ccdb4d.


FlexibleSUSY-1.2.4 [October, 27 2015]
=====================================

* Change [commit 33af37c]: The spectrum generator, run_<model>.x,
  will no longer overwrite the user-given input parameters of the
  SMINPUTS block.

* Bugfix [commit 9067f3a]: There was an internal programming error in
  the meta code concerning the assignment of tadpole diagrams to the
  Higgs fields, which resulted in a compilation error in the SSM.
  Thanks to John McDowall.

* Bugfix [commit 77d2a86]: Ensure that in the calculation of the pole
  mass of a fermion singlet the prefactor of the self-energies is the
  positive tree-level mass.  Before commit ce1ef83, the prefactor of
  the gluino self-energies in MSSM for example was the soft-breaking
  parameter M3.  If M3 < 0 the gluino pole mass was not calculated
  correctly.
  Thanks to Dylan Harries and Roman Nevzorov.


FlexibleSUSY-1.2.3 [October, 18 2015]
=====================================

* Feature: Adding support for ``If[]`` and ``Which[]`` statements at the
  r.h.s. of contraints.  In addition, the IsClose[a,b,eps] and
  IsCloseRel[a,b,eps] functions have been added to allow for a
  comparison of parameters.

* Feature: New model SplitMSSM, which implements low-energy EFT of
  the MSSM where the sfermions and one Higgs doublet have been
  integrated out.  The model implements the 1- and 2-loop matching
  conditions from `1407.4081 <https://arxiv.org/abs/1407.4081>`_.  The
  Higgs pole mass is calculated at complete 1-loop order plus 2-loop
  contributions O(αt^2) and O(αt αs) from
  `1205.6497 <https://arxiv.org/abs/1205.6497>`_ plus 3-loop
  leading-log contribution from the gluino O(αt αs^2)
  `1312.5220 <https://arxiv.org/abs/1312.5220>`_.

* Feature: New model HSSUSY, which implements a high-scale SUSY
  scenario, where the sfermions, the gauginos, the Higgsinos and one
  Higgs doublet have been integrated out, leaving the Standard Model
  as low-energy EFT.  The model uses the 3-loop Standard Model RGEs
  [1303.4364, 1307.3536] and implements the 1- and 2-loop matching
  conditions to lambda(MSUSY) from
  `1407.4081 <https://arxiv.org/abs/1407.4081>`_.  Furthermore, the
  1-loop matching conditions O(αb) and O(ατ) as well as the 2-loop
  matching condition O(αt^2) from SUSYHD
  `1504.05200 <https://arxiv.org/abs/1504.05200>`_ are implemented.
  The Higgs pole mass is calculated at complete 1-loop order plus
  2-loop contributions O(αt^2) and O(αt αs) from
  `1205.6497 <https://arxiv.org/abs/1205.6497>`_.  The calculation of
  the Higgs pole mass in the HSSUSY model coincides with the one
  obtained with SUSYHD 1.0.2 with a relative deviation of < 0.06%.

* Feature: Allow adding 3-loop gluino contribution to Higgs
  self-energy in split-SUSY models with a physical singlet Higgs.
  The 3-loop gluino contribution is enabled by default in the
  SplitMSSM.

* Change [commit f7cd242]: The ``test`` and ``examples`` modules are no
  longer loaded into the makefile by default.  To load them, run
  ./configure --with-optional-modules="test,examples"

* Change [commit e86d23a]: The FlexibleSUSY test suite is no longer
  shipped with the release tarball.  It can be obtained from the
  official git repository at
  https://github.com/FlexibleSUSY/FlexibleSUSY .

* Change [commit 372bb96]: Use FlexibleSUSY's own dependency file
  generator instead of using the corresponding compiler capabilities.

* Bugfix [commit 20e88db]: Use correct self-energy for 1st and 2nd
  generation charged leptons in \*NoFV models.  Before commit 20e88db,
  the (heavy) tau self-energy was used to convert the running MS-bar
  electron and muon masses to DR-bar masses in \*NoFV models.
  Corresponding test case:
  ``test_CMSSMNoFV_low_scale_constraint::test_delta_Yf()``


FlexibleSUSY-1.2.2 [September, 08 2015]
=======================================

* Feature: The scale at which the EWSB output parameters are fixed
  can now be chosen by the user via the ``FSSolveEWSBFor[{...}]``
  symbol.  By default, the susy-scale is chosen.

* Change [commit 5b9d653]: If ./configure is run without the
  ``--with-models=<models>`` argument, no models will be build.  In
  former FlexibleSUSY versions if the ``--with-models=<models>``
  argument was missing, all models were build.

* Bugfix [commit 5530bf9]: Defining a scale to be a running mass, for
  example SUSYScale = M[hh], resulted in a compilation error.

* Bugfix [commits 2d6c0d2, 87cfe28]: use SLHA input value of the Z
  pole mass as low-energy scale, instead of the hard-coded value MZ =
  91.1876 GeV.

* Bugfix [commit 1ac0aa0]: Use math/physics index convention (index
  starting with 1) in the comments of the extra user-defined SLHA
  output blocks.

* Bugfix [commit 0737c4d]: Properly convert greek symbols in function
  arguments.  Fixes #5.  Thanks to Dylan Harries.

* Bugfix [commit f4eed5d]: Put class Complex into softsusy namespace
  to avoid ambiguities in ``operator*()``.  Fixes #6.  Thanks to Dylan
  Harries.


FlexibleSUSY-1.2.1 [July, 07 2015]
==================================

* Feature: The model name is printed in SPINFO[5] and the SARAH
  version is printed in SPINFO[9].

* Bugfix (fea4d59]: The MODSEL block was not read if SLHA input is
  passed to the spectrum generator via stdin.  Thanks to Peter
  Drechsel.


FlexibleSUSY-1.2.0 [June, 26 2015]
==================================

* Feature: Allow the user to add 3-loop beta-functions in the SM.
  The beta-functions are taken from SUSYHD v1.0.1 (arXiv:1504.05200)
  and `1303.4364 <https://arxiv.org/abs/1303.4364>`_.

* Feature: Allow the user to add 2-loop Higgs self-energy corrections
  O(αt^2 + αt αs) in the SM.  The self-energy corrections were taken
  from `1205.6497 <https://arxiv.org/abs/1205.6497>`_.

* Feature: Allow the user to provide SLHA input via stdin if the SLHA
  input file name is set to - .

  Example::

     cat model_files/CMSSM/LesHouches.in.CMSSM | \
        models/CMSSM/run_CMSSM.x --slha-input-file=-

* Feature: Allow the user create standalone executables that don't
  depend on dynamically linked libraries.  See README for more
  details.

* Bugfix [commit 3843ea7]: Rewrite pole mass tachyon check to fix a
  confusion between goldstone and Higgs bosons in the CP-violating
  MSSM.

* Bugfix [commit e2009f7]: Adding missing declaration of input
  parameters in the generated DependenceNum functions.  This fixes a
  compilation error in the NE6SSM or the UMSSM if ThetaWp is set to
  an expression that involves the charges.

* Bugfix [commits d80c30f, e6c8dda]: Correcting input scale of
  tan(beta) in the lowNMSSM according to SLHA-2 convention.  The
  model file lowNMSSMTanBetaAtMZ has been added, where tan(beta) is
  input at MZ.


FlexibleSUSY-1.1.1 [June, 08 2015]
==================================

* Bugfix [commit e1ea433]: Catch NaNs from Slavich's NMSSM 2-loop
  self-energies.


FlexibleSUSY-1.1.0 [May, 31 2015]
=================================

* Feature: Calculation of DR-bar weak mixing angle from Fermi
  constant and Z pole mass.  The implementation is based on
  expressions from SOFTSUSY and works for the SM, MSSM, NMSSM and
  their variants.  The method for the calculation of the weak mixing
  angle can be selected via the ``FSWeakMixingAngleInput`` variable in
  the FlexibleSUSY model file.

  Example::

      FSWeakMixingAngleInput = FSFermiConstant; (* or FSMassW *)

  Note: To achieve the maximum accuracy available, set the threshold
  corrections loop order to 2 (FlexibleSUSY block entry 7)

* Feature: Support for non-SUSY models, renormalized in the MS-bar
  scheme.

* Feature: 2-loop QCD corrections can be added when calculating the
  top pole mass from the top DR-bar mass.  These 2-loop contributions
  can be enabled/disabled using entries 13 or 4 of the FlexibleSUSY
  block in the SLHA input file.

* Feature: In the shipped FlexibleSUSY model files, the corresponding
  default SARAH model file is specified.  This allows a user to
  create a new model with the simplified command::

      ./createmodel --name=CMSSM

  The default SARAH model file to be used with a given FlexibleSUSY
  model file can be set via ``FSDefaultSARAHModel = <model>``

* Feature: Complex model parameters are now supported.

* Feature: The CKM and PMNS matrix can now be used as low-energy
  inputs.  They are read from the VCKMIN and UPMNSIN input blocks,
  respectively.  Linked to this, the new model file CMSSMCKM was
  added to demonstrate the input of the CKM matrix at low energies.

* Feature: Mark parameter points as invalid, for which the
  calculation of one of the pole masses failed due to
  non-convergence.

* Feature: New (non-templated) intermediate model class
  <model>_mass_eigenstates, which is able to calculate the pole and
  running mass spectrum.  <model>_mass_eigenstates is derived from
  <model>_soft_parameters.  The templated model class
  <model><Two_scale> is now derived from <model>_mass_eigenstates .

* Bugfix [commit 6da2cbd, 8113e32a]: ensure that the MSSM-like CP-odd
  Higgs mass is used in the two-loop Higgs self-energies and
  tadpoles.  Before, there were cases where a Goldstone boson mass or
  a singlet-like pseudoscalar mass was used.

* Bugfix [commit 29a0833]: incorporate tadpole contributions in pole
  masses of singlets

* Bugfix [commit c64a333]: Softsusy's B1 function is now thread-save.
  Before commit c64a333, the τ pole mass was varying due to a race
  condition, if multi-threading is enabled and neither fflite nor
  looptoos is used.

* Bugfix [commit d035544]: Ignore trivial EWSB eqs.  Makes the MRSSM
  work in FlexibleSUSY with SARAH 4.5.x.

* Bugfix [commit d8a1521]: The ``SM()`` preprocessor macro has been
  renamed to ``LowEnergyConstant()`` in order to avoid collisions with
  the copy constructor of the SM model class.

* Bugfix [commit 0c7a7ac]: chop beta-function values smaller than the
  zero-threshold to avoid failures of the RK integrator.  The
  zero-threshold is 1e-11 by default and can be changed via
  ``Beta_function::set_zero_threshold()`` or entry 14 in the SLHA input
  file.

* Bugfix [commit 29a1578]: Ignore goldstone boson "pole mass"
  tachyons.


FlexibleSUSY-1.0.4 [January, 15 2015]
=====================================

* Add new user example program run_cmd_line_<model>.x to run a
  parameter point using command line parameters instead of an SLHA
  input file.

* Allow input parameters in first guesses of scale definitions, for
  example
  SUSYScaleFirstGuess = Sqrt[Sqrt[LHInput[mq2[3,3]] * LHInput[mu2[3,3]]]]

* Adding support for FlexibleSUSY addons.  They are placed inside the
  addons/ directory and can be configued and compiled via
  ``./configure --with-addons=<addon> && make``

* Adding EWSB solvers using a fixed-point iteration (FPIRelative,
  FPIAbsolute, FPITadpole).  FPIRelative is now the first default
  solver used.  Thanks to Dylan Harries.

* Adding new NMSSM model file ``NUTNMSSM`` with non-universal soft
  Higgs masses (EWSB output) and non-universal trilinear couplings
  A_lambda and A_kappa at MX.

* Read user input W boson pole mass form SMINPUTS block entry 9.

* Read user input Z boson pole mass from SMINPUTS block entry 4.

* Automatic check for non-perturbative dimensionless model parameters
  at the high-scale.  The check can be disabled by stetting
  ``FSCheckPerturbativityOfDimensionlessParameters = False`` in the
  model file.  The threshold can be set via the
  ``FSPerturbativityThreshold`` variable.  The default threshold is
  ``N[Sqrt[4 Pi]] = 3.54491``.

* Check for tree-level tachyons at each scale (MZ and M_SUSY)

* Allow to force SLHA output for unphysical points (for example where
  tachyons exist) in FlexibleSUSY block, entry 12.

* Bugfix [commit 6f7d3de]: allow plain model parameters for scale
  definition, for example in the form SUSYScale = vu .

* Bugfix [commit 44baa73]: allow model parameters in first guesses of
  scale definitions, for example
  SUSYScaleFirstGuess = Sqrt[mq2[3,3] * mu2[3,3]]

* Bugfix [commit 77dce8b]: correct momentum guess for the calculation
  of the self-energies with LowPrecision.

* Bugfix [commit fb0b906]: Fix compilation with g++ 4.5.3.

* Support Intel C++ compiler versions 12.1 and 13.x [commits 78d73e7
  and bf5a08e)

* More descriptive error message when an exception is thrown.


FlexibleSUSY-1.0.3 [November, 21 2014]
======================================

* Allow selection of Higgs 2-loop contributions in SLHA input file

* Allow extra user-defined SLHA output blocks

* Allow user-defined matrix- or vector-like SLHA input parameters

* Support low-energy quark flavour violation via CKM matrix

* Bugfix [commit 5f78968]: perform residual color contractions before
  stripping group factors.  Thanks to Philip Diessner and Wojciech
  Kotlarski.

* Bugfix [commit 7160095]: Correcting check for tachyons in pole
  masses of scalar particles, calculated with LowPrecision

* Bugfix [commit a7a33d3]: Implement reading of data from multiple
  SLHA blocks with the same name.  Subsequent block entries will
  overwrite former entries.


FlexibleSUSY-1.0.2 [July, 15 2014]
==================================

* Bugfix [commit 689141da]: Enable non-quadratic superpotential
  coupling matrices.

* Bugfix [commit d0e9cdb]: Correctly set low-energy data (read from
  the SLHA input file) in the low-energy constraint.

* Bugfix [commit 6414e46]: Convert fermion masses and mixing matrices
  to SLHA convention in the SLHA output.

* Install specimen SLHA input files in the model directory when one
  runs the createmodel script.

* Work around fields in ``Cp[]`` carrying an invalid index that cause
  Part::partw when passed to ````SARAH``Vertex[]````.

* Support Cygwin on MS Windows

* New model file for the TMSSM (triplet Higgs model)


FlexibleSUSY-1.0.1 [June, 11 2014]
==================================

* Bugfix [commit 4dc897e]: consts.hpp is not distributed but appears
  in the list of installed headers


FlexibleSUSY-1.0.0 [June, 10 2014]
==================================

* Bugfix [commit 399a1c8]: renaming SoftsusyMSSM and SoftsusyNMSSM
  model classes and files to make ``make all-test`` work on HFS (fixes
  #2).

* Bugfix [commit cfc2562]: correcting MS-bar to DR-bar conversion of
  fermion masses mb and mtau.

* Bugfix [commit ceecc4a]: fixing compilation error with Intel icpc
  14.0, Build 20130728 (and GNU STL 4.6.4 and 4.8.1).

* Bugfix [commit db60205]: fixing linking error of
  test/test_MSSM_NMSSM_linking.x in case LoopTools is used.

* Bugfix [commit 32c3222]: generalizing color summation routine to
  handle single-generation fields and non-fundamental
  representations.

* Bugfix [commit 3fd2699]: Correcting the determination of the number
  of EWSB eqs. in case of CP violating models.

* Bugfix [commit c9cc34f]: Reset fermion phases when ``clear()`` is called.

* Bugfix [commit faa0fb6]: adding boost include directory to
  ``CPPFLAGS`` in the src module.

* Bugfix [commit ac8e38e]: impose EWSB before calculating the
  spectrum.

* Set minimum required SARAH version to 4.0.4, because it implements
  the full two-loop VEV beta functions from arXiv:1310.7629 .

* Add stand-alone examples to illustrate how to use FlexibleSUSY's
  classes and libraries independently of FlexibleSUSY's build system.

* Add tower example to illustrate how to glue multiple models to form
  a stack of effective field theories.

* Add customized-betas example to illustrate how to replace an
  auto-generated C++ component by something of an alternative origin.

* Implement leading two-loop MSSM and NMSSM tadpoles from Slavich
  (used in the EWSB conditions).

* Implement leading two-loop MSSM and NMSSM CP-even and CP-odd Higgs
  self-energy contributions from Slavich.

* Allow to constrain the boundary condition scale via the model file
  variables ``{Low,SUSY,High}ScaleMinimum`` and
  ``{Low,SUSY,High}ScaleMaximum``.

* Allow explicite setting (and disabling) of the Yukawa couplings in
  the constraints.

* Enable/disable multi-threading at the configure level

* lower required g++ version to 4.4.7

* Enable source code export without the meta code via ``make
  install-src``.

* Add FFLite module as a thread-safe alternative to LoopTools

* Create helper function to find the LSP.

* Allow to select beta-function loop order in the SLHA input file.

* Allow disable/enable threshold corrections in the SLHA input file.

* Rename pole mass calculation precision option and set them in the
  model file.


FlexibleSUSY-0.5.3 [January, 21 2014]
=====================================

* Bugfix [commit 44903c]: correcting malformed print out in
  config/list_sarah_model_files.sh in case model files do not exist

* Bugfix [commit 3aae11]: Prevent hard-coding of the running Weinberg
  angle in terms of the gauge couplings

* Bugfix [commit ce4a73]: Generalize calculation of gauge couplings
  at the low-scale (fixes #1)

* Vertices are saved in a file to avoid repeating same calculation.


FlexibleSUSY-0.5.2 [January 14, 2014]
=====================================

* Bugfix [commit 58f8f9]: Convert beta functions which are identical
  zero to the data type of the corresponding parameter.

* Bugfix [commit e5f937]: Correcting check of SARAH patch level
  against minimum required patch level.

* Bugfix [commit e2d43b]: Adapting free phases of fermion fields if
  mass is less than zero.

* Bugfix [commit e777e1]: Converting indices to C convention in
  tree-level EWSB equations.

* Set minimum required SARAH version to 4.0.3, because it includes a
  bug fix in the index structure of the charged Higgs self-energies.

* Allow setting of single matrix/ vector elements in the constraints.

* Model files are now in the directory model_files/
  (instead of templates/)

* The command line arguments of the createmodel script changed.
  Please see ``./createmodel --help`` for more details.

* Add support for the ``LHInput[p]`` command in constraints, which reads
  the parameter ``p`` from the SLHA input file.

* Constrain time used to simplify the beta functions (default: 120
  seconds per beta function).  To change the time constraint, set
  ````FlexibleSUSY``FSSimplifyBetaFunctionsTimeConstraint````.

* Avoid swapping by distributing the calculation of the two-scale
  beta functions among multiple .cpp files.

* Introduce separate meta code stamp (triggers running of the meta
  code) with name ``models/<model-name>/00_DELETE_ME_TO_RERUN_METACODE``


FlexibleSUSY-0.5.1 [November 23, 2013]
======================================

* Handle parameters of type vector in the beta functions.


FlexibleSUSY-0.5 [November 18, 2013]
====================================

* Store particle masses as Eigen::Array and mixing matrices as
  ``Eigen::Matrix``.

.. _Conan: https://conan.io/
.. _Eigen 3: http://eigen.tuxfamily.org
.. _GM2Calc: https://arxiv.org/abs/1510.08071
.. _GM2Calc 2: https://arxiv.org/abs/2110.13238
.. _MhEFT: https://gabrlee.com/code/
.. _FeynArts: http://www.feynarts.de
.. _FormCalc: http://www.feynarts.de/formcalc
.. _LoopTools: http://www.feynarts.de/looptools/
.. _TSIL: https://www.niu.edu/spmartin/tsil/
.. _HiggsTools: https://gitlab.com/higgsbounds/higgstools
.. _Lilith: https://github.com/sabinekraml/Lilith-2
