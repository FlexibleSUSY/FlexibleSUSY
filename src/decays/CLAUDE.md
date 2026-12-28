# Notes for Claude: the decay module (FlexibleDecay)

Read together with the root `CLAUDE.md`. This covers `meta/Decays.m`, `templates/decays/` and
`src/decays/`; the runtime options are in the root file ("Running a spectrum generator") and
`doc/observables/FlexibleDecay.rst`.

FlexibleDecay ([2106.05038]) calculates 2-body decays of scalars, mainly Higgs bosons,
at **leading order**:
- **Tree level or 1-loop:** if a decay exists at tree level, that amplitude is used;
  otherwise the 1-loop amplitude is generated, so loop-induced decays such as
  h -> gamma gamma include all 1-loop BSM contributions.
- **Higher-order corrections:** known SM QED, QCD and electroweak corrections are added
  where possible.
- **Scheme:** the decays use a modified MS-bar scheme in which heavy BSM physics
  decouples, while BSM parameters stay MS-bar or DR-bar.

The code:
- **Generated part (`meta/Decays.m`):** builds, for each decaying particle and final
  state, the tree-level amplitude or, if there is none, the 1-loop amplitude. 1-loop
  diagrams are matched to the generic diagrams in
  `meta/generic_loop_decay_diagram_classes.m`, generated with FeynArts/FormCalc.
  - Topologies are named T1 to T10 as in FeynArts.
  - Each insertion is multiplied by `S_gen/S_class` (FeynArts' `RelativeCF`), as the
    generic expressions contain `1/S_gen`.
  - Generated files: the `calculate_amplitude` specializations (most of the code) go to
    `models/<M>/decays/<M>_decay_amplitudes_<n>.cpp`, grouped to at most
    `$decayAmplitudesMaxLines` (20000) lines each by `WriteDecayAmplitudesFiles`
    (`meta/FlexibleSUSY.m`, template `templates/decays/decay_amplitudes_.cpp.in`), and listed
    in the generated `decays/FlexibleDecay.mk`; everything else stays in `<M>_decays.cpp`. All
    specializations are declared in `<M>_decays.hpp`, which each file includes, so the split
    can't silently instantiate the primary template instead of a specialization.
- **Fixed part (`src/decays/`):**
  - `decay_amplitudes.cpp`: squared amplitudes per Lorentz structure (`SSS`, `SSV`,
    `SVV`, `SFF`, `FFS`, `FFV`); `SVV` has a Ward identity check. They are spin-averaged
    over the decaying particle. References to check them against: `SquareAmp_*` in the
    SPheno code SARAH writes (`<SPheno output>/LoopDecays/Decay*.f90`; SARAH's overall
    factor and sign of momentum structures can differ), and SPheno's `DecayFunctions.f90`.
  - `one_loop_decay_diagrams.cpp`: generated generic diagrams.
  - `decay.cpp`: decay tables and effective couplings.
  - `specializations/`: hand-written channels such as H -> qq, gg, gamma gamma.
- **HiggsTools and Lilith interface (`model_specific/SM/decays/`):** in the SM library, not in
  `libflexisusy`, because it needs the SM decays, HiggsTools and Python; programs that don't
  compute decays (SOFTSUSY test programs, most tests) therefore link neither of them, also with
  shared libraries. Every model links the SM library (`configure` always adds `SM` to its
  model-specific modules), and so does every test (`MODtest_LIB`).
  - `experimental_constraints.cpp`: HiggsTools and Lilith.
  - `lilith_interface.cpp`: calls Lilith's Python class `lilith.Lilith` directly (functions
    named as in Lilith's C API `lilith/c-api/lilith.c`, which isn't used: it calls `exit(1)`
    and leaks). Errors throw; one `Lilith` object per database is cached and never released.
    Lilith's root comes from `-DFLEXIBLESUSY_LILITH_DIR`, derived from `LILITHFLAGS` in
    `model_specific/SM/module.mk`. Test: `test_lilith_interface` (default database, no environment needed).
- **Couplings and masses:** decays use the `*_mass_eigenstates_decoupling_scheme` class
  (`flag = 1`). It solves EWSB at tree level and, with FlexibleDecay[9] = 1, replaces
  the Higgs mixing matrices by pole mixing matrices. It is filled from the SM run to the decay
  scale (`fill_from(Standard_model)` in `templates/mass_eigenstates_decoupling_scheme.cpp.in`): the
  running quark and lepton masses (`context.mass<UpTypeQuark>(...)`, ...) are the SM MS-bar masses and
  alpha_s is the 6-flavour SM MS-bar coupling, also in SUSY models (no DR-bar conversion). So SM QCD
  corrections written with MS-bar m_t(mu) can use these masses directly.
- **Width form factors:** the width of S -> V V with massless vectors uses
  `form_factor_21` (and `form_factor_eps`). `form_factor_g` only enters through the
  Ward check.
- **PDG codes:** each physical field has a unique PDG code; 0 marks unphysical fields (Goldstone
  bosons, ghosts), which never appear in decay tables. Decay channels are identified by their PDG
  codes (`Decays_list::set_decay`), so (i, j) and (j, i) of identical fields replace each other.
- **Problems of the decays (`FlexibleDecay_problems`, `src/decays/flexibledecay_problems.hpp`):**
  `have_problem()` is true only after `add_fatal_error()`, i.e. an exception interrupted the decay
  calculation and the decay table is incomplete. Then the `DECAY` blocks (and the effective couplings,
  HiggsTools, Lilith) are written only with force output (`FlexibleSUSY[12] = 1`), and
  `FS<M>CalculateDecays` returns `$Failed`. `have_error()` is true for any error, also those of
  `add_error()` (e.g. a channel with a non-finite width set to zero), which go to `DCINFO` 4 without
  suppressing the output. So decide whether the decays are usable with `have_problem()`; `have_error()`
  only says that `DCINFO` lists errors. Until #815, `have_problem()` always returned false.
  `Parameters`CheckPDGCodes` enforces this at code generation (right after `SetupMassMatrices`):
  a physical state with code 0 or a duplicate code (particles and antiparticles counted, Majorana
  fermions and real fields self-conjugate) stops it; a Goldstone boson with a non-zero code only
  warns, as SARAH's LRLR gives one of its three neutral Goldstones the code 36.
- **No threads with Collier or LoopTools:** these loop libraries keep global state (e.g. the
  renormalization scale), so they aren't thread safe, and `configure` disables threads
  (`ENABLE_THREADS`) when either is enabled. As the decays need one of them, the threaded decay
  code (`Thread_pool` in `CallDecaysCalculationFunctions`, `meta/Decays.m`) is never compiled in a
  build that calculates decays; this is by design. Threads only run with softsusy or fflite (pole
  masses, matching).
- **Colour factors:** a decay amplitude is colour-stripped with one overall colour factor per diagram
  (`ColourFactorForIndexedDiagramFromGraph` in `meta/CXXDiagrams.m`, ColorMath), and the width multiplies
  |amplitude|^2 by the colour sum averaged over the initial colours, guessed from the representations in
  `squared_color_generator` (`src/decays/decay.hpp`). For 8 -> 8 8 the amplitude is f^abc A + d^abc B in general: with
  identical final-state octets only d survives (Bose/Fermi symmetry), so each Tr(T^a T^b T^c) is replaced by its d
  part (`0 I CMf`), which is exact for the sum of diagrams. Decays into two different octets are generated only at tree
  level (#901, e.g. MRSSM2 sgluon -> gluino anti-gluino), where the vertex is always f^abc (colour factor 3); loop-induced
  ones would need two amplitudes and are left out with a warning (issue #260). SARAH's SPheno
  guesses one colour factor for loop-induced decays too (`CalculateColourFactorLoopInducedDecay`).
- **Unsupported vertices:** CXXDiagrams assumes every vertex is *colour structure × Lorentz
  structure*. The four-gluon vertex isn't (each metric pair has its own `f f - f f`), so its
  type is `CompositeQuadrupleVectorVertex`, which isn't in `VertexTypes[]`, and diagrams with
  it are dropped. `CreateParticleDecay` warns ("The 1-loop decay ... is incomplete") when a
  decay without a tree-level amplitude loses such a diagram, unless it's a massless tadpole
  (A0(0) = 0). Test: `test/test_MSSM_unsupported_vertices.m`.
- **Tadpoles and singular external lines in loop-induced decays:** the generic S -> V V, V -> V S and V -> V V
  diagrams include tadpoles (T11-T14, `utils/loop_decays/README.rst`), as the decays use the tree-level vacuum
  where the 1-loop tadpoles aren't zero; without them the g^{mu nu} coefficient isn't UV finite and the Ward identity
  of an external photon fails (bug 310: THDMII H+ -> W+ gamma by a factor ~6). Diagrams with a vertex that vanishes by
  gauge invariance but not numerically (photon with only neutral fields, gluon with only colourless ones, but not the
  pure gluon vertices; `IsGaugeZeroVertex`) aren't generated, and the generated index loops skip a self-energy on an external line whose
  propagator is the external particle itself (`ExternalLegOfPropagator`): such a diagram multiplies the vanishing tree
  vertex by 1/(m^2 - m^2), so a vertex of rounding size gave NaN (BLSM h -> gamma Z, LRLR W' -> gamma H+ at small
  triplet VEV). Models whose scalars couple to W Z (or W' Z') at tree level with custodial-breaking couplings
  (triplets, e.g. LRLR) need a gamma-Z mixing counterterm for the g^{mu nu} part of V -> gamma S / S -> gamma V
  (as H5+ -> W+ gamma in the Georgi-Machacek model, arXiv:1708.08753): FlexibleDecay has none, so the Ward check
  warns there; the widths use only the p^mu p^nu part, which is finite.
- **Loop-induced decays of fermions:** fermion decays without a tree-level amplitude get the 1-loop
  amplitude from the generic F -> F S and F -> F V diagrams (e.g. Chi(2) -> Chi(1) gamma,
  Glu -> Chi g). With a massless vector, `Decay_amplitude_FFV::square()` uses only the dipole form
  factors `form_factor_p_1/2` (the gamma form factors follow from the Ward identity, checked by
  `test_MSSM_FlexibleDecay_ward`), as `form_factor_21` for S -> V V.
- **Generic diagrams with external fermions (`utils/loop_decays`):** they are calculated with SM classes on
  the external lines (to get on-shell spinors), whose masses and fields are then replaced by generic ones;
  the replacement must also cover the fields inside `Mom[...]` of the couplings, otherwise a momentum refers
  to a field that isn't in the vertex (`First::nofirst` in the decay code generation, wrong triple-vector
  vertices). FormCalc writes the projector of a chiral chain first: `DiracChain[s1, 6, mu, s2]` is
  ubar gamma^mu PL u (6 = omega_+ = PR stands left of gamma^mu). The Ward identity of F -> F gamma
  (`test_MSSM_FlexibleDecay_ward`) checks each diagram class together with its partners, but not the
  relative sign of the two fermion-flow orientations of a Majorana decay; compare with SARAH's SPheno for that.
- **Comparing loop-induced decays with SARAH's SPheno:** for loop-induced decays SARAH's SPheno uses on-shell
  masses inside the loops (`MFuOS`, `MSuOS`, ... in `Wrapper_LoopDecay_*.f90`, whatever the DECAYOPTIONS),
  FlexibleSUSY running masses at the decay scale. Channels where m_t enters (higgsino couplings) differ by
  factors up to 3 for that reason alone.
- **Decays of vectors:** channels with a tree-level vertex (at the level of fields) use it; the others
  (e.g. Z' -> Z gamma, Z' -> h gamma, Z' -> Z Z) get the 1-loop amplitude from the generic V -> SS, VS,
  VV, FF diagrams. As for scalars, a channel with a tree-level vertex gets no loops, so flavour-violating
  channels such as Z -> b sbar stay 0. The V -> V V triangles need the rank-3 coefficients C001 ... C222,
  which only COLLIER and LoopTools provide (`Loop_library_interface::C3`, NaN for softsusy and fflite).
  Vector decays use `Decay_amplitude_{VSS,VFF,VVS,VVV}`; their tree-level `square()` matches
  SPheno's `VectorBosonTo*` routines in `DecayFunctions.f90`. The 1-loop form factors (momentum and
  Levi-Civita structures, documented in `decay_amplitudes.hpp`) are squared by an explicit sum over real
  (linear) polarization vectors in the rest frame (`square_by_helicity_sum`), or a trace over the
  fermion spins for VFF (`square_by_trace`); P-odd and P-even structures don't interfere in the width,
  so the phase convention of FormCalc's `Eps` doesn't matter. With a massless final vector, VVS uses
  the Ward identity for its g form factor, as S -> V V does. Decays into two identical massless vectors
  are not generated (Landau-Yang, `IsVectorToIdenticalMasslessVectors`), nor are those of a neutral vector
  into two scalars of the same CP (`IsCPForbiddenVectorDecay`, e.g. Z' -> h h') or into two identical scalars
  (Bose symmetry: `IsVectorToIdenticalScalars`, and `add_decay_channel` skips equal generations). Z' -> Z Z is
  allowed (anomaly-induced coupling, Keung, Low, Shu, arXiv:0806.2864). Test model: `BLSMVectorDecays`
  (`test_BLSMVectorDecays_FlexibleDecay`: crossing with S -> V V, Ward identities, UV finiteness, COLLIER vs
  LoopTools). In U(1) x U(1) models the spurious h-gamma-Z vertex of rounding size times the photon
  self-energy diagram with Den(0, 0) on the external photon leg makes `form_factor_g` of S -> gamma Z (and
  `form_factor` of V -> gamma S) NaN; the widths use the other form factor and stay finite. The final state of V -> V S is
  ordered V S, the order of the generic diagrams. Vector decays aren't advertised yet,
  but can be enabled for testing (e.g. `VZp`, `Fv` in `FSDecayParticles`): in BLSM,
  Z' -> f f and heavy neutrino N -> W l, Z nu, h nu agree with SARAH's SPheno to a few
  percent at equal masses (Γ_Z'/M_Z' to 1%).
- **Decay scale:** each particle's decays are calculated after `model.run_to(mass)`
  (`run_to_decay_particle_scale` in `templates/decays/decays.hpp.in`). Parameters fixed
  only at the input scale, such as the triangular kinetic-mixing basis (gX1 = 0) of
  U(1)xU(1) models, no longer hold there. Vertices written with mixing angles
  (`ThetaWp`) then break, e.g. Z' -> W W. Check the equivalence theorem
  (Γ(Z' -> WW) ≈ Γ(Z' -> Zh)) when changing Z' decays.
- **Masses of external vectors:** final-state vectors are on-shell, so `SVV`, `VVS` and
  `VVV` use their physical (1-loop) masses on purpose, while the couplings come from the
  model at the decay scale. With heavy decaying particles this breaks the equivalence
  theorem at the level of (m_V,run/m_V,phys)^4: in BLSM with M_Z' = 3.7 TeV,
  Γ(Z' -> WW) is 0.80 of micrOMEGAs's value, while Z' -> f f agree to 1e-4. This is a
  deliberate choice, not a bug; the deviation is of higher order.
- **H -> WW, ZZ near thresholds:** `specializations/H/decay_H_to_{WpWm,ZZ}.inc` have a
  double off-shell (4-body, `hVV_4body`), a single off-shell (3-body, `RT(x)`, zero
  width, diverges at 2 m_V) and an on-shell (2-body, vanishes at 2 m_V) result.
  `hVV_width` (`decay.hpp`) picks one according to FlexibleDecay[4] and switches where
  two of them are equal, so that the width is continuous: the 4-body and 2-body widths
  cross 1.2 (W) / 1.4 (Z) GeV above 2 m_V, the 3-body and 4-body ones at about
  0.96 * 2 m_V (the 3-body width is the smaller one from m_V up to there). Keep the
  width continuous when changing any of the three; `test_hVV_4body` scans the
  thresholds.

## Performance

- **Where decay time goes:** in the generated amplitude functions
  (`Decay_amplitude_type<...>`, the vertex evaluations and loop functions inlined in
  them) and in Eigen (SVDs and matrix products). The CXXDiagrams index loops
  (`index_range`, `multiindex.hpp`) are inlined at `-O2` and cost about 2 ns per index
  combination, which is negligible.
