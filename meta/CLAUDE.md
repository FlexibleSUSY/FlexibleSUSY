# Notes for Claude: the meta code

Read together with the root `CLAUDE.md`. Changes to `meta/Decays.m` also need `src/decays/CLAUDE.md`,
and the physics conventions of the generated code are in `templates/CLAUDE.md`.

## Conventions

- **Where code generation logic belongs:** the meta code should do the symbolic work that needs SARAH
  (vertices, mass matrices, beta functions, amplitudes) and emit data: types, `constexpr` tables, type
  lists. Control flow (loops over fields and generations, choosing channels or diagrams, combinatorics,
  consistency checks) belongs in C++ templates in `src/`, as in `src/cxx_qft/` and
  `src/decays/specializations/`, because the compiler checks it, an error points to its cause, and one fix
  covers all models. Mathematica that builds C++ control flow as strings is checked only when the generated
  code compiles. Prefer C++ checks (`static_assert`, concepts) for anything the C++ side can see.
- **Mathematica style:** functions should fail loudly on wrong input, because garbage
  ends up in the generated C++. So:
  - restrict arguments with patterns, such as `i_Integer /; i > 0`
  - report errors with `Utils`AssertOrQuit[...]` and a message
  - add a catch-all with `Utils`MakeUnknownInputDefinition`
  - warn with `Utils`FSFancyWarning`
- **Field types of CXXDiagrams (`cxx_qft/<M>_fields.hpp`):** the meta code writes each field as a struct of data
  (`particleType`, `colorRep`, `massless`, `lorentz_conjugate`, `pdgids`, `sm_flags`, `index_bounds`, ...); the logic
  that follows from them is in `src/cxx_qft/fields.hpp` (`is_scalar` etc. from `particleType`, `bar<F>`/`conj<F>` of
  self-conjugate fields from `lorentz_conjugate == F`). Add new field information as such members rather than as
  generated specializations.
- **Checking Mathematica code:** `CodeInspector`CodeInspect[File["meta/X.m"]]` finds
  syntax errors and slips such as a missing `;` at the end of a line (which multiplies
  two statements), string juxtaposition (`"a" "b"` is a product, not a concatenation) or
  `x_NumericQ` instead of `x_?NumericQ`. On the existing meta code it reports hundreds of
  low-confidence findings (`PatternRule`, `ImplicitTimesPseudoCall`), so look at
  Fatal/Error findings with `ConfidenceLevel >= 0.9` on the changed lines.
  `utils/wl-check.sh [<base>]` does this (and reports syntax errors anywhere in a changed file, and symbols
  written as `SARAH`x` that live in `Susyno`LieGroups`, e.g. `SARAH`conj`, `SARAH`i1`: such a name creates a new
  symbol that shadows SARAH's, so a pattern with it silently matches nothing); run it
  after changing `meta/*.m` or `test/*.m`, before generating code or committing. It takes one kernel
  licence for a few seconds and refuses to start when `WL_CHECK_MAX_KERNELS` (default 2) main kernels
  are running, so don't run it while code generations use the kernels.
  `utils/wl-leaks.sh [<base>]` (same options and kernel limit) reports, on the changed lines,
  variables a function assigns without localizing them, e.g. a `For` counter missing from the
  `Module` list (`For` doesn't localize it, unlike `Do` and `Table`), and helper functions defined
  globally inside another function. Such a symbol is shared by the whole package context, so a
  nested call that uses the same name overwrites the caller's value. Run it with wl-check; package
  state (`[state]`) and variables a caller localizes with `Block` are reported too, so check each
  finding.
  `utils/static_analysis.wl` lists all findings of whole files.

## Pitfalls

- **errno in generated code:** errno is global, so any earlier libm call in unrelated code (EWSB, pole masses) can leave
  it set. The scale from a condition such as `g1 == g2` was reset to `HighScaleFirstGuess` by a stale `ERANGE` (bug 392,
  #1124); since #1129 `Constraint`CalculateScale` checks the value (`!std::isnormal(scale) || scale < 0.`). Detect
  failures of generated calculations by their result (`std::isfinite`, ranges), not by errno.
- **`&` binds more loosely than `->`:** `"Opt" -> (body)&` is `("Opt" -> body)&`, a pure function, not a rule, so
  it doesn't match `OptionsPattern[]` and the call falls through to the `MakeUnknownInputDefinition` catch-all
  ("... is not supported"). Write `"Opt" -> ((body)&)` or `"Opt" -> Function[x, ...]`.
- **SARAH:** `conj` is `Susyno`LieGroups`conj`, not `SARAH`conj` (`bar` is `SARAH`bar`). Writing `SARAH`conj`
  in a package creates a new symbol that shadows SARAH's own (`conj::shdw` in the log), and SARAH's code then
  silently computes wrong results: e.g. no fermion-scalar vertices, so all fermion loops of the self-energies
  are missing. Write `Susyno`LieGroups`conj`.
  `conj` isn't mapped over `sum`: `conj[sum[i, 1, 2, a[i]]]` stays
  `sum[i, 1, 2, a[i]]`.
  `conj` also evaluates patterns: `conj[m_Symbol]` and `conj[_]` become `m_Symbol` and `_`, so a rule
  `conj[m_] :> m` matches everything. Write the left side as `HoldPattern[Susyno`LieGroups`conj[m_]]`.
  `bar` evaluates unnamed patterns too: `SARAH`bar[_]` is `_` and `bar[_Symbol]` is `_Symbol` (`bar[f_]` stays), so
  `Count[{bar[Fv], Fv}, bar[_]]` is 2. Wrap such patterns in `HoldPattern` as well.
- **CP violation needs a CP-violating SARAH model:** SARAH flags a CP-violating Higgs sector
  (``SA`CPViolationHiggsSector``, `info::is_CP_violating_Higgs_sector`) only for complex VEVs: a phase of a VEV field
  (`DEFINITION[GaugeES][Phases]`, e.g. `{SHu0, Exp[I eta]}` in MSSM/CPV), a VEV definition with a phase entry, or a VEV
  parameter that isn't `Real`. Phases of other parameters don't set it, and the CP labels of the eigenstates
  (``SA`ScalarsCPeven/odd``, `CP_property` of the effective couplings) only say whether an eigenstate is a rotation of the
  real or the imaginary VEV components. Making parameters of the Higgs potential complex in a SARAH model with separate
  CP-even and CP-odd states (`hh`, `Ah`) silently drops the CP violation: the generated mass matrices take `Re(...)`, and
  FlexibleDecay sets the pseudoscalar part of the Higgs couplings to SM fermions to zero (the
  shipped models aren't affected at tree level). Use a SARAH model whose neutral scalars mix (MSSM/CPV, NMSSM/CPV).
- **Symbols that clash with FeynArts:** SARAH writes the FeynArts field classes with its own symbols `S`, `F`, `V`, `U`,
  `T`, so a model symbol with such a name is the same symbol. A real field `S` (ScalarLeptoquarks) is in `SARAH`realVar`,
  and since `conj[x]` is `x` when `x` or its head is in `realVar`, SARAH dropped the conjugation of every FeynArts scalar
  `S[n]`. `NPointFunctions/MakeModelFile.m` removes such names from `realVar` before `MakeFeynArts`. Complex superfields
  `S`, `T` (MRSSM) don't change the model file. Renaming such fields in a copy of the SARAH model isn't transparent: SARAH
  derives parameter names from field names (soft masses `m<S>2`, Dirac masses `MD<B><S>`), which then no longer match
  `parameters.m`. The FeynArts model file is cached in `Output/<model>/<eigenstates>/FeynArts/` and written again
  when its stamp `FSModelFileStamp.m` (SARAH version + hash of the SARAH model files and `MakeModelFile.m`) differs.
- **Global symmetries in SARAH models:** `Global` lists them (e.g. `{Z[2], RParity}` in the MSSM,
  `{U[1], RSymmetry}` in the MRSSM), with charges per superfield component; `SA`ChargeGlobal[field,
  sym]` gives them for mass eigenstates too. Z[N] charges are phases (`-1`, `Exp[2 Pi I/3]`), and
  `SA`ChargeGlobal[conj[f], sym]` returns the charge of `f` for every Z[N] (only right for Z[2]).
  A model may declare a symmetry that it breaks on purpose: the MRSSM's R-symmetry holds physically,
  but the model file has the R-violating term mu Hu Hd, because SARAH generates the B-term B_mu only
  with it, and mu is set to 0 later (hence `Superpotential::ViolationGlobal` when loading it). Code
  generation can't assume such a parameter is 0, so such a symmetry counts as broken:
  `Vertices`GetExactGlobalSymmetries[]` only returns symmetries that no superpotential or Lagrangian
  term violates.
- **Contexts of model file flags:** the model file is read with `Get` in the `Global``
  context, so an unqualified name like `UseHiggs2LoopMSSM` is set in the first context on
  `$ContextPath` that has the symbol (`FlexibleSUSY`` comes before `SARAH``). Declare every flag
  with its default in the public part of `FlexibleSUSY.m`, and refer to it with the same context
  everywhere in the meta code. Otherwise one explicit `FlexibleSUSY`Flag` (or `SARAH`Flag`)
  elsewhere silently changes which symbol the model file sets.
- **Private helpers with a name SARAH already uses:** a new definition `f[...] := ...` in a package's
  private part is attached to an existing symbol `f` of any context on `$ContextPath` (SARAH's
  public names are there), not to `Package`Private`f`. The code generation then works, but it
  redefines SARAH's `f`, and `Package`Private`f[...]` in a meta test stays unevaluated (e.g.
  `NumberOfDiagrams`, a SARAH SPheno function). Check a new name with
  `grep -r <name> <SARAH>/Package` (or `Names["*`<name>"]`) and pick a specific one.
- **`For` loop bounds that don't evaluate:** `For[l = 1, l <= f[x], l++, ...]` runs zero times if
  `f[x]` stays unevaluated (e.g. a function with no matching definition), without any message.
- **`DownValues` are sorted:** `Last /@ DownValues[f]` returns the values in Mathematica's canonical order of
  the arguments (e.g. alphabetical for symbols), not in the order they were defined. To get values in a given
  order, map `f` over the list of arguments (`f /@ {Scalars, Vectors, Boxes}`); this caused #793.
- **`FullSimplify` leaks memory (Wolfram Engine 15.0):** each call can leave tens of MB in the process that
  `MemoryInUse`/`MaxMemoryUsed` don't show and `ClearSystemCache[]` doesn't release; simplifying the same
  expressions again leaks again. Over many large expressions this exhausts the machine (the unitarity step of
  CSE6SSM: +10 GB, fixed in #876 with `Simplify`). Use `Simplify` in loops over generated expressions, and measure
  memory with the process RSS (`/proc/<pid>/status`), not `MemoryInUse`.
- **Conditions inside list patterns:** a condition on one element can't use the pattern variable of
  another element: `f[{a_ /; a >= 2, b_ /; b >= a}]` never matches, even `f[{2, 3}]`. Put the
  condition on the whole list: `f[{a_Integer, b_Integer} /; 2 <= a <= b]`. Test such definitions
  with valid input too, not only with input that should be rejected.
- **Per-observable meta files (`meta/Observables/<Obs>/*.m`):** their definitions (e.g.
  `PutObservable` in `FSMathLink.m`, `WriteObservable` in `WriteOut.m`) must match the syntax in the
  observable's `DefineObservable`. If the syntax changes and a pattern no longer matches, the generic
  definition is used silently: for the LibraryLink it put the whole observable as one symbol name, so
  `FS<M>CalculateObservables` failed with `LibraryFunction::typerr` (bug in BrLTo3L/LToLConversion
  after #583). `FSMathLink`Private`PutExpression` puts an expression on the link as it is.
  The requested observables are checked once, at the start of `MakeFlexibleSUSY`, by
  `Observables`CheckObservables` (unknown symbols, missing context, unsupported form, invalid fields and
  generations, with 1-based indices before `DecreaseIndexLiterals`). An observable with arguments should define
  `CheckObservableArguments[obs]` (list of problems) next to its `DefineObservable`; test:
  `test/test_MSSM_check_observables.m`.
- **Soft scalar masses aren't all hermitian:** `SARAH`ListSoftBreakingScalarMasses` also contains the
  soft masses that mix two different fields with the same quantum numbers (SARAH's `SA`ListM2ijOFF`,
  e.g. `mlHd2` in the RPV MSSM, the square 3x3 `meEX2` and `muUX2` in U1xMSSM3G). Only the others,
  m^2_{ij} phi_i^* phi_j of one field, are hermitian. SARAH nevertheless sets `Adj[meEX2] = meEX2`.
- **Beta functions above the available loop order are zero:** SARAH gives 1- and 2-loop RGEs; higher orders exist
  only where added (`UseMSSM3LoopRGEs`, `UseSM3LoopRGEs`, ...). Otherwise the generated `calc_beta_<p>_3_loop` returns
  0, so `FlexibleSUSY[6] = 3` silently runs at 2 loops. `UseMSSM3LoopRGEs` is only set in the models with real
  parameters, so complex models had never compiled it (fixed in #821). A test with `FlexibleSUSY[6] = 3`
  therefore changes its numbers when such a flag is switched on.
- **SARAH's vertex lists (`SARAH`VertexList3/4`):** each entry equals `SARAH`Vertex[]`
  **without** dependences, but SARAH keeps a vertex only if it doesn't vanish **with** the
  dependences (`subDependences`, e.g. `g1 -> e Sec[ThetaW]`), so h-γ-γ, χ-χ-γ etc. are missing
  although `SARAH`Vertex[]` without dependences gives them non-zero. A missing vertex is zero
  with dependences (checked for all SM vertices). `Vertices`FSVertex` and
  `Vertices`IsNonZeroVertex` (used by the decays, always with dependences) are built on this.
  `SARAH`Vertex[..., UseDependences -> True]` is slow for large vertices (seconds for 4-squark
  vertices).
- **SARAH's colour placeholder 999:** where SARAH can't compute a colour factor of a loop it writes the number 999
  (`CalculateColorFactor4` for contact terms, `ChargeFactor` in `Package/processes.m` for 3-point loops).
  `SelfEnergies.m` replaces it in contact terms by `C` (resolved from the vertex) and stops the code generation if one
  is left (`CheckColorPlaceholders`); a new SARAH case needs its own resolution there.
- **NPointFunctions observables (`meta/Observables/<O>/NPointFunctions.m`):** the diagram filters
  decide which diagram classes are generated; the generated C++ sums then skip diagrams whose loop
  fields are all SM (`cxx_diagrams::isSMField`). Filtering out every vector boson in the loop also
  removes BSM diagrams such as the W-H+ boxes of b -> s l l, while their Feynman-gauge partners
  (G+-H+) stay, which leaves a gauge-dependent set. Boxes with two loop vectors give Dirac chains
  with three gamma matrices that `WilsonCoeffs` can't map to the basis ("missing basis element for
  fermionic chain"), and diagrams with W bosons can leave FormCalc abbreviations `PairN` (k_i.k_j)
  that the C++ conversion doesn't handle (set them to 0 at zero external momenta). The results are
  cached in `Output/<SARAH model>/<eigenstates>/NPointFunctions/`, keyed by the newest file time of
  the observable's directory and the NPointFunctions code, and by the stamp of the FeynArts model file (see above), so
  that an edited SARAH model isn't combined with old class insertions.
  FormCalc's Fierz rearrangement (`FermionOrder`, here {3, 1, 4, 2}) of one-loop amplitudes is wrong with
  `Dimension -> 4` (e.g. -2 instead of +1 for crossed Goldstone boxes, checked with FeynArts/FormCalc alone), right
  with `Dimension -> D`: compute every box topology that needs Fierz in D dimensions (`regularization[1]`; UV-finite
  boxes don't change), as BrLTo3L, BrDLToDL, LToLConversion and DeltaF2 do. All observables' `FlexibleSUSY.m` files
  are loaded into one context: helper symbols (e.g. `contributionsAt`, `CreateNPF`) must have names unique to the
  observable, or a later observable silently redefines an earlier one's.
  NPointFunction runs in a subkernel, so a filter can't use data of the main kernel; FeynArts' couplings are there
  as `FeynArts`M$CouplingMatrices`, whose entries have the head `System`C` (not `FeynArts`C`). With
  fermion-number violating couplings (both fermions incoming, `C[F, F, S]`, e.g. scalar leptoquarks coupling q l),
  boxes give Dirac chains with charge-conjugation matrices; FormCalc rearranges them correctly into the basis
  (3..1)(4..2) only if every box topology is calculated in D dimensions (`regularization[1] = {boxAll -> D}`, with
  `momenta[1] = {boxAll -> 2}`); in 4 dimensions `WilsonCoeffs` stops with "missing basis element for fermionic
  chain" or the result is wrong (checked: S3 B_s-mixing boxes = 5 (Y Y^*)^2/(128 Pi^2 m^2) to 0.1%).
  `NPointFunction` accepts only an `Observable` whose head is in the context `FlexibleSUSYObservable``
  ("errUnknownInput ... NPointFunction[...] is not supported" otherwise), also for internal users such as the
  muon decay of `WeinbergAngle.m` (`FlexibleSUSYObservable`MuonDecay[]`). The settings `chains[n]` are looked up by
  the value of the option `ZeroExternalMomenta` (`True`, `False`, `ExceptLoops`): give an entry (`{}` if no rules) for
  every value the observable uses, or `MakeChainsUnique` stops with "ReplaceRepeated::reps: {True} is neither a list
  of replacement rules".
- **SARAH-real mixing matrices of complex scalars:** SARAH's global `Models/parameters.m` declares the charged Higgs
  mixing `ZP` real (`Real -> True`; the CPV models override it), and its vertices contain `ZP` without `conj`. In a model
  with complex parameters FS therefore stores such a matrix as real (`TreeMasses`IsMixingMatrixAssumedReal`), diagonalizes
  the real part of the mass matrix and flags "imprecise M<P>" if the imaginary part is larger than `precision`. A complex
  `ZP` from `fs_diagonalize_hermitian` would have arbitrary row phases, which such vertices don't tolerate.
- **Mixing angles derived from mixing matrices lose their sign:** if a SARAH model gives an angle
  (e.g. `ThetaWp`) neither `DependenceNum` nor `DependenceSPheno`, SARAH falls back to `ArcCos[Abs[ZZ[3,3]]]`. FS's
  `ThetaWp()` and SARAH's SPheno (`TWp`) then use this value, which is never negative, while the vertices are written with
  `ThetaW`, `ThetaWp` through the `Dependence` of `ZZ` (Z = cos θ' Z0 + sin θ' Z'_gauge). For `ThetaW` that is right, but θ'
  has the sign of -(Z0-Z' mass-matrix element), so with the wrong sign the vertices' Z, Z' aren't mass eigenstates (THDM2CF:
  suppressed channels such as H -> Z A off by up to 20%). Give such angles a signed `DependenceSPheno`, e.g.
  `ArcTan[Abs[ZZ[1,1]] ZZ[3,2]/ZZ[2,2]]`, which doesn't depend on the eigenvector signs. To check, D^T M² D must be diagonal.
- **FeynArts/FormCalc 9.10 for squared tree amplitudes:** `SquaredME` returns `{expr, defs}`; apply `defs` (the
  `FF`/`FFC` coefficients) and the `HelicityME` result before `Subexpr[]`/`Abbr[]`, otherwise the fermion-chain
  abbreviations are expanded inside `FF[...]`. With `_Hel = 0` the helicity matrix elements must be multiplied by 2
  for each external fermion to give the spin sum. `CreateFeynAmp` sets every `GaugeXi` to 1 (Feynman gauge) unless
  `GaugeRules -> {}`; then the scalar propagators keep a `GaugeXi[S[i]]` too (meant for Goldstones), which must be
  set to 1 for physical scalars when taking the unitary limit of `GaugeXi[V[i]]`.
- **Order of the fermions in vertices (`SARAH`Cp`, CXXDiagrams `Vertex<>`):** the first fermion is the barred field of
  the bilinear: `{bar[F1], F2, V}` is F1bar G F2, `{Chi, Cha, conj[VWm]}` is Chibar G Cha. Swapping the two fermions gives
  the reversed chain (C G^T C^-1): scalar couplings unchanged, vector couplings (L, R) -> (-R, -L). SARAH's `Vertex` and
  `Vertices`SortCp` (FFV case) both do this, and for two Majorana fermions Cp[Chi[j], Chi[i], VZ] is identically the
  reversal of Cp[Chi[i], Chi[j], VZ]. Squared 1 -> 2 amplitudes don't change under the reversal (e.g. the 2-body decay
  Chi -> bar[Cha] VWm uses `Vertex<Chi, Cha, conj[VWm]>`, decaying fermion first), so only interference terms, as in
  3-body decays, are sensitive to the order. Checked in the MSSM via hermiticity at random parameter values (2026-11-30).
- **Index literals of masses:** `Parameters`DecreaseIndexLiterals` lowers `Yu[3,3]` to `Yu[2,2]` (C++
  indices), but not the index of a mass `M[X][i]` (it matches `M[X]` only by the stripped head `X`), so
  `M[Ah][2]` becomes `MAh(2)`, not `MAh(1)`.
- **Errors on parallel subkernels:** a `Quit[]` on a subkernel (e.g. from `Utils`AssertOrQuit`) kills it, and the Parallel
  package gives its evaluation to another subkernel (`ParallelMap` always retries, whatever "RecoveryMode" says) and
  relaunches the dead one (`RelaunchFailedKernels`, which loading the package resets to True), so the code generation
  loops without end, printing "Invalid password" once no licence is free (bug 329). An `Abort[]` on a subkernel aborts
  the whole `ParallelMap`, and `Quit` on the main kernel inside `ParallelMap` (its sequential fallback) doesn't quit.
  Map in parallel with `Utils`ParallelMapOrQuit` or `Utils`ParallelOrSequentialMap`, which turn `Quit`/`Exit` on the
  subkernel into an abort and quit the main kernel with the error. `ParallelEvaluate` doesn't retry, but it returns `$Failed`
  for a subkernel that died (`$Aborted` for one that aborted) and the main kernel goes on: use
  `Utils`ParallelEvaluateOrQuit[expr, step, kernels, opts]`, which quits then.

## Unitarity constraints

`meta/Unitarity.m` builds the full 2 -> 2 scalar scattering amplitudes with SARAH
(`InitUnitarity`, `GetScatteringDiagrams`: s-, t-, u-channel and contact diagrams) and then takes
s -> infinity, where only the quartic contact term survives. This is a deliberate stepping stone
towards the finite-s calculation of [1805.07306]: changes (also speed-ups) must keep the full
amplitudes and the trilinear vertices, and only touch the s -> infinity step separately.
`Unitarity`InitScattering[]` replaces SARAH's `InitUnitarity[]` (which computed `SARAH`Vertex[]` for every scalar 3-
and 4-tuple, ~0.1 s each also when zero: 225 s in the MRSSM): it sets SARAH's globals (`partS`, `vertexlist3/4`,
`scattering22`, `scatteringPairs`) from the colour-neutral scalars only, leaves out the vector vertices (`vertexlist3V`,
unused), and takes the vertices from SARAH's vertex lists (`ScatteringVertices`), renaming the generation indices
`gt<k>` of an entry to the positions in the sorted tuple, which `SARAH`Qchannel`/`Schannel` expect. The entries equal
`SARAH`Vertex[]` but can be factorized differently, so the generated expressions can look different from those of
`Vertex[]`; check changes here by comparing the scattering matrices numerically (write `matrix` to a file in
`max_scattering_eigenvalue_infinite_s` of `<M>_unitarity.cpp` in both trees), not only the generated code.
