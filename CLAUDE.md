# FlexibleSUSY: notes for Claude

FlexibleSUSY generates C++ spectrum generators for BSM models from SARAH model
files. The Mathematica meta code reads SARAH's output and fills C++ templates, which
gives a model directory with its own library and executable. FlexibleDecay, the decay
module, is part of it.

## Layout

| Path | Contents |
|---|---|
| `meta/` | Mathematica meta code (`FlexibleSUSY.m` drives it; `Decays.m`, `CXXDiagrams.m`, `Vertices.m`, `SelfEnergies.m`, `Unitarity.m`, ...) |
| `templates/` | C++ templates with `@placeholders@`, filled by the meta code |
| `src/` | Model-independent C++ library (`libflexisusy`), including `src/decays/` and `src/cxx_qft/` |
| `model_files/<M>/` | Shipped FlexibleSUSY model files (`FlexibleSUSY.m.in`) and SLHA inputs (`LesHouches.in.<M>`) |
| `sarah/` | SARAH model files shipped with FlexibleSUSY (others come from SARAH's `Models/`) |
| `Output/` | SARAH's cached output for each model and eigenstate set |
| `model_specific/` | Higher-order corrections from the literature, shared by several models (SM, MSSM, NMSSM, ...) |
| `models/<M>/` | A created model: inputs `FlexibleSUSY.m` and `start.m`, and the **generated** C++ code |
| `test/` | Tests: Boost.Test `.cpp`, Mathematica `.m`, shell `.sh`; registered in `test/module.mk` |
| `test/model_files/<M>/` | Model files used only by tests (e.g. `CMSSMMassWInput`, `CMSSMLowPrecision`); `createmodel --name=<M>` finds them too. CI builds only the models listed in `.github/workflows/tests.yml`, so tests of other models can rot unnoticed |
| `utils/` | Reusable scripts for developers and users (SLHA processing, scans, static analysis, ...); new reusable scripts go here |
| `utils/loop_decays/` | FeynArts/FormCalc scripts that produced the generic 1-loop decay diagrams (`make` regenerates `meta/generic_loop_decay_diagram_classes.m` and `src/decays/one_loop_decay_diagrams.*`; it needs FormCalc <= 9.6, because it relies on FormCalc's internal representation of the amplitudes, which changed after 9.6) |
| `doc/` | Documentation (see "Further documentation" below) |

**Never edit the generated C++ files in `models/<M>/` to fix a bug.** They are
overwritten when the code is regenerated. Fix the meta code, the template or `src/`,
then regenerate. Only `models/<M>/FlexibleSUSY.m` (copied from `model_files/` by
`createmodel`) and `start.m` are meant to be edited, to change a model's setup.

## Creating, generating and building a model

```sh
./createmodel --name=THDMII            # copies model_files/THDMII to models/THDMII
./configure --with-models=THDMII,MSSM  # every model to build must be listed
make -j4                               # runs the meta code, then compiles
```

- **Running the meta code:** it runs when `models/<M>/00_DELETE_ME_TO_RERUN_METACODE` is
  missing or older than its inputs (meta code, templates, SARAH files). To rerun it for
  one model: `rm models/<M>/00_DELETE_ME_TO_RERUN_METACODE && make models/<M>/00_DELETE_ME_TO_RERUN_METACODE`.
  Because of this, a generated file that you patched by hand for an experiment is
  overwritten by the next `make` after any change to `meta/` or `templates/` (even a
  comment). Let the code generation run first, then patch.
- **Run times:** code generation takes minutes per model, and longer for large models.
  The slowest steps are usually the vertices, decays, `BrLTo3L` and unitarity.
- **`make -n` isn't a safe dry run:** it can still trigger the meta code, because the
  generated `module.mk` files are make prerequisites. Avoid it in a tree where the
  generated code matters.
- **Progress counter (`[step/total] Building ...`):** `MSG` in `config/Makefile.in` counts
  the steps; the total comes from a dry run (`make -n FS_PROGRESS_COUNT=1 ENABLE_META=no`,
  which doesn't remake dependency files) started when the first counted step runs.
  Rules that can run while make remakes its makefiles (code generation, generated test
  sources, `config/depgen.x`) use `MSG_NO_PROGRESS`, as make restarts and resets the counter
  afterwards. Every `.d` file needs `depgen.x`, which waits for the code generation of all models
  (#910), so a fresh build prints the code generation first. Don't make sources depend on
  libraries (as `src/module.mk` did with the Fortran wrappers): the `.d` rules would then build
  them while make remakes its makefiles; libraries belong in the prerequisites of link rules.
  The total is only right if `make -n` predicts the real build: a phony prerequisite of a
  file, or a recipe that doesn't update its target (Fortran `.mod` files), makes `make -n`
  count steps that the real build skips. To compare, run
  `make -n FS_PROGRESS_COUNT=1 ENABLE_META=no 'MSG=echo STEP $@'` before `make`.
- **One target generates all models:** for the same reason, `make` of any target
  (even one model's `00_DELETE_ME_TO_RERUN_METACODE`) first generates every configured
  model whose code is missing or out of date. Without `-j` they run one after another;
  with `-j` several code generations can run at once.
- **Models sharing a SARAH model must not be generated in parallel:** e.g. `MSSM` and a
  copy of it with different flags both read and write SARAH's cache in `Output/<SARAH
  model>/`. Generated at the same time (`make -j`), they can leave the cache broken, and
  every later run reuses it ("Found up-to-date vertex file"): errors such as `Drop::drop`
  and `Part::partw` at "Converting self energies", and a model class without some
  self-energies (e.g. `self_energy_VZ_1loop`), which doesn't compile. Generate such models
  with `make -j1` (then compile with `-j`); to recover, move `Output/<SARAH model>` away
  and regenerate. Parallel generations also compete for the licensed subkernels, which can
  make one of them very slow.
- **Reconfiguring:** the first line of `config.status` holds the previous options, but
  without quotes, so an option with spaces (`--with-cxxflags="-O1 -g"`) must be quoted
  again by hand.
- **Sanitizers:** compile and link with them through `CXX`, as not every link rule uses
  `CXXFLAGS`: `make CXX="clang++ -fsanitize=address,undefined -fno-omit-frame-pointer"`,
  with `--with-cxxflags="-std=c++20 -O1 -g -fPIC -D_GLIBCXX_ASSERTIONS"`. The Fortran loop
  libraries aren't instrumented. Known false positives: `test_gsl_vector` allocates
  `SIZE_MAX` elements on purpose (use `ASAN_OPTIONS=allocator_may_return_null=1`), and
  LoopTools' `clooptools.h` addresses its cache relative to a common-block array, which
  UBSan reports as out of bounds (suppress `bounds:clooptools.h`). Tests with tolerances
  near 1e-16 can fail at `-O1` by rounding.
- **Memory:** large generated files can need several GB each to compile with g++, so choose
  `-j` with the available memory in mind. The decay amplitudes are therefore split into files
  of at most about 20k lines (see "The decay module" below); a single MRSSM2 decay file of 306k
  lines took 4 min and 4.2 GB with g++ (74 s, 2.0 GB with clang++).
- **Mathematica kernels:** depending on the licence, the number of concurrent kernels
  can be limited. When it's exhausted, code generation or a Mathematica test can fail
  with "Invalid password" or SARAH not loading. Common licences (the free Wolfram Engine
  for Developers, a standard Mathematica Desktop licence) allow 2 main kernels
  (`$MaxLicenseProcesses`) and 8 subkernels (`$MaxLicenseSubprocesses`), so at most two
  code generations, Mathematica tests or interactive sessions can run at once; more need
  extra kernel seats (network licence, gridMathematica). The meta code also starts parallel
  subkernels (`FSEnableParallelism`) with `LaunchKernels[]`. Licences limit these
  separately (`$MaxLicenseSubprocesses`), shared by all running kernels. When none is
  free, `LaunchKernels[]` prints a licence error ("No valid password found") for each
  kernel it couldn't start, and `ParallelMap` continues sequentially
  (`ParallelMap::nopar`): the result is correct, only slower.
  A main kernel that gets no licence prints a password error for each entry of its `mathpass`,
  then "cannot find a valid password ... Please press Enter to quit", and exits with a non-zero
  status (63). The code generation and the Mathematica-generated test sources
  (`test/test_<M>_*.meta`, which start together with `make -j` while make remakes its makefiles)
  therefore run the kernel through `config/run_mathematica.sh` (#907): it retries every 15 s for up
  to 10 minutes while no licence is free, and holds the kernel's output back until its first prompt
  `In[1]:=`, so the password errors are only shown if the last try fails. The test sources write
  the kernel output to `test/<name>.meta.log` and print it only if the source isn't created.
  Models created before #907 need `./createmodel -f` and `configure` to get this rule. The
  Mathematica tests (`make execute-meta-tests`) don't retry yet.
  `configure` checks FeynArts and FormCalc with a kernel too: if a check fails (seen while
  another code generation was running, probably for lack of a licence), it reports
  "ok (not installed)" and disables the package, and the next code generation then silently leaves
  out the NPointFunctions observables (`BrLTo3L`, `LToLConversion`, `BrDLToDL`; only
  "Warning: ... FeynArts or FormCalc are disabled" in the log), so their tests aren't built.
  Configure only when no other main kernel runs, and check those lines of its output.
- **Recreating a model after its model file changed:** `models/<M>/FlexibleSUSY.m` is a copy
  made by `createmodel`, so a later change of `model_files/<M>/FlexibleSUSY.m.in` (e.g. from a
  merge) isn't used until `./createmodel --name=<M> -f` and a new `configure`. The same holds for
  `models/<M>/module.mk`, which `createmodel` fills from `templates/module.mk.in` (`configure` then
  replaces `@MODEL_SPECIFIC_MODULES@` in it; without it make stops at `model_specific/@MODEL_SPECIFIC_MODULES@`).
  The other `*.mk.in` templates are filled by the meta code and trigger a code generation.
- **Generating and compiling separately:** `./configure --disable-compile` only generates
  the code. `./configure --disable-meta` only compiles code that was generated before,
  without Mathematica or SARAH.
- **Stale objects in static libraries (older configurations):** until #769, `configure` set
  `MODULE_MAKE_LIB_CMD` to `ar cruU`, which replaces a member only if the object file is newer than
  it, to the second; an object rebuilt within the same second (e.g. after swapping a generated file
  back, with ccache) stayed outdated in the library. Build trees configured before that still use it
  (see `Makefile`); reconfigure them, or delete the library before rebuilding. If results look
  inconsistent, compare the archived object with `ar x` + `md5sum`.
- **Moving generated code:** `make pack-<M>-src` packs one model's generated code. With
  `--with-install-dir=<dir>`, `make install-src` exports a standalone package without the
  meta code. It only exports files listed in the `module.mk` files (headers and `.inc`
  files too), so list new files there. Files in subdirectories are installed with
  `$(INSTALL_FILES)` (`config/install_files.sh`), which keeps their relative paths. CI runs
  `install-src` without an install directory, where it does nothing, so test an export
  by configuring and building it.
- **Faster development builds:** `--enable-shared-libs` with
  `--with-cxxflags="-std=c++20 -O0 ..."` shortens compile times. `make CXX="ccache clang++"`
  avoids recompiling unchanged files after the meta code rewrites them. With shared
  libraries, executables link them by absolute path, so after moving the tree run
  `make clean-executables && make allexec`.
- **Each model gets** `models/<M>/run_<M>.x`, the command-line spectrum generator, and
  `models/<M>/run_<M>.m` with the LibraryLink library, the Mathematica interface.

### Useful configure options
- **Tests:** `--with-optional-modules=test` enables them (not `--with-addons`).
- **Loop libraries:** `--with-loop-libraries=collier,looptools`, together with
  `--with-collier-incdir/libdir` and `--with-looptools-incdir/libdir`.
- **Compiler:** `--with-cxx=clang++` or `g++`.
- **External tools:** `--enable-higgstools` with `--with-higgstools-incdir/libdir`, and
  `--with-lilith=<dir>`.
- **Boost libraries:** `--with-boost-libdir=...` if `configure` doesn't find
  `boost_unit_test_framework`; otherwise tests compile but don't link.
- **fflite:** it can't be configured together with LoopTools (`configure` refuses). The
  loop-function cross-check (`test_pv_crosschecks.sh`) builds its own fflite, so it
  works in a Collier/LoopTools build.

### Compiler requirements
The code uses C++20 (concepts). It needs g++ >= 10.1, or clang++ >= 10 with
libstdc++ >= 10; on macOS Apple clang with libc++ (CI job `no-meta-macos`, #748). `configure` checks the compiler version and, with a test program, that
the standard library has `<concepts>`, `<span>` and `<numbers>`
(`check_cxx_std_library`). The classic Intel compiler icpc isn't supported (only a
warning); Intel's icpx is detected as clang. Libraries: Boost >= 1.62 except 1.64
(Boost.Math with C++20; 1.64's odeint doesn't compile), Eigen >= 3.3
(`Eigen::Index`), GSL >= 2.0, all checked by `configure`.
Eigen 3.3 has the coefficient-wise functions (`imag()`, `real()`, `cwiseAbs()`, ...) only in `MatrixBase` and
`ArrayBase`, not in `DenseBase` (3.4 has them there), so take `Eigen::MatrixBase<Derived>` in templates that use them.

Before using a newer standard library feature, check it against these minimum
versions:
- **Usable:** `std::span`, `std::ssize`, `std::string::starts_with`, `map::contains`,
  `std::erase_if`, `std::remove_cvref_t`, `<numbers>`, concepts and `requires`.
  `std::span` was tested with g++ 10 and clang 10-12 on libstdc++ 10.
- **Not usable yet:** `<ranges>` (fails with clang 10 on libstdc++ 10), and features
  that need g++ >= 11 or later: `std::format` (13), `std::to_chars` for `double`,
  `std::bit_cast`, `std::source_location`.

**Raising the requirements:** when a change (e.g. replacing Boost by a std feature) needs
a newer compiler or standard library, update both places that state the requirement in
the same change: the minimum versions in `configure` (`required_*_compiler_version`, or a
feature test with `try_compile_cpp_program` for things the version number doesn't
show, such as the standard library) and the "Requirements" list in `README.rst`. Also
update this section and mention the new requirement in `CHANGES.rst`.

## Running a spectrum generator

```sh
models/<M>/run_<M>.x --slha-input-file=models/<M>/LesHouches.in.<M> --slha-output-file=out.spc
```

- **Input blocks:** `Block FlexibleSUSY` configures the calculation (precision, loop
  orders, solver, ...); `Block FlexibleSUSYInput` holds extra physical inputs; and
  `Block FlexibleDecay` configures the decays. The entries are documented in
  `doc/slha_input.rst`, those of `FlexibleDecay` in
  `doc/observables/FlexibleDecay.rst`. The EWSB loop order (`FlexibleSUSY[5]`) should
  equal the pole mass loop order (`FlexibleSUSY[4]`).
- **SLHA output follows the SLHA and SLHA2 standards:** these fix which parameters are
  written, in which blocks and in which order. Don't propose changing the standard
  output to suit another program. Quantities outside the standard, such as SARAH's
  `ANGLES 10` (ThetaWp) read by CalcHEP/micrOMEGAs models, belong in the model file's
  `ExtraSLHAOutputBlocks`. Differences in how another program interprets standard
  entries are that program's convention, to be documented in the comparison.
- **SLHA conversion (`<M>_slha` class, `templates/model_slha.cpp.in`):** the Yukawas, trilinears
  and soft masses are rotated to the super-CKM basis with `ZDL_slha`, `ZDR_slha`, ... (fermions
  f_L -> vL f_L, f_R -> vR^* f_R, e.g. `md2_slha = ZDR^* md2 ZDR^T`; SARAH's right-handed sfermion
  block in the basis (SdL, SdR) is `md2` itself). Everything written next to them must use the same
  basis (sfermion mixings: z -> z diag(vL^dagger, vR^T), PR #802). To check an SLHA output, rebuild
  Z^dagger m^2 Z from the mixing and MASS blocks at tree-level pole masses (`FlexibleSUSY[4] = [5] = 0`)
  and compare it with the soft-mass blocks; mixing matrices must be unitary including their `IM` blocks.
- **Loop library:** `FlexibleSUSY[31]` in the input selects it (0 softsusy, 1 Collier,
  2 LoopTools, 3 fflite). The environment variable `FLEXIBLESUSY_LOOP_LIBRARY` is only
  read when this entry is -1, which is the default when it's missing
  (`src/loop_libraries/loop_library.cpp`). An explicit `31 0`, as in the generated
  inputs, wins over the environment variable.
- **Decays are only calculated with Collier or LoopTools.** With softsusy or fflite they
  are skipped, with only a message on the terminal.
- **Block `FlexibleDecay` (`src/decays/flexibledecay_settings.cpp`):**

  | Entry | Setting |
  |---|---|
  | 0 | calculate decays |
  | 1 | minimum BR to print (set 0 to see all channels) |
  | 2 | higher-order corrections (digits SM\|BSM, default 41) |
  | 7 | HiggsTools |
  | 8 | Lilith |
  | 9 | pole Higgs mixings (default 1) |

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

## Tests

- **Building a test:** `make test/test_<name>.x`, then run `./test/test_<name>.x`.
  Running it directly shows the Boost output.
- **Running test sets:** `make alltest` only builds the tests. `make execute-tests` runs
  all of them, and `make execute-compiled-tests`, `make execute-meta-tests` and
  `make execute-shell-tests` run one kind. They write `test/*.xml` and
  `test/*.log`, summarized in `test/test.xml`. `make -B <target>` forces a rebuild, and
  `make clean-test-log` or `make clean-test` clean up.
- **A single Mathematica test:** `make test/test_<name>.m.xml`. It needs the `meta/`
  directory on the Mathematica path, which the rule adds. A meta test loads SARAH,
  FlexibleSUSY, `TestSuite` and the package under test, and ends with
  `PrintTestSummary[]`.
- **Registering a test:** add it to `TEST_SRC`, `TEST_META` or `TEST_SH` in
  `test/module.mk`. Model tests are inside `ifeq ($(WITH_<M>),yes)` blocks, and a model
  test needs a rule `$(DIR)/test_<name>.x: $(LIB<M>)`.
- **FlexibleDecay tests** (`test_<M>_FlexibleDecay`) are only added when
  `FLEXIBLESUSY_LOOP_LIBRARY` is 1 or 2 at **make** time, and need it at run time too:
  `FLEXIBLESUSY_LOOP_LIBRARY=1 make test/test_SM_FlexibleDecay.x`.
- **Tolerances:** many tests compare with stored reference values at tight tolerances
  (down to 1e-16). A change of the last digit can fail them without a real error.
- **Rephasing test of observables:** `test_MSSMCPV_rephasing_observables` checks that the EDMs, a_mu,
  l -> l' gamma, l -> 3l', mu -> e conversion and all decay widths of MSSMCPV don't change under an R rotation of the CP phases and a
  rephasing of the lepton fields (at a point with CP phases and lepton flavour violation). When adding a
  new observable to FlexibleSUSY, enable it in MSSMCPV if it applies there and add it to this test (or to
  a similar rephasing check in a model that has it), so that its handling of complex phases is tested.
- **CI:** the `with-meta` jobs in `.github/workflows/tests.yml` activate a Wolfram Engine
  first. If they fail at "Activate Wolfram Engine", no test ran.

## The decay module (FlexibleDecay)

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
  - `experimental_constraints.cpp`: HiggsTools and Lilith.
  - `lilith_interface.cpp`: calls Lilith's Python class `lilith.Lilith` directly (functions
    named as in Lilith's C API `lilith/c-api/lilith.c`, which isn't used: it calls `exit(1)`
    and leaks). Errors throw; one `Lilith` object per database is cached and never released.
    Lilith's root comes from `-DFLEXIBLESUSY_LILITH_DIR`, derived from `LILITHFLAGS` in
    `src/module.mk`. Test: `test_lilith_interface` (default database, no environment needed).
  - `specializations/`: hand-written channels such as H -> qq, gg, gamma gamma.
- **Couplings and masses:** decays use the `*_mass_eigenstates_decoupling_scheme` class
  (`flag = 1`). It solves EWSB at tree level and, with FlexibleDecay[9] = 1, replaces
  the Higgs mixing matrices by pole mixing matrices.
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
- **Decays of fermions and vectors** are tree level only (`GetMaxLoopOrderForDecay`).
  Vector decays use `Decay_amplitude_{VSS,VFF,VVS,VVV}`; their `square()` matches
  SPheno's `VectorBosonTo*` routines in `DecayFunctions.f90`. They aren't advertised yet,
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

## Unitarity constraints

`meta/Unitarity.m` builds the full 2 -> 2 scalar scattering amplitudes with SARAH
(`InitUnitarity`, `GetScatteringDiagrams`: s-, t-, u-channel and contact diagrams) and then takes
s -> infinity, where only the quartic contact term survives. This is a deliberate stepping stone
towards the finite-s calculation of [1805.07306]: changes (also speed-ups) must keep the full
amplitudes and the trilinear vertices, and only touch the s -> infinity step separately.

## Conventions

- **Branches:** development happens on `development`; open pull requests against it.
- **`CHANGES.rst`:** bug fixes cite the commit as `[commit 1234abc]`. These hashes
  change if a branch is rebased. Pull requests are often squash-merged, which also
  changes them. The changelog is reviewed and the hashes fixed when a release is
  prepared, so don't fix them one at a time on `development`.
- **`CHANGES.rst` is for end users:** describe what was wrong from the user's point of
  view (which models or settings, which observables, how large the effect) and what
  changes. The technical cause of a bug belongs in the commit message, not in the
  changelog.
- **Tests with fixes:** add a test with a bug fix where possible, as a Boost.Test
  `.cpp` registered in `test/module.mk`.
- **Compile-time data (CXXDiagrams, decays, NPointFunctions):** use the standard library
  (`constexpr std::array`, parameter packs, fold expressions) wherever it suffices, and Boost.Hana only for
  heterogeneous maps keyed by type, where std would need hand-written machinery (`src/type_list.hpp` for lists of
  types). Don't use Boost.MPL or Fusion (MPL and Hana were mixed because CXXDiagrams was written for C++11, issue #239;
  replaced in #839-#842, #909). The one exception is the type list of `BOOST_AUTO_TEST_CASE_TEMPLATE`
  (`test_linalg2.cpp`), which must be an MPL sequence with Boost < 1.67.
- **C++ style:** C++ code follows `.clang-format`
  (`clang-format -style=file -i <file>` from the root). Don't run it on templates:
  it breaks the `@placeholders@`.
  `git clang-format <base>` refuses to touch files with unstaged changes ("Please commit, stage,
  or stash them first"); use `git clang-format --diff <base> -- src test | git apply` instead. It also
  treats `.m` files as Objective-C, so restrict it to C++ paths.
- **clang-tidy:** `.clang-tidy` enables all checks (`*`) minus a list. Run it only on
  changed lines (`git diff -U0 <base> | clang-tidy-diff -p1 ...` with `-std=c++20` and
  the include paths of the build), as existing code has many findings. The list switches
  off the checks of newer clang-tidy versions that conflict with the code base (unchecked
  container access, identifier length, math parentheses, linkage of Boost.Test cases,
  `*-use-ranges`, ...; reasons in the file) and makes `misc-include-cleaner` ignore
  Boost.Test and Eigen, which are used through umbrella headers. Add a check there when it
  conflicts with the code base rather than ignoring its findings. Write `CheckOptions` as a
  list (`- key: ... value: ...`): clang-tidy 10 can't read the newer dictionary form.
  Worth fixing: `bugprone-*` and missing direct includes (`misc-include-cleaner`).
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
- **Checking Mathematica code:** `CodeInspector`CodeInspect[File["meta/X.m"]]` finds
  syntax errors and slips such as a missing `;` at the end of a line (which multiplies
  two statements), string juxtaposition (`"a" "b"` is a product, not a concatenation) or
  `x_NumericQ` instead of `x_?NumericQ`. On the existing meta code it reports hundreds of
  low-confidence findings (`PatternRule`, `ImplicitTimesPseudoCall`), so look at
  Fatal/Error findings with `ConfidenceLevel >= 0.9` on the changed lines.

## Pitfalls

- **SARAH:** `conj` isn't mapped over `sum`: `conj[sum[i, 1, 2, a[i]]]` stays
  `sum[i, 1, 2, a[i]]`.
  `conj` also evaluates patterns: `conj[m_Symbol]` and `conj[_]` become `m_Symbol` and `_`, so a rule
  `conj[m_] :> m` matches everything. Write the left side as `HoldPattern[Susyno`LieGroups`conj[m_]]`.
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
- **Soft scalar masses aren't all hermitian:** `SARAH`ListSoftBreakingScalarMasses` also contains the
  soft masses that mix two different fields with the same quantum numbers (SARAH's `SA`ListM2ijOFF`,
  e.g. `mlHd2` in the RPV MSSM, the square 3x3 `meEX2` and `muUX2` in U1xMSSM3G). Only the others,
  m^2_{ij} phi_i^* phi_j of one field, are hermitian. SARAH nevertheless sets `Adj[meEX2] = meEX2`.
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
- **FFV form factors (`templates/FFV_form_factors.cpp.in`, `src/ffv_loop_functions.cpp`):** analytic, at q² = 0 and
  leading order in the external masses (hep-ph/9510309), valid when the heaviest loop particle is much heavier than the
  external fermions, also with a massless scalar and a heavy fermion (#306, PR #845). A1 (coefficient of q² γ^μ, the
  photon penguins) is dF₁/dq² at q² = 0, which LoopTools/Collier can't give (derivatives of B functions only); A2 is the
  dipole. They don't apply with a light fermion and a massless boson (photon/gluon exchange) or for A1 from a massless
  charged scalar (IR divergent).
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
- **NPointFunctions observables (`meta/Observables/<O>/NPointFunctions.m`):** the diagram filters
  decide which diagram classes are generated; the generated C++ sums then skip diagrams whose loop
  fields are all SM (`cxx_diagrams::isSMField`). Filtering out every vector boson in the loop also
  removes BSM diagrams such as the W-H+ boxes of b -> s l l, while their Feynman-gauge partners
  (G+-H+) stay, which leaves a gauge-dependent set. Boxes with two loop vectors give Dirac chains
  with three gamma matrices that `WilsonCoeffs` can't map to the basis ("missing basis element for
  fermionic chain"), and diagrams with W bosons can leave FormCalc abbreviations `PairN` (k_i.k_j)
  that the C++ conversion doesn't handle (set them to 0 at zero external momenta). The results are
  cached in `Output/<SARAH model>/<eigenstates>/NPointFunctions/`, keyed by the newest file time of
  the observable's directory.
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
- **GSL's 1D minimizers (`gsl_min_fminimizer_*`):** `gsl_min_fminimizer_set` needs a bracket with
  f(guess) < f(lower), f(upper), and `iterate` a finite function value; otherwise they call GSL's error
  handler, which aborts by default. Brent can't shrink the bracket below about 1e-8 |x| (sqrt of the
  machine epsilon), quad-golden stops at about 1e-6 |x|, so tighter `gsl_min_test_interval` tolerances
  run to the iteration limit.
- **Eigen comma initialization:** it assigns in order, so `a << a[0] + a[1], a[0];` uses
  the new `a[0]` for the second element.
- **Shell scripts:** prefer `bash` for scripts with variable expansion. Some interactive
  shells, such as zsh, parse `$VAR:path` as a modifier.

## Cross-checks with SARAH and SPheno

FlexibleSUSY and SARAH/SPheno start from the same SARAH model, so they should give
similar results. Every difference in a predicted observable (masses, mixings, decays,
couplings) needs a physics explanation, such as:
- a different perturbative order or set of higher-order corrections
- a different renormalization scheme or scale
- different boundary conditions or input conventions
- a different setup of the calculation, such as the decoupling scheme in FlexibleDecay

A difference without such an explanation is probably a bug, either in FlexibleSUSY or in
SARAH/SPheno. When in doubt about a result or a model definition:
- **Model level:** query SARAH directly (`Start[...]`, `MassMatrix[...]`, `Vertex[...]`,
  `MakeVertexList[EWSB]`). To leave the checkout's `Output/` untouched, copy the model
  to a scratch directory and set `SARAH[InputDirectories]` and `SARAH[OutputDirectory]`
  as in `templates/start.m.in`. `Start` alone doesn't compute vertices: messages such as
  `Vertex::ChargeViolating` only appear with `MakeVertexList` (or `ModelOutput`).
- **Full calculation:** compare with a SPheno spectrum generated by SARAH for the same
  model and inputs.
- **Tree-level decays, exact:** CalcHEP (micrOMEGAs) with SARAH's CalcHEP model reads masses,
  mixings, Yukawas and trilinears from FlexibleSUSY's SLHA output, but computes `el` from
  α(0), M_W from (α, G_F, M_Z), g1, g2, v from those and g3 from α_s(Q). Read g1, g2, g3
  (Block GAUGE) and v (HMIX 3) in its `func1.mdl` instead, run FlexibleSUSY with tree-level
  masses (`FlexibleSUSY[4] = [5] = 0`) and LO decays (`FlexibleDecay[2] = 0`), and switch off
  the decoupling scheme (`flag = 2`) and the running to the decay scale
  (`run_to_decay_particle_scale`) in the generated decays: then all tree-level widths agree to
  CalcHEP's printing precision (MSSM: 282 channels within 7e-7). Call CalcHEP's
  `slhaDecayPrint` directly instead of micrOMEGAs' `main` (relic density, SModelS and cross
  sections take long).
- **Oblique parameters in SARAH's SPheno** (`SPhenoLowEnergy` 1 T, 2 S, 3 U; `WriteSTU` in `SPhenoLowEnergy.m`):
  PDG definitions with self-energies at M_Z^2, M_W^2, BSM minus `OneLoop_Z_W_Gamma_SM` (DR-bar for SUSY models),
  reference Higgs mass = lightest CP-even. The parameters are not the spectrum of the output: the model is run to M_Z
  and re-matched to SM inputs (v from alpha(0), sin^2 theta_W = 0.2229 fixed, top Yukawa from the pole m_t), so its
  stops, m_A etc. differ from its MASS block, and S, T can differ from a DR-bar evaluation at M_SUSY by 20-30%.
  Compare at the parameters SPheno uses inside `CalculateLowEnergyConstraints`.
- **CP phases:** a rephasing test checks phase handling without a second code. An R rotation
  (Hu, Hd R-charge 0, matter 1) moves a phase from M_i and A_f onto mu (M_i, A_f -> e^{-i phi},
  mu -> e^{i phi}, B mu and the vevs unchanged); all masses must stay the same. Native SPheno
  isn't invariant, and FeynHiggs and NMSSMCALC give chargino and neutralino masses only at tree
  level. NMSSMCALCEW (complex Z3 NMSSM, OS or DR-bar electroweakino scheme) gives 1-loop
  electroweakino masses, each from the diagonal self-energies in the mass eigenbasis, which is
  independent of the phase convention. SARAH's SPheno uses the conjugated self-energies for Majorana fermions but not for Dirac
  fermions (`mat1a - SigSL - ...`), so its charginos aren't invariant either.
- **SARAH's diagrammatic 2-loop Higgs masses** (Goodsell et al., [1503.03098]) are in the
  gaugeless limit and the Landau gauge. SPheno solves the tree-level tadpole equations
  with the full gauge couplings and only then sets the broken gauge couplings to zero,
  without solving the tadpoles again (`GaugelessLimit` in `SPhenoLoopMasses.m`,
  `SubSolutionsTadpolesLoop /. subZeroGaugeLess` in `SPheno2LPole.m`). With D-terms, the
  Goldstone bosons are then not massless (in the MSSM, m² = -(g_Y² + g2²) v² cos²2β / 8 (g_Y: hypercharge coupling)),
  and the `EffPot` mass routines keep negative m² with their sign. The defaults are
  `GaugelessLimit = True`, `NewGBC = True` (flag 151, the generalised effective potential
  of [1706.05372]), `include1l2lshift = False` (flag 150, consistent tadpole solution) and
  `TwoLoopRegulatorMass = 0` (flag 410).
  The tachyonic Goldstones are intended: [1411.4665] app. A (eq. A15) derives
  m²(G0) = -M_Z² cos²2β / 2, which keeps the loop functions away from m² = 0, and says the
  loop functions must be evaluated correctly for negative m². [1706.05372] sec. 2.1 calls
  this the original "D-term workaround" for the Goldstone boson catastrophe and says the
  imaginary parts were dropped. In the gaugeless MSSM the Goldstones don't couple to the
  Higgs bosons, so there is no catastrophe there in any case ([1411.0675] sec. 2.3).

## Debugging and profiling

- **Crashes:** `gdb --args models/<M>/run_<M>.x --slha-input-file=...`, then `run` and
  `bt`.
- **Which exception caused a problem:** `gdb -batch -ex "catch throw" -ex run -ex bt --args ...`
  shows where it was thrown (e.g. `integrateOdes` for a failed RG running).
- **"RG integration failed" / "non-perturbative <par>" in SPINFO:** the RK integrator (`src/rk.hpp`)
  throws `RGIntegrationError` (derived from `NonPerturbativeRunningError`) when the step size gets too
  small or it runs out of steps (400), and `NonPerturbativeRunningError` itself only for a non-finite
  step. The parameter named in an integration failure is the one that limited the step size, not
  necessarily a large one: a tiny value (1e-15) means rounding noise, not a Landau pole. To see the
  integration, compile a copy of `src/betafunction.cpp` (with copies of `rk.hpp`,
  `basic_rk_integrator.hpp` and a `config.h` with `ENABLE_VERBOSE` in the same directory, so the
  quoted includes find them) and link it before `libflexisusy.a`.
- **Dependency files and missing headers:** `depgen -MI` silently skips headers that don't exist
  yet, so a `.d` file created before the code generation lists no generated headers (nor the `src/`
  headers included through them). Test `.d` files therefore depend on every model's
  `00_DELETE_ME_TO_RERUN_METACODE` and are recreated after each code generation. In older trees
  (or if results look stale: crashes in `free()` in only some tests), delete `test/*.d`.
  After a merge that removes a header, make stops with "No rule to make target 'src/<x>.hpp'"; delete
  the `.d` files that list it (`find . -name '*.d' -exec grep -l '<x>.hpp' {} + | xargs rm`).
- **Name lookups aren't bounds-checked:** `<M>_info::parameter_names`/`particle_names` getters index
  plain arrays. `Problems` maps out-of-range parameter indices to -1 (the scale) since #786, but other
  callers must check the index themselves.
- **Profiling:** `valgrind --tool=callgrind --callgrind-out-file=callgrind.log <exe> <args>`.
  Read the result with `callgrind_annotate` or KCachegrind. `--inclusive=yes` shows where
  the time goes, including callees.
- **Where decay time goes:** in the generated amplitude functions
  (`Decay_amplitude_type<...>`, the vertex evaluations and loop functions inlined in
  them) and in Eigen (SVDs and matrix products). The CXXDiagrams index loops
  (`index_range`, `multiindex.hpp`) are inlined at `-O2` and cost about 2 ns per index
  combination, which is negligible.

## Further documentation

| Topic | Where |
|---|---|
| Model file variables (`FSModelName`, `EWSBOutputParameters`, boundary conditions, `FSDecayParticles`, ...) | `doc/model_file.rst` |
| Creating a new model (SARAH + FlexibleSUSY files) with Claude: the skill, keep it up to date with pitfalls found | `.claude/skills/create-model/SKILL.md`, `doc/create_model_with_claude.rst` |
| Shipped models, each with a one-line description and the feature it illustrates | `doc/models.rst` |
| SLHA input entries (except `FlexibleDecay`) | `doc/slha_input.rst` |
| FlexibleDecay: options, LibraryLink use, comparison with NMSSMCALC | `doc/observables/FlexibleDecay.rst` |
| The Mathematica interface | `doc/librarylink.rst` |
| FlexibleEFTHiggs | `doc/FlexibleEFTHiggs.rst` |
| Adding a loop library | `doc/add_loop_library.rst` |
| Neutral gauge bosons of extra-U(1) models (mixing angles, sign of ThetaWp, light Z', loops, `ANGLES` output) | `doc/extra_u1_gauge_bosons.rst` |
| Reusable meta code packages (loop functions, RGE integrator, SM/MSSM beta functions) | `doc/meta_code.rst` |
| Observables | `doc/observables.rst` |
| Wiki: code formatting, development build profile, debugging, profiling, unit tests, Wolfram Language coding guide, SARAH pitfalls | https://github.com/FlexibleSUSY/FlexibleSUSY/wiki |
| SARAH's wiki: model files (`Particles.m`, `Parameters.m`, eigenstates, rotations, gauge fixing, phases), conventions, `ModelOutput`, loop calculations and loop functions, RGEs, tadpoles, SPheno output and flags, FlavorKit, CalcHEP/micrOMEGAs, FeynArts and Vevacious interfaces. The pages are rendered by JavaScript, so a plain fetch gets only the title: list them with `curl -s https://gitlab.in2p3.fr/api/v4/projects/goodsell%2Fsarah/wikis` and read one as Markdown with `.../wikis/<slug>` (field `content`) | https://gitlab.in2p3.fr/goodsell/sarah/-/wikis/home |

Main references:
- FlexibleSUSY [1406.2319], [1710.03760]
- FlexibleEFTHiggs [1609.00371]
- FlexibleDecay [2106.05038]
- NPointFunctions [2402.14630]
- Unitarity constraints [1805.07306]

References for flavour observables and their cross-checks:
- flavio [1810.08132]: the Python package used to turn FlexibleSUSY's Wilson coefficients into
  observables. Its default bases are WCxf `flavio` (WET) and `Warsaw` (SMEFT); the normalization and sign
  conventions of each operator are not in the paper but in the WCxf basis files (https://wcxf.github.io,
  [1712.05298]; `wilson` package [1804.05033]).
- FlavorKit [1405.1434]: SARAH/SPheno's flavour observables. Its Table 1 (l -> l' gamma, l -> 3l',
  mu-e conversion, tau -> P l, h -> l l', Z -> l l'; B -> X_s gamma, B_{s,d} -> l l, B -> X_s l l,
  B -> K l l, B -> X_{d,s} nu nu, K -> pi nu nu, Delta M_{B_s,d}, Delta M_K, eps_K, P -> l nu) is the
  reference set of what FlexibleSUSY should cover. Its appendix A defines the operator basis
  (L = sum C_i O_i, dipoles normalized with e m_l) of SPheno's coefficients.
- SARAH/SPheno's full 1-loop B_{s,d} -> l l [1212.5074]: DR-bar, 't Hooft-Feynman gauge, no 2-loop QCD;
  H = 1/(16 pi^2) sum C O, and the Passarino-Veltman convention D0(PB) = -D0(DRT) of its appendix A,
  needed when comparing SPheno's box coefficients.

The full list, with which papers to cite for which feature, is in `README.rst`.
