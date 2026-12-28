# FlexibleSUSY: notes for Claude

FlexibleSUSY generates C++ spectrum generators for BSM models from SARAH model
files. The Mathematica meta code reads SARAH's output and fills C++ templates, which
gives a model directory with its own library and executable. FlexibleDecay, the decay
module, is part of it.

## Notes in other files

Further notes are loaded when working in their directories; read them first when a task touches
these topics from elsewhere:

| File | Topics |
|---|---|
| `meta/CLAUDE.md` | Mathematica style and checks, where code generation logic belongs, SARAH and Mathematica pitfalls (`conj`, global symmetries, contexts of flags, vertex lists, mixing angles, order of fermions in vertices), NPointFunctions, FeynArts/FormCalc, unitarity |
| `src/decays/CLAUDE.md` | FlexibleDecay: generated and fixed parts, decoupling scheme, colour factors, problems, thresholds, decay time |
| `templates/CLAUDE.md` | Pole masses, tadpoles and EWSB, SLHA conversion, CKM matrix and quark phases, RG running, FFV form factors, signs of the photon and gluon couplings |
| `config/CLAUDE.md` | Build system: progress counter, dependency files, stale objects in static libraries |
| `.claude/skills/cross-check/` | Cross-checks with SARAH, SPheno, CalcHEP, NMSSMCALC; flavour references (flavio, FlavorKit) |
| `.claude/skills/install/` | Installing FlexibleSUSY and its dependencies for a user; `check_env.sh` reports what is installed (read-only, also documented in `README.rst`) |
| `.claude/skills/create-model/` | Creating a new model (SARAH and FlexibleSUSY files) |
| `.claude/skills/test-change/` | Testing a change against the previous version: models, two trees, comparing generated code (`utils/compare_generated.py`) and outputs, timing, report |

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
| `utils/loop_decays/` | FeynArts/FormCalc scripts that produced the generic 1-loop decay diagrams (`make` regenerates `meta/generic_loop_decay_diagram_classes.m` and `src/decays/one_loop_decay_diagrams.*`; tested with FormCalc 9.5, 9.6 and 9.10; 9.10 gives equivalent but differently written expressions, so check a regeneration numerically by calling every `calculate_diagram_*` of the old and the new file with the same inputs) |
| `doc/` | Documentation (see "Further documentation" below) |
| `python/` | Python interface (`flexiblesusy` package, see "Python interface" below) |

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
- **Compiling without regenerating after a meta change:** when a change of `meta/` or `templates/`
  doesn't concern a model (or its regeneration can wait), `make ENABLE_META=no ...` compiles the
  existing generated code for that one call, as `--disable-meta` would, without reconfiguring (the
  progress counter in `config/Makefile.in` runs make this way too). It also leaves out the
  Mathematica tests and the Mathematica-generated test sources, and the tests registered with them
  (e.g. `test_MSSM_lfv_*`, which then fail to link when built by name: "undefined reference"); build
  those with a normal `make` once the code is generated. To skip one model permanently,
  `touch models/<M>/00_DELETE_ME_TO_RERUN_METACODE`; the generated sources depend on the stamp
  order-only, so nothing is recompiled. Either way the model's code doesn't contain the change.
- **Run times:** code generation takes minutes per model, and longer for large models.
  The slowest steps are usually the vertices, decays, `BrLTo3L` and unitarity.
- **`make -n` isn't a safe dry run:** it can still trigger the meta code, because the
  generated `module.mk` files are make prerequisites. Avoid it in a tree where the
  generated code matters.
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
  again by hand. `configure` writes `config.status` before it parses its options, so even
  `./configure --help` replaces it; `test/test_shell_completions.sh` does that.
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
  of at most about 20k lines (see `src/decays/CLAUDE.md`); a single MRSSM2 decay file of 306k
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
  It also reads the model files' flags (`UseHiggs2LoopMSSM`, ...) with a kernel to choose the
  model-specific modules: without a licence they count as False, the line "Updating model-specific
  modules in models/<M>/module.mk ..." shows only `(SM)`, and the compilation then fails with
  "'mssm_twoloophiggs.hpp' file not found" (seen 2026-12-12). The FormCalc check can fail the same
  way ("Checking for working FormCalc ... no"), which also writes `FSFormCalcAvailable = False` to `models/<M>/FlexibleSUSY.m`.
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
- **Moving generated code:** `make pack-<M>-src` packs one model's generated code. With
  `--with-install-dir=<dir>`, `make install-src` exports a standalone package without the
  meta code. It only exports files listed in the `module.mk` files (headers and `.inc`
  files too), so list new files there. Files in subdirectories are installed with
  `$(INSTALL_FILES)` (`config/install_files.sh`), which keeps their relative paths. Test an
  export by configuring and building it (the CI step "Testing install-src" does this for SM,
  but only in the `with-meta` jobs). The exported `configure` has no meta code and rejects
  `--disable-meta`.
- **Faster development builds:** `--enable-shared-libs` with
  `--with-cxxflags="-std=c++20 -O0 ..."` shortens compile times. `make CXX="ccache clang++"`
  avoids recompiling unchanged files after the meta code rewrites them. With shared
  libraries, executables link them by absolute path, so after moving the tree run
  `make clean-executables && make allexec`.
- **Each model gets** `models/<M>/run_<M>.x`, the command-line spectrum generator,
  `models/<M>/run_<M>.m` with the LibraryLink library, the Mathematica interface, and
  `models/<M>/<M>_metadata.json` (written by `meta/ModelMetadata.m`), which describes the
  model for the Python interface.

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
  `std::bit_cast`, `std::source_location`. Language: lambdas that capture a structured binding
  (`for (auto& [a, b] : m) f([&a] {...})`) need clang >= 16; use an init-capture (`[&x = a]`).
- **Boost uses without a std replacement (checked 2026-12-05, after #909, #911):** odeint
  (`rkf_integrator.cpp`), `boost::math::chi_squared` (p-values; no incomplete gamma in std),
  `boost::core::demangle`, Boost.Preprocessor in `src/loop_libraries/` (could become variadic
  templates, but that's a refactor), Boost.Test, `boost::mpl::list` in `test_linalg2.cpp` (Boost.Test
  type lists need MPL before Boost 1.67), `zeta`/constants/`lexical_cast` in `test_wrappers.cpp`
  (independent references and a benchmark, on purpose).

**Raising the requirements:** when a change (e.g. replacing Boost by a std feature) needs
a newer compiler or standard library, update both places that state the requirement in
the same change: the minimum versions in `configure` (`required_*_compiler_version`, or a
feature test with `try_compile_cpp_program` for things the version number doesn't
show, such as the standard library) and the "Requirements" list in `README.rst`. Also
update this section and mention the new requirement in `CHANGES.rst`.

## Python interface

`python/flexiblesusy` runs generated models from Python 3 (>= 3.8, standard library
only; numpy optional). See `python/README.md`.
- **Model-specific information** comes only from `models/<M>/<M>_metadata.json`: input
  parameters with their SLHA blocks, particles with PDG codes, and the SLHA output blocks
  of mixing matrices and model parameters. Don't hard-code model details in Python; extend
  the metadata (`meta/ModelMetadata.m`) instead, and increase `$formatVersion` there and
  `SUPPORTED_METADATA_FORMAT` in `model.py` if the meaning of a field changes.
- **SLHA conventions:** values in `Block gauge` are written with the GUT normalization of
  `g1` (`slha_factor` in the metadata), and Majorana masses can be negative with real
  mixing matrices, as in the SLHA output.
- **Backends:**
  - `slha` runs `run_<M>.x` and parses its SLHA output. The executable exits with a
    non-zero code when a point has problems but still writes the output, so only a missing
    or unreadable output counts as a failure.
  - `compiled` loads `models/<M>/flexiblesusy_<M><suffix>`, a pybind11 module built with
    `./configure --with-python=<interpreter>`. It binds `<M>_session`
    (`templates/session.{hpp,cpp}.in`): the calculation part of the LibraryLink code without
    MathLink, filled by `WriteMathLink`. The spectrum stays in memory, so
    `Result.observables()` and `Result.decays()` are calculated on demand. The backend must
    apply the same settings overrides as `run_<M>.x` (`templates/run.cpp.in`), or the two
    backends give different spectra (e.g. SM masses missing from `MASS`).
  - The session's SLHA output always contains the decay table, as zero-width `DECAY` blocks
    if no decays were calculated, so don't read decays from the spectrum output.
- **pybind11:** the module is built for one interpreter (suffix such as
  `.cpython-314-x86_64-linux-gnu.so`); other Python versions fall back to `slha`. Some
  distributions ship the C++ headers separately (e.g. `python3XX-pybind11-devel`): with only
  the Python package, `python -m pybind11 --includes` points to a missing directory, which
  `configure` checks.
- **Changing `templates/module.mk.in`:** `models/<M>/module.mk` is written by `createmodel`,
  not by the code generation, so run `./createmodel --name=<M> -f` and then `./configure`
  again (`createmodel` leaves the top-level `Makefile` unconfigured).
- **Tests:** `cd python && python3 -I -m unittest discover -s tests`, or
  `make test/test_python_interface.sh.xml`. `-I` matters: a package named `tests` in the
  user's site-packages can shadow `python/tests`. The MSSM tests are skipped unless the
  MSSM is generated and built.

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
- **Loop library:** `FlexibleSUSY[31]` in the input selects it (0 softsusy, 1 Collier,
  2 LoopTools, 3 fflite). The environment variable `FLEXIBLESUSY_LOOP_LIBRARY` is only
  read when this entry is -1, which is the default when it's missing
  (`src/loop_libraries/loop_library.cpp`). An explicit `31 0`, as in the generated
  inputs, wins over the environment variable. `Loop_library::set(n)` switches the library
  for all later calculations of the process (each library object is created once and kept, so
  references from `Loop_library::get()` stay valid); `set(-1)` without the environment variable
  keeps the current one. Switch between calculations, not during one: threads of a running
  calculation would continue with the new library.
  The spectrum (self-energies, tadpoles, `weinberg_angle`) uses the same library as the
  observables and decays, so a library-level change (e.g. of the UV constant Delta)
  also moves the DR-bar/pole-mass point.
- **Scale of a_l and the LFV observables:** `AMM`, `BrLToLGamma`, `BrLTo3L` and `LToLConversion`
  are calculated at the mass of the lightest charged BSM particle (`AMM`AMMGetMLCP`), with one run
  model shared by all of them (`<M>_amm::run_to_amm_scale()`, `RunToAMMScale` in `meta/Observables.m`):
  RG running, then tree-level DR-bar masses. They don't re-solve the EWSB there: tree-level masses
  must come from the DR-bar parameters, not from a solution with loop tadpoles (bug fixed 2026-12;
  before, the LFV observables did, which shifted mu in the MSSM).
- **Loop-induced decays are only calculated with Collier or LoopTools.** With softsusy or fflite
  (or without Collier/LoopTools configured) the other decays are calculated, the loop-induced
  channels are skipped (a warning in DCINFO; generated code: `loop_library_for_loop_decays()` around
  channels without tree-level diagrams), and so are the outputs built from them (EFFHIGGSCOUPLINGS,
  normalized effective couplings, HiggsTools, Lilith).
- **Block `FlexibleDecay` (`src/decays/flexibledecay_settings.cpp`):**

  | Entry | Setting |
  |---|---|
  | 0 | calculate decays |
  | 1 | minimum BR to print (set 0 to see all channels) |
  | 2 | higher-order corrections (digits SM\|BSM, default 41) |
  | 7 | HiggsTools |
  | 8 | Lilith |
  | 9 | pole Higgs mixings (default 1) |
  | 10 | threads for the three-body decays (default 0 = automatic) |

## Tests

- **Building a test:** `make test/test_<name>.x`, then run `./test/test_<name>.x`.
  Running it directly shows the Boost output.
- **Running test sets:** `make alltest` only builds the tests. `make execute-tests` runs
  all of them, and `make execute-compiled-tests`, `make execute-meta-tests` and
  `make execute-shell-tests` run one kind. They write `test/*.xml` and
  `test/*.log`, summarized in `test/test.xml`. Only a passed test keeps its `.xml`, so the next
  call runs the failed tests again and skips the passed ones (also after a change of
  `FLEXIBLESUSY_LOOP_LIBRARY`: run `make clean-test-log` before switching). `make -B <target>` forces a rebuild, and
  `make clean-test-log` or `make clean-test` clean up.
- **A single Mathematica test:** `make test/test_<name>.m.xml`. It needs the `meta/`
  directory on the Mathematica path, which the rule adds. A meta test loads SARAH,
  FlexibleSUSY, `TestSuite` and the package under test, and ends with
  `PrintTestSummary[]`.
- **Registering a test:** add it to `TEST_SRC`, `TEST_META` or `TEST_SH` in
  `test/module.mk`. Model tests are inside `ifeq ($(WITH_<M>),yes)` blocks, and a model
  test needs a rule `$(DIR)/test_<name>.x: $(LIB<M>)`. A test that runs a model's spectrum generator
  (`models/<M>/run_<M>.x`, from a shell script, a Mathematica test or `run_cmd` in C++) also needs
  `$(DIR)/test_<name>.<sh|m|x>.xml: $(EXE<M>_EXE)`, and one that loads `<M>_librarylink.m` needs `$(LL<M>_LIB)`;
  otherwise `make execute-tests` runs it before the executable exists. The model variables are empty for models
  that aren't configured.
- **FlexibleDecay tests** (`test_<M>_FlexibleDecay`) are only added when
  `FLEXIBLESUSY_LOOP_LIBRARY` is 1 or 2 at **make** time, and need it at run time too:
  `FLEXIBLESUSY_LOOP_LIBRARY=1 make test/test_SM_FlexibleDecay.x`.
- **Tolerances:** many tests compare with stored reference values at tight tolerances
  (down to 1e-16). A change of the last digit can fail them without a real error.
  Constrained GUT-boundary models amplify small input changes: in CE6SSM (alpha_GUT ~ 0.1, m0, m12, A0 as EWSB
  outputs) a relative change of sin^2 theta_W at M_Z moves m0^2 about 50 times as much and a_mu about 25 times
  (#601: 8e-5 gave -0.2 % in a_mu). Larger moves of such references are physical, not a sign of a bug.
  Comparisons of the semi-analytic solver are just as sensitive: at the CMSSMSemiAnalytic example point m0Sq moves
  about 1e5 times as much as M_W or theta_W, so compare a change at precision 1e-4 with the converged result at 1e-8
  (did it get farther from it?), not only with the old output. CE6SSM has several EWSB solutions, and the solver can
  land on another one after any change (also between precisions of the same version): such points differ by O(1).
- **Comparing outputs in shell tests:** use `utils/numdiff.sh` (sh and awk only; `-a`/`-r` tolerances,
  `-b`, `-q`; exit status 0/1/2 as numdiff), not the numdiff program, which many distributions don't
  package (#903). Its own test is `test/test_numdiff.sh`.
- **Shell tests must fail when something is missing:** use the helpers of `test/test.sh` (`run_sg`, `run_softsusy`,
  `slha_entry`, `check_close`, `check_less`, `check_files_close`; tested by `test/test_shell_helpers.sh`). They fail for
  a failing generator, SPINFO 4, a missing value or an empty file. `if test $diff -ne 1; then FAIL; else OK` passes for
  an empty `$diff`, and `a | b` loses the exit status of `a`. In C++ tests that loop over data (files, random points),
  check the number of points, and give random data a fixed seed (`test/random_MSSM_dataset.hpp`).
- **Rephasing test of observables:** `test_MSSMCPV_rephasing_observables` checks that the EDMs, a_mu,
  l -> l' gamma, l -> 3l', mu -> e conversion and all decay widths of MSSMCPV don't change under an R rotation of the CP phases and a
  rephasing of the lepton fields (at a point with CP phases and lepton flavour violation). When adding a
  new observable to FlexibleSUSY, enable it in MSSMCPV if it applies there and add it to this test (or to
  a similar rephasing check in a model that has it), so that its handling of complex phases is tested.
- **Choosing models to test a change:** don't test across all models (code generation of
  the large ones takes hours); pick a small set that covers the model features the change
  can touch, and list the rest as not tested. Features and models that have them:

  | Feature | Model |
  |---|---|
  | non-SUSY, SM | `SM` |
  | two Higgs doublets | `THDMII` (`GrimusNeufeld`: 2HDM + Majorana neutrino) |
  | leptoquarks, SU(2) triplet | `S3` (SM + triplet scalar leptoquark), `ScalarLeptoquarks` |
  | SUSY with quark and lepton flavour violation (full 3x3 matrices) | `MSSM` |
  | flavour-diagonal SUSY (NoFV) | `MSSMNoFV`, `CMSSMNoFV` (no decays) |
  | complex parameters, CP violation | `MSSMCPV`, `NMSSMCPV` (+ singlet) |
  | extra U(1), Z' | `UMSSM` |
  | CKM basis | `CMSSMCKM` |
  | extended gauge group (left-right) | `LRLR` |
  | Dirac gauginos, R-symmetry, NPointFunctions observables | `MRSSM2` (slowest to generate) |
  | solvers: semi-analytic, EFT Higgs, Himalaya | `CMSSMSemiAnalytic`, `MSSMNoFVEFTHiggs`, `NUHMSSMNoFVHimalaya` |
  | several charged Higgs bosons, SU(2) triplet VEV | `TMSSM` (3 H^±), `MRSSM2` |

  Check that a test model computes what the change touches: the NoFV models, `cCMSSM`, `CSE6SSM`,
  `BLSMlightZp` and `GrimusNeufeld` set `FSCalculateDecays = False` in their model file, so changes of
  the decays, or of what is computed from them (effective Higgs couplings, HiggsTools, Lilith), can't be
  tested there (`grep -L 'FSCalculateDecays *= *False' model_files/*/FlexibleSUSY.m.in` lists the others).

  When a change touches only one part (e.g. an observable), switch off the parts it can't
  affect in the test models before generating code: append `FSCalculateDecays = False;` and
  `FSUnitarityConstraints = False;` (and drop unrelated `ExtraSLHAOutputBlocks` entries) to
  `models/<M>/FlexibleSUSY.m`. Decays dominate code generation and compilation time. Build
  the old and the new code from the same reduced model, so that the comparison stays fair.
- **CI:** the `with-meta` jobs in `.github/workflows/tests.yml` activate a Wolfram Engine
  first. If they fail at "Activate Wolfram Engine", no test ran.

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
  (`constexpr std::array`, parameter packs, fold expressions, `src/type_list.hpp` for lists of types). Boost.MPL,
  Fusion and Hana are no longer used (they were mixed because CXXDiagrams was written for C++11, issue #239; replaced
  in #839-#842, #909, #911): don't add them back, and write a map keyed by type with the standard library (e.g. a
  type list and an index found by a fold expression). The one exception is the type list of
  `BOOST_AUTO_TEST_CASE_TEMPLATE` (`test_linalg2.cpp`), which must be an MPL sequence with Boost < 1.67.
- **C++ style:** C++ code follows `.clang-format`
  (`clang-format -style=file -i <file>` from the root). Don't run it on templates:
  it breaks the `@placeholders@`.
  `git clang-format <base>` refuses to touch files with unstaged changes ("Please commit, stage,
  or stash them first"); use `git clang-format --diff <base> -- src test | git apply` instead. It also
  treats `.m` files as Objective-C, so restrict it to C++ paths.
  In Claude Code, the project hook `.claude/hooks/clang-format.sh` (registered in
  `.claude/settings.json`) formats the changed lines of each C++ file after every edit, and whole new
  files; it skips `templates/`, `*.in`, the generated `models/<M>/` code and the files in `.clang-format-ignore`
  (`src/loop_libraries/libcollier_wrapper.cpp` is Fortran, preprocessed by cpp), so format C++ inside templates by hand.
  `.clang-format-ignore` also keeps `git clang-format` (clang-format >= 18) and `utils/tidy-check.sh` off that file.
  It can also reformat lines next to an edit, so review the diff before committing.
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
  `utils/tidy-check.sh [<base>]` does this: it reports the diagnostics on lines changed relative to
  `<base>` (default: the merge base with `origin/development`, uncommitted changes included). It needs a
  configured checkout for the include paths. Run it before committing C++ changes.
- **Wolfram Language changes:** after changing `meta/*.m` or `test/*.m`, run `utils/wl-check.sh`
  and `utils/wl-leaks.sh` before generating code or committing (details in `meta/CLAUDE.md`).

## Pitfalls

- **GSL's 1D minimizers (`gsl_min_fminimizer_*`):** `gsl_min_fminimizer_set` needs a bracket with
  f(guess) < f(lower), f(upper), and `iterate` a finite function value; otherwise they call GSL's error
  handler, which aborts by default. Brent can't shrink the bracket below about 1e-8 |x| (sqrt of the
  machine epsilon), quad-golden stops at about 1e-6 |x|, so tighter `gsl_min_test_interval` tolerances
  run to the iteration limit.
- **Lepton and quark masses in `softsusy::QedQcd`:** `qedqcd.displayMass(softsusy::mMuon)` (and `mElectron`, `mTau`, the
  quarks) is the MS-bar mass at qedqcd's current scale (M_Z after `to()`), not the pole mass. For pole masses use
  `displayPoleMel()`, `displayPoleMmuon()`, `displayPoleMtau()` (the SMINPUTS values).
- **Light quark masses below 2 GeV:** `softsusy::QedQcd::run_to` keeps m_u, m_d and m_s fixed below 2 GeV (they are
  defined there; `QedQcd::massBeta`), while alpha_s keeps running. Code that needs them at a lower scale, e.g. to combine
  them with Wilson coefficients run there with QCD, must run them itself.
- **Eigen comma initialization:** it assigns in order, so `a << a[0] + a[1], a[0];` uses
  the new `a[0]` for the second element.
- **Fortran routines shared with other libraries:** Fortran symbols and common blocks are global, and an executable's copy
  replaces the one of the same name in a shared library. The 2-loop routines in `model_specific/MSSM_higgs` are also in
  Himalaya, so they have the suffix `FS` (`ddshiggsfs_`; test `test_MSSM_higgs_symbols.sh`). Give new Fortran code
  from the literature its own names, too.
- **Shell scripts:** prefer `bash` for scripts with variable expansion. Some interactive
  shells, such as zsh, parse `$VAR:path` as a modifier.
  Scripts must also work on macOS (bash 3.2, BSD tools): write `sed -i.bak ... && rm -f <file>.bak` (`sed -i` without
  suffix differs between GNU and BSD), `sed -E` instead of `\?`, `\+`, `\|`, no `\n` in a sed replacement, `printf`
  instead of `echo` with `\n` or `\t`, no `mapfile`, `${a[@]+"${a[@]}"}` for arrays that can be empty under `set -u`, and no
  slash after the source directory of `cp -r`. To test without a Mac: the container images `bash:3.2` and
  `chimeralinux/chimera` (FreeBSD's sed, cp, sh).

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
- **Name lookups aren't bounds-checked:** `<M>_info::parameter_names`/`particle_names` getters index
  plain arrays. `Problems` maps out-of-range parameter indices to -1 (the scale) since #786, but other
  callers must check the index themselves.
- **Profiling:** `valgrind --tool=callgrind --callgrind-out-file=callgrind.log <exe> <args>`.
  Read the result with `callgrind_annotate` or KCachegrind. `--inclusive=yes` shows where
  the time goes, including callees.
- **Where spectrum time goes:** in the 1-loop self-energies inside the pole-mass momentum iteration, in the RG
  running (3-loop soft betas in the MSSM) and in the Δr calculation of the low-scale constraint
  (`<M>_weinberg_angle`, mostly the box diagrams). Until #833 the matrix function `self_energy_<X>_1loop(p)` called
  the element function for each element (loop functions and vertices evaluated n(n+1)/2 times); since then it
  stores them in tables (`make_index_table`, `src/index_table.hpp`) and gives bitwise the same result, which
  `test_MSSM_self_energy_matrices` checks.
  The shipped `LesHouches.in.<M>` use loop library 0 (softsusy), so the loop-induced decays are skipped there.
- **Loop functions at zero external momenta:** the NPointFunctions boxes (BrLTo3L, LToLConversion) call
  `Loop_library::get().D(...)` with all momenta 0. There COLLIER expands in the vanishing Gram determinant (`calcDgpf`):
  ~17 us per call, it allocates and frees large arrays each time (most page faults of an MRSSM2 run) and loses up to 2e-9
  for nearly degenerate masses; LoopTools returns NaN for D_i, D_ij, a wrong D0 for three equal masses and takes 2 ms. All
  zero-momentum coefficients are divided differences of x^p log x over the squared masses (Hermite-Genocchi), which
  `src/divided_difference.cpp` computes stably; scale the nodes (or masses) to O(1) first, otherwise the polynomial part
  x^p log(c) of the kernel costs digits (2.5e-9 at 1 TeV^2).

## Further documentation

| Topic | Where |
|---|---|
| Model file variables (`FSModelName`, `EWSBOutputParameters`, boundary conditions, `FSDecayParticles`, ...) | `doc/model_file.rst` |
| Creating a new model (SARAH + FlexibleSUSY files) with Claude: the skill, keep it up to date with pitfalls found | `.claude/skills/create-model/SKILL.md`, `doc/create_model_with_claude.rst` |
| Shipped models, each with a one-line description and the feature it illustrates | `doc/models.rst` |
| SLHA input entries (except `FlexibleDecay`) | `doc/slha_input.rst` |
| FlexibleDecay: options, LibraryLink use, comparison with NMSSMCALC | `doc/observables/FlexibleDecay.rst` |
| The Mathematica interface | `doc/librarylink.rst` |
| The Python interface | `python/README.md` |
| FlexibleEFTHiggs | `doc/FlexibleEFTHiggs.rst` |
| Loop libraries: capabilities, configuring, choosing at run time, which to use, UV check | `doc/loop_libraries.rst` |
| Adding a loop library | `doc/add_loop_library.rst` |
| Neutral gauge bosons of extra-U(1) models (mixing angles, sign of ThetaWp, light Z', loops, `ANGLES` output) | `doc/extra_u1_gauge_bosons.rst` |
| Reusable meta code packages (loop functions, RGE integrator, SM/MSSM beta functions) | `doc/meta_code.rst` |
| Run-time speed for scans: input settings, compiler and flags (clang++ vs g++, LTO), glibc malloc tunables, with measurements | `doc/performance.rst` |
| Observables | `doc/observables.rst` |
| Wiki: code formatting, development build profile, debugging, profiling, unit tests, Wolfram Language coding guide, SARAH pitfalls | https://github.com/FlexibleSUSY/FlexibleSUSY/wiki |
| SARAH's wiki: model files (`Particles.m`, `Parameters.m`, eigenstates, rotations, gauge fixing, phases), conventions, `ModelOutput`, loop calculations and loop functions, RGEs, tadpoles, SPheno output and flags, FlavorKit, CalcHEP/micrOMEGAs, FeynArts and Vevacious interfaces. The pages are rendered by JavaScript, so a plain fetch gets only the title: list them with `curl -s https://gitlab.in2p3.fr/api/v4/projects/goodsell%2Fsarah/wikis` and read one as Markdown with `.../wikis/<slug>` (field `content`) | https://gitlab.in2p3.fr/goodsell/sarah/-/wikis/home |

Main references:
- FlexibleSUSY [1406.2319], [1710.03760]
- FlexibleEFTHiggs [1609.00371]
- FlexibleDecay [2106.05038]
- NPointFunctions [2402.14630]
- Unitarity constraints [1805.07306]

The full list, with which papers to cite for which feature, is in `README.rst`.
