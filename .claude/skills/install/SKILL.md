---
name: install
description: Install FlexibleSUSY and what it needs - compilers, Boost, Eigen, GSL, the Wolfram kernel and SARAH, and optionally loop libraries (COLLIER, LoopTools), FeynArts/FormCalc, TSIL, Himalaya, GM2Calc, HiggsTools and Lilith - then configure, build and run a first model. Use when the user wants to install or set up FlexibleSUSY, when configure or the first build fails, when a dependency is missing or not found, or when they ask what they need for a feature (decays, l -> 3l', Higgs constraints).
---

# Installing FlexibleSUSY

The goal is a working spectrum generator for the models the user wants, with exactly the optional pieces they need, ending with a run whose output is checked. `README.rst` ("Building FlexibleSUSY") lists the requirements and the standard commands; this skill adds the order, the checks and the failures people hit. Read the repository's `CLAUDE.md` too: its sections on building, the Mathematica kernels and configure options apply here.

Ground rules:

- **Ask before installing anything system-wide.** Commands with `sudo`, a package manager or Homebrew change the user's system: show the exact command and let the user run it (in Claude Code they can type `! <command>`), or run it only after they agree. Libraries built from source go into a directory the user chooses (suggest one, e.g. `~/hep`), never into `/usr`.
- **The Wolfram kernel can't be installed or licensed by you.** Explain how, and wait for the user.
- **Check first, then install.** Run the environment check below before giving any instructions, and again at the end.
- **Kernels are scarce.** Common licences allow 2 main kernels. Don't start a kernel (the check script, `configure`, a code generation) while two already run (`pgrep -x WolframKernel -a | grep -vc -- -subkernel`).
- **hepforge.org needs a browser.** As of 2026-12 it answers `wget` and `curl` with a bot-check page (HTML, HTTP 200) instead of the file, so SARAH and COLLIER can't be downloaded by a script: `install-sarah` then fails at `tar` with "not in gzip format". Don't try to get around the check. Ask the user to download the tarball in a browser and tell you where it is, then check it with `gzip -t <file>`. feynarts.de (LoopTools, FeynArts, FormCalc) and GitHub/GitLab still work from scripts.
- **Install the newest releases.** Before installing anything from source, run `bash .claude/skills/install/latest_versions.sh`: it looks up the newest release of each dependency (GitHub and GitLab tags, download pages; a few seconds) and prints it with FlexibleSUSY's minimum version and the download URL. Use these versions and URLs, not version numbers remembered from earlier installations or written in this file. For SARAH and COLLIER it can't see the version (hepforge's bot check): ask the user to look at the download page in a browser and take the newest. Packages from the system's package manager are fine as they are if they meet the minimum; don't replace them by source builds only to get a newer version. If a newest release is a new major version (e.g. Eigen 5, a HiggsTools 2), say so: the configure check and the first model run (step 5) are then the test, and an incompatibility belongs in `BUGS.md`/an issue, with the previous release as the workaround.
- **Note what you learn.** A failure this skill doesn't cover belongs in this file (and in `README.rst` if users need it), so the next installation goes faster. Propose the addition to the user.

## 1. Find out what the user needs

Ask, unless it's already clear:

1. **Which models**, and do they need to **generate code** (their own model, a changed model file, development) or only **compile and run shipped models**? Generating needs a Wolfram kernel and SARAH. Running only shipped models doesn't: the release on GitHub has pre-generated code for many of them (step 5).
2. **Which features.** Each optional piece is needed only for some of them:

   | Piece | Needed for | Without it |
   |---|---|---|
   | COLLIER or LoopTools | loop-induced decays (h -> gamma gamma, h -> g g, ...), and what is built from them: effective Higgs couplings, HiggsTools, Lilith | those decays are skipped, the other decays work (releases up to 2.9.0 calculate no decays at all without them) |
   | FeynArts + FormCalc (Mathematica packages) | NPointFunctions observables at code generation: l -> 3l', mu -> e conversion, `BrDLToDL` | the code generation leaves them out with only a warning |
   | TSIL | models with 2-loop functions, e.g. `HSSUSY` | those models don't build |
   | Himalaya | also `HSSUSY` with its shipped input (`EXTPAR 100` LambdaLoopOrder = 3) | the run stops with "3-loop corrections to lambda require Himalaya"; set `100 2` in the input |
   | Himalaya | 3-loop Higgs mass in the MSSM (`*Himalaya` models) | those models don't build |
   | GM2Calc | MSSM a_mu with GM2Calc | that observable is off |
   | HiggsTools (+ HBDataSet, HSDataSet) | HiggsBounds/HiggsSignals constraints | no constraints |
   | Lilith (+ Python 3 development files) | Higgs signal strengths with Lilith | no Lilith output |
   | Boost.Test library, and a git clone (release tarballs have no `test/`) | `--with-optional-modules=test` | the tests don't link; with a tarball configure stops (`module directory "./test" does not exist`) |
   | SQLite (`libsqlite3-dev`, `sqlite-devel`) | writing results to an SQLite database | only that output is missing (configure warns `sqlite3.h not found`, in releases up to 2.9.0 `sqlite.h not found`) |

3. **Where:** own Linux or macOS machine with admin rights, a cluster without root (use environment modules, Conan or builds in the home directory), or a container.

Start with the minimum for the first goal and add the rest after the first model runs: an installation that fails in one optional piece is harder to debug.

## 2. Check the environment

```sh
bash .claude/skills/install/check_env.sh            # add --math-cmd=wolfram for the Wolfram Engine
```

It reads only, takes seconds (up to a minute when it starts the kernel), and prints one line per item: `ok`, `missing`, `old`, `warn` or `info`. It reports the OS, cores, memory and disk; make, cmake, gfortran; each C++ compiler with a real C++20 test (`<concepts>`, `<span>`, `<numbers>`), which catches clang with an old libstdc++; Boost, Boost.Test, Eigen, GSL with versions; optional libraries found by file name under `$HOME`, `/usr/local` and `/opt` (`--search=<dir>` for others); and, with one kernel run, the Wolfram version, the licence limits, SARAH, FeynArts and FormCalc. `--no-math` skips the kernel.

Minimum versions (from `configure` of the development version; older releases check less, and what their `configure` says counts): g++ >= 10.1 or clang++ >= 10 with libstdc++ >= 10 (Apple clang on macOS), a Fortran compiler, Boost >= 1.62 but not 1.64, Eigen >= 3.3, GSL >= 2.0, Wolfram kernel >= 11.0, SARAH >= 4.11.0, FeynArts >= 3.10, FormCalc >= 9.8.

Summarize the result for the user as: what is there, what is missing for their goal, and what you propose to install.

## 3. Install the required libraries and tools

Package names (check with the package manager's search when one isn't found):

| System | Command |
|---|---|
| Debian, Ubuntu | `sudo apt-get install build-essential lsb-release gfortran cmake wget libboost-dev libboost-test-dev libeigen3-dev libgsl-dev` (`python3-dev` for Lilith). Releases up to 2.9.x find libraries in `/usr/lib/<arch>-linux-gnu` only with `lsb_release` and `dpkg-architecture` (from `lsb-release` and `dpkg-dev`, which minimal systems and containers lack); otherwise pass `--with-boost-libdir=/usr/lib/x86_64-linux-gnu`. Later versions read `/etc/os-release` and don't need them |
| Ubuntu 20.04 | its g++ is 9: add `g++-10` and configure with `--with-cxx=g++-10` |
| Fedora, RHEL, Alma, Rocky | `sudo dnf install gcc-c++ gcc-gfortran make cmake wget boost-devel eigen3-devel gsl-devel` (`python3-devel`) |
| openSUSE | `sudo zypper install gcc-c++ gcc-fortran make cmake wget boost-devel libboost_test-devel eigen3-devel gsl-devel` (`python3-devel`) |
| Arch | `sudo pacman -S gcc gcc-fortran make cmake wget boost eigen gsl` |
| macOS | `brew install gcc boost eigen gsl` (gcc gives gfortran; compile C++ with Apple clang), then pass the Homebrew directories to `configure` as in `README.rst` |
| no root | Conan: `pip install conan; conan profile detect; conan install . --build=missing -pr:h ./conan_profile` in the checkout gives Boost, Eigen, GM2Calc and TSIL (then `source conanrun.sh` before running tests or programs; `conanfile.txt` pins their versions, which can be older than the newest releases: compare with `latest_versions.sh` and build a newer one from source if the user wants it); GSL from `module avail` or built from source with `./configure --prefix=<dir>` |

Without root and without Conan, the required libraries can be built from source into `$P` as well: Eigen (`https://gitlab.com/libeigen/eigen/-/archive/<v>/eigen-<v>.tar.gz`, CMake, header-only; then `--with-eigen-incdir=$P/eigen/include/eigen3`), GSL (`https://ftp.gnu.org/gnu/gsl/gsl-<v>.tar.gz`, `./configure --prefix=$P/gsl && make && make install`; then `--with-gsl-config=$P/gsl/bin/gsl-config`), Boost (`https://archives.boost.io/release/<v>/source/boost_<v with _>.tar.gz`, `./bootstrap.sh && ./b2 install --prefix=$P/boost`, takes a while; then `--with-boost-incdir`/`--with-boost-libdir`) and CMake (`pip install --user cmake` is quickest). If a program then fails with "error while loading shared libraries", add the library directory to `LD_LIBRARY_PATH`.

On RHEL-like systems Eigen may need EPEL, and old releases need a newer gcc (`gcc-toolset-*`). After installing, run the check again.

## 4. Wolfram kernel and SARAH (only for code generation)

- **Kernel:** Mathematica, or the free Wolfram Engine for Developers (wolfram.com/engine, for non-commercial use). The Wolfram Engine is activated once with `wolframscript` (it asks for the Wolfram ID and password); check with `wolframscript -code 1+2`. Its kernel command is `wolfram` or `math` (e.g. `/usr/local/Wolfram/WolframEngine/<version>/Executables/math`); if neither is in `PATH`, pass the full path as `--with-math-cmd=` to `configure` and `install-sarah`.
- **Licence limits:** the check prints `$MaxLicenseProcesses` and `$MaxLicenseSubprocesses`. With 2 main kernels, a code generation plus an interactive session use all of them, and a third fails with "Invalid password" or as SARAH not loading. Tell the user this: it is the most confusing failure of a new installation.
- **SARAH:** `./install-sarah` downloads it into `~/.Mathematica/Applications/` and adds it to `$Path` in `~/.Mathematica/Kernel/init.m`. For the Wolfram Engine use `./install-sarah --flavour=WolframEngine` (directories under `~/.WolframEngine/`), and `--with-math-cmd=` for a kernel outside `PATH`; `./install-sarah --help` lists the default version, which can be older than the newest SARAH: pass `--version=<newest>`. While hepforge blocks scripted downloads (see the ground rules), the download fails: the user downloads `SARAH-<v>.tar.gz` from https://sarah.hepforge.org in a browser, then `./install-sarah --tarball=<file>` installs it (with the same `--flavour=`/`--with-math-cmd=`). Versions whose `./install-sarah --help` doesn't list `--tarball=` (older versions, e.g. release 2.9.0) fail at `tar`; install by hand there:
  ```sh
  B=~/.Mathematica            # ~/.WolframEngine for the Wolfram Engine; ~/Library/Mathematica or ~/Library/WolframEngine on macOS
  mkdir -p $B/Applications $B/Kernel
  tar -xf SARAH-<v>.tar.gz -C $B/Applications && ln -sfn $B/Applications/SARAH-<v> $B/Applications/SARAH
  echo "AppendTo[\$Path, \"$B/Applications/SARAH/\"];" >> $B/Kernel/init.m
  ```
  (the kernel's `$UserBaseDirectory`, printed by the environment check, is the right `B`). Check: the environment check reports `ok SARAH <version>`.
- **FeynArts and FormCalc (optional):** `FeynInstall` from feynarts.de installs FeynArts, FormCalc and LoopTools and registers them in the kernel's `init.m` (it may ask questions; let the user run it). FormCalc compiles its helper programs (`./compile` in its directory), which needs a C compiler. The LoopTools that FeynInstall builds may lack `-fPIC`; build the one FlexibleSUSY links as in step 6.

## 5. Configure, build and run a first model

Pick a small first model: `SM` (non-SUSY, about 10 min of code generation) or `MSSM`/`CMSSM` (SUSY). Large models (`MRSSM2`, `E6SSM`) take 30-40 min to generate and GBs of memory to compile; leave them for later.

**With code generation:**

```sh
./createmodel --name=SM
./configure --with-models=SM [--with-cxx=<compiler from the check>] [--with-math-cmd=<kernel>] [optional pieces, step 6]
make -j<cores>
```

**Without a Wolfram kernel**, from pre-generated code: download `<Model>.tar.gz` from the GitHub release of the same version as the checkout (https://github.com/FlexibleSUSY/FlexibleSUSY/releases; `git describe --tags` shows the version; in an unpacked release tarball the directory or tarball name does), unpack it in the root of the checkout (it contains `models/<Model>/`), then

```sh
./configure --with-models=<Model> --disable-meta [...]
make -j<cores>
```

**Read the configure output before running make**, not only its last line. Look for:

- `not ok` or `Error:` lines, which stop it.
- `FeynArts installation ... ok (not installed)` when the user wants FeynArts: the check failed (often because no kernel licence was free) and NPointFunctions observables will be silently left out. Rerun configure when no other kernel runs.
- Optional pieces the user asked for that show as disabled or not found: give configure their directories (step 6).
- Boost.Test not found while tests are enabled: add `--with-boost-libdir=<dir with libboost_unit_test_framework>`.

`make showbuild` prints the final settings.

Memory: choose `-j` so that each compiler process has 1-2 GB (decay files of large models need more); the check prints the available memory.

**Run and check:**

```sh
models/SM/run_SM.x --slha-input-file=model_files/SM/LesHouches.in.SM --slha-output-file=SM.spc
```

Check that `SPINFO` has no problems (entry 4) or only expected warnings, and that the output has sensible values: for the SM the Higgs pole mass near 125 GeV (`MASS` entry 25) and M_W near 80.4 GeV (entry 24). Tell the user the output file and these values.

## 6. Optional pieces

Take `<v>` and the URLs from `latest_versions.sh` (see the ground rules), and download with `wget` or `curl -LO` into `$P/src` (except the hepforge ones). Build each into the user's prefix (here `$P`), then pass its directories to `configure`. Libraries land in `lib` or `lib64` depending on the system: find them with `find $P -name 'lib<name>*'` instead of guessing. Static libraries must be built with `-fPIC`.

- **COLLIER** (https://collier.hepforge.org; download `collier-<v>.tar.gz` in a browser, see the ground rules):
  ```sh
  tar -xzf collier-<v>.tar.gz
  cmake -S collier-COLLIER-<v> -B collier-build -Dstatic=ON -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DCMAKE_Fortran_COMPILER=gfortran -DCMAKE_INSTALL_PREFIX=$P/COLLIER
  cmake --build collier-build -j4 && cmake --install collier-build
  ```
- **LoopTools** (https://www.feynarts.de/looptools):
  ```sh
  cd LoopTools-<v>
  FC=gfortran FFLAGS="-O2 -fPIC" CFLAGS="-O2 -fPIC" CXXFLAGS="-O2 -fPIC" ./configure --prefix=$P/LoopTools
  make -j4 && make install
  ```
  Configure FlexibleSUSY with both:
  `--with-loop-libraries=collier,looptools --with-collier-incdir=$P/COLLIER/include --with-collier-libdir=$P/COLLIER/lib --with-looptools-incdir=$P/LoopTools/include --with-looptools-libdir=$P/LoopTools/lib64`.
  fflite (shipped) can't be combined with COLLIER or LoopTools. `doc/loop_libraries.rst` explains the libraries and which to choose. The shipped SLHA inputs select the built-in library (`FlexibleSUSY[31] = 0`), which skips the loop-induced decays: set entry 31 to 1 (COLLIER) or 2 (LoopTools) to get them.
- **TSIL** (`https://www.niu.edu/spmartin/TSIL/tsil-<v>.tar.gz`): unpack it where it should stay and build in place with `make TSIL_OPT="-O3 -funroll-loops -fPIC -std=gnu17"` (TSIL 1.46 doesn't compile in C23, the default of GCC >= 15: "incompatible pointer type" errors in `initialize.c`; `-std=gnu17` avoids them, and older compilers accept it too), then check it with `./tsil.tst TestData/* | tail -4` (for the default `long double` build TSIL documents 313 PASS, 7 WARN, 0 FAIL), then `--with-tsil-incdir=<dir> --with-tsil-libdir=<dir>` (the same directory). Its `Makefile` chooses `long double` (`TSIL_SIZE_LONG`, the default) or `double`; `configure` reads that choice from the `Makefile`, so keep the `Makefile` next to the library. Conan also provides it.
- **Himalaya** (`https://github.com/Himalaya-Library/Himalaya/archive/refs/tags/<v>.tar.gz`, tags without `v`) and **GM2Calc** (`https://github.com/GM2Calc/GM2Calc/archive/refs/tags/v<v>.tar.gz`): CMake projects that need Eigen (GM2Calc also Boost):
  ```sh
  cmake -S <src> -B <src>/build -DCMAKE_INSTALL_PREFIX=$P/<name> -DCMAKE_POSITION_INDEPENDENT_CODE=ON
  cmake --build <src>/build -j4 && cmake --install <src>/build
  ```
  Himalaya also needs a Fortran compiler; add `-DCMAKE_INSTALL_RPATH=$P/<name>/lib -DCMAKE_INSTALL_LIBDIR=lib -DBUILD_EXAMPLES=OFF -DENABLE_MATHEMATICA=OFF` for it: without the rpath, programs fail on Debian/Ubuntu with "libDSZ.so: cannot open shared object file" (`libHimalaya.so` needs `libDSZ.so`, and the executable's `RUNPATH` doesn't apply to it). With Eigen or Boost outside the system directories add `-DEigen3_DIR=<eigen prefix>/share/eigen3/cmake` and `-DBOOST_ROOT=<boost prefix>`. Then `--with-himalaya-incdir/libdir` and `--with-gm2calc-incdir/libdir`. Conan provides GM2Calc too.
- **HiggsTools** (`https://gitlab.com/higgsbounds/higgstools/-/archive/v<v>/higgstools-v<v>.tar.gz`): CMake project as above; its CMake fetches further dependencies (range-v3, ...) with `git`, so it needs `git` and network access; `--enable-higgstools --with-higgstools-incdir=... --with-higgstools-libdir=...`. The datasets are separate downloads (`https://gitlab.com/higgsbounds/hbdataset/-/archive/v<v>/hbdataset-v<v>.tar.gz`, the same with `hsdataset`; take the newest tags), given at run time with `--higgsbounds-dataset=` and `--higgssignals-dataset=`.
- **Lilith** (https://github.com/sabinekraml/Lilith-2): clone it, `--with-lilith=<dir>`; needs the Python 3 development files and doesn't work with `--enable-static`.

Each enabled piece is needed only by some models and settings; after adding one, rerun `configure` with all earlier options (the first line of `config.status` has them, without quotes) and check its output again.

## 7. Common failures

| Symptom | Cause and fix |
|---|---|
| configure: `Mathematica kernel math was not found` | kernel not in `PATH`: `--with-math-cmd=<full path>`; or `--disable-meta` for pre-generated code |
| "Invalid password", "No valid password found", SARAH not loading, "Please press Enter to quit" | no free kernel licence (another kernel runs) or the Wolfram Engine isn't activated (`wolframscript`) |
| `install-sarah`: "not in gzip format", or a tarball of a few kB that is HTML | hepforge's bot check: download in a browser, then `./install-sarah --tarball=<file>`, or install by hand (step 4) |
| `SARAH is not installed correctly` | `Needs["SARAH`"]` fails: `./install-sarah` (with `--flavour=WolframEngine` for the Wolfram Engine); check `init.m` in the kernel's `$UserBaseDirectory/Kernel/` |
| configure: compiler too old, or `<concepts>`/`<span>` missing | g++ < 10 or clang with an old libstdc++: install g++ >= 10 and `--with-cxx=g++-10` |
| tests compile but don't link, or configure: `libboost_unit_test_framework ... not found` | `--with-boost-libdir=<dir>`; on Debian/Ubuntu install `libboost-test-dev`, and for releases up to 2.9.x `lsb-release` + `dpkg-dev` so that configure searches `/usr/lib/<arch>-linux-gnu` |
| configure: `module directory "./test" does not exist` | release tarball: drop `--with-optional-modules=test`, or use a git clone |
| link errors `relocation ... recompile with -fPIC` | a static library (COLLIER, LoopTools, TSIL) built without `-fPIC`: rebuild it with it |
| `undefined reference` to Fortran symbols (`_gfortran_*`) | Fortran runtime not linked: check `FLIBS` in `make showbuild`, set `--with-fc=` to the compiler the library was built with |
| TSIL: `initialize.c: error: assignment to 'int (*)(void)' from incompatible pointer type` | GCC >= 15 compiles C23 by default: build TSIL with `TSIL_OPT="... -std=gnu17"` |
| compiler killed (`signal 9`, `internal compiler error: Killed`) | out of memory: lower `-j` |
| `latest_versions.sh`: "can't reach https://api.github.com", e.g. curl error 77 "error adding trust anchors" (fresh Fedora 45 image) | no network or proxy, or curl can't read the CA certificates; the script uses `wget` when curl fails, so install `wget` |
| configure: "ok (version 3.5.0)" for Eigen 5 | releases up to 2.9.0 misread the Eigen 5 version; harmless |
| configure: "multi-threading is disabled" with COLLIER or LoopTools | expected: they aren't thread-safe, so FlexibleSUSY runs without threads (slower, same results) |
| no `DECAY` blocks, "Decay module requires a dedicated loop library" | releases up to 2.9.0 calculate decays only with COLLIER or LoopTools: configure with one and set `FlexibleSUSY[31]` to 1 or 2 |
| macOS: tests can't find Boost libraries from Conan | `DYLD_LIBRARY_PATH` is dropped for system programs: build with `make CXX="clang++ -Wl,-rpath,<boost libdir>"` (`README.rst`) |
| NPointFunctions observables missing after code generation | FeynArts/FormCalc disabled at configure (see step 5): rerun configure with a free kernel, then regenerate |

## 8. Finish

Run the environment check once more and give the user:

- the version of each installed piece, and whether it is the newest release (from `latest_versions.sh`);

- what was installed and where (prefix, configure line: the first line of `config.status`);
- the first model's result (output file, key values);
- what is still missing for features they mentioned, and how to add it later;
- for Claude Code users: the `create-model` skill creates a new model, `cross-check` compares results with other codes.
