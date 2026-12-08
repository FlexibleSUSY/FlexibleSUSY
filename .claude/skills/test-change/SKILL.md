---
name: test-change
description: Test a change of FlexibleSUSY (meta code, templates, src/, configure or build scripts) against the code before it - choose the models, generate and build both versions, compare the generated code and the SLHA outputs, time them, and list what was and wasn't tested. Use before committing or opening a PR for a change whose effect on generated code, results or speed must be checked, e.g. refactorings and optimizations that should give the same results.
---

# Testing a change against the previous version

The question is usually "does the change do what it should, and nothing else?": the same
generated code, or the same results within a tolerance, or a known difference, and how much
faster or slower. Answer it by building the old and the new version from the same inputs and
comparing them. The steps refer to the root `CLAUDE.md` for details.

## 1. Choose the models

- Use the table "Choosing models to test a change" in the root `CLAUDE.md`: a small set that
  covers the features the change can touch (SM-like, 2HDM, SUSY with flavour violation, CPV,
  Z', ...). Never all models: the large ones take hours to generate.
- Find the shipped models that use the changed feature: `grep -l <option or function>
  model_files/*/FlexibleSUSY.m.in`, and the tests that use it: `grep -rl <name> test/`.
- Switch off what the change can't affect, in both trees alike, by appending to
  `models/<M>/FlexibleSUSY.m` after `./createmodel`:
  `FSCalculateDecays = False;` and `FSUnitarityConstraints = False;` (decays dominate the
  generation and compile time). Keep them on if the change can touch them.

## 2. Two trees from the same base

- Make a worktree of the base version (`git worktree add --detach <dir> <base>`, e.g.
  `origin/development`) next to the one with the change, with the same models, the same
  reduced model files and the same `configure` line. Put build trees outside `/tmp` if it is
  small or in RAM.
- Generate code in both (`./configure ... --disable-compile` and `make`, or `make` with
  compilation). Models sharing a SARAH model must be generated one after another (`make -j1`);
  at most as many code generations as the licence allows Mathematica kernels can run at once.
  Check `free -g` before large generations or compilations.
- If only C++ in `src/` changed, the generated code is the same: generate once and compile
  both trees, or build `--disable-meta` from the same generated code.

## 3. Compare the generated code

```sh
utils/compare_generated.py <tree A> <tree B> <model>...
```

It ignores the time stamps and the random numbers in generated names. Exit status 0: identical.
A change that should not alter the generated code (refactoring of the meta code, build
scripts) must give 0. Otherwise, check that each listed difference is intended.

## 4. Compare the results

- Run both executables on the same inputs: the model's `LesHouches.in.<M>` and a few variations
  (scan a parameter or two with a shell loop and `awk`, as the shipped input sets the scale of
  everything). Include points that exercise the change (e.g. decays on with loop library 1 or
  2, `FlexibleSUSY[31]`, since the shipped inputs use 0, which skips the decays).
- Compare the outputs with `utils/numdiff.sh -r 1e-12 a.spc b.spc`. Results needn't be bitwise
  identical after an optimization: differences in the last digits (rounding, order of
  evaluation) are fine; larger ones need an explanation. Blocks with the program version or
  timing (`SPINFO`) differ in text only.
- Check that no point fails in one version but not in the other (problems and warnings in
  `SPINFO`, exit status).
- Run the existing tests that cover the changed code (`make test/test_<name>.x` and run it,
  `make test/test_<name>.m.xml` for Mathematica tests), and add a test for a fix.

## 5. Time it (for optimizations)

- `hyperfine -N -w 2 '<old.x> --slha-input-file=in' '<new.x> --slha-input-file=in'` for the run
  time. Differences of a few percent are within the noise of the wall time; then count
  instructions: `perf stat -x, -e instructions:u <exe> ...` over several points.
- For code generation, compare the times in the logs of the two generations; for compile time,
  `time make` of the affected files.

## 6. Report

In the commit message or the PR, list:
- the models and inputs tested, what was compared (generated code, SLHA outputs and the
  tolerance, tests run) and the result;
- the timing, if relevant;
- what was not tested (models, features, platforms, loop libraries), so that the reviewer
  knows the gaps.

Then remove the base worktree (`git worktree remove`).
