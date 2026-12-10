# Notes for Claude: the build system

Read together with the root `CLAUDE.md` ("Creating, generating and building a model"). These notes
cover `configure`, `config/Makefile.in` and the `module.mk` files.

- **Progress counter (`[step/total] Building ...`):** `MSG` in `config/Makefile.in` counts
  the steps; the total comes from a dry run (`make -n FS_PROGRESS_COUNT=1 ENABLE_META=no`,
  which doesn't remake dependency files) started when the first counted step runs.
  Rules that can run while make remakes its makefiles (code generation, `config/depgen.x`) use
  `MSG_NO_PROGRESS`, as make restarts and resets the counter afterwards. The test sources created
  by Mathematica (`test/*.meta`) are counted: their `.d` files are written when they're compiled
  (`TEST_META_GEN_DEP`), not remade as makefiles, so nothing needs the sources in that phase, and
  the dry run registers them through `FS_PROGRESS_ENABLE_META`. Every `.d` file needs `depgen.x`, which waits for the code generation of all models
  (#910), so a fresh build prints the code generation first. Don't make sources depend on
  libraries (as `src/module.mk` did with the Fortran wrappers): the `.d` rules would then build
  them while make remakes its makefiles; libraries belong in the prerequisites of link rules.
  The total is only right if `make -n` predicts the real build: a phony prerequisite of a
  file, or a recipe that doesn't update its target (Fortran `.mod` files), makes `make -n`
  count steps that the real build skips. To compare, run
  `make -n FS_PROGRESS_COUNT=1 ENABLE_META=no 'MSG=echo STEP $@'` before `make`.
- **Stale objects in static libraries (older configurations):** until #769, `configure` set
  `MODULE_MAKE_LIB_CMD` to `ar cruU`, which replaces a member only if the object file is newer than
  it, to the second; an object rebuilt within the same second (e.g. after swapping a generated file
  back, with ccache) stayed outdated in the library. Build trees configured before that still use it
  (see `Makefile`); reconfigure them, or delete the library before rebuilding. If results look
  inconsistent, compare the archived object with `ar x` + `md5sum`.
- **Dependency files and missing headers:** `depgen -MI` silently skips headers that don't exist
  yet, so a `.d` file created before the code generation lists no generated headers (nor the `src/`
  headers included through them). Test `.d` files therefore depend on every model's
  `00_DELETE_ME_TO_RERUN_METACODE` and are recreated after each code generation. In older trees
  (or if results look stale: crashes in `free()` in only some tests), delete `test/*.d`.
  After a merge that removes a header, make stops with "No rule to make target 'src/<x>.hpp'"; delete
  the `.d` files that list it (`find . -name '*.d' -exec grep -l '<x>.hpp' {} + | xargs rm`).
