Working on FlexibleSUSY with Claude Code
========================================

The repository contains notes, skills and checks for `Claude Code`__,
Anthropic's coding assistant, so that it follows FlexibleSUSY's
conventions when it changes the code.  None of them is needed to build
or use FlexibleSUSY, and the check scripts can also be run by hand.

__ https://docs.claude.com/en/docs/claude-code/overview

Notes (``CLAUDE.md``)
---------------------

Claude Code reads ``CLAUDE.md`` in the root of the checkout at the start
of each session: the layout of the repository, how to build, generate
and test models, conventions and common pitfalls.  More specific notes
are in ``CLAUDE.md`` files in subdirectories, which Claude Code reads
when it works there:

========================  ==================================================
File                      Topics
========================  ==================================================
``meta/CLAUDE.md``        Mathematica style and checks, SARAH and
                          Mathematica pitfalls, NPointFunctions, unitarity
``src/decays/CLAUDE.md``  FlexibleDecay
``templates/CLAUDE.md``   pole masses, tadpoles and EWSB, SLHA conversion,
                          CKM matrix, RG running, signs of couplings
``config/CLAUDE.md``      build system
========================  ==================================================

When you learn something about FlexibleSUSY that would help in a later
session, add it to the matching file.  Settings of your own machine
(paths, licences, number of cores) belong in your personal
``~/.claude/CLAUDE.md`` instead.

Skills
------

Skills are instructions for a particular task, which Claude Code loads
when a request matches them (or when invoked as ``/<name>``):

``install``
   Install FlexibleSUSY and the packages it needs for the models and
   features you choose (Mathematica kernel and SARAH, loop libraries,
   FeynArts/FormCalc, TSIL, Himalaya, GM2Calc, HiggsTools, Lilith),
   then configure, build and run a first model.  It starts with
   ``.claude/skills/install/check_env.sh``, which reports what is
   installed, and installs the newest releases of the dependencies,
   which ``.claude/skills/install/latest_versions.sh`` looks up.  Both
   scripts only read and can also be run by hand.  It asks before any command
   that changes the system (package managers, ``sudo``).

``create-model``
   Create a new model from a physics description, see
   `Creating a model with Claude Code <create_model_with_claude.rst>`_.

``cross-check``
   Compare FlexibleSUSY's results with SARAH, SARAH's SPheno,
   CalcHEP/micrOMEGAs, NMSSMCALC or flavio, and explain the differences.

``test-change``
   Test a change of FlexibleSUSY (meta code, templates, ``src/``,
   ``configure`` or build scripts) against the code before it: choose
   the models that cover what the change touches, generate and build
   both versions, compare the generated code
   (``utils/compare_generated.py``) and the SLHA outputs, time them,
   and list what was and wasn't tested.

Checks
------

``.claude/settings.json`` registers a hook,
``.claude/hooks/clang-format.sh``, which formats the changed lines of
each C++ file with the repository's ``.clang-format`` after Claude Code
edits it (whole files for new ones).  It skips the templates and the
generated model code, and needs ``jq`` and ``clang-format``; without
them it does nothing.

Two scripts check only the lines changed relative to a base commit (by
default the merge base with ``origin/development``, including
uncommitted changes), since the existing code has many findings:

``utils/tidy-check.sh [-j N] [<base>]``
   Runs ``clang-tidy`` with the repository's ``.clang-tidy`` on the
   changed C++ lines.  Needs ``clang-tidy``, ``clang-tidy-diff`` (set
   ``CLANG_TIDY_DIFF`` if it has another name) and a configured
   checkout for the include paths.

``utils/wl-check.sh [-a] [-c <confidence>] [<base>] [-- <file>...]``
   Runs CodeInspector on the changed Wolfram Language files and reports
   errors with a confidence of at least 0.9 on the changed lines, and
   syntax errors anywhere in them.  It also reports names written as
   ``SARAH`x`` for symbols that SARAH defines as ``Susyno`LieGroups`x``
   (e.g. ``SARAH`conj``): such a name creates a new symbol that shadows
   SARAH's.  It starts one kernel
   (``WL_CHECK_KERNEL``, default ``wolfram``, else ``math``) for a few
   seconds and doesn't start if ``WL_CHECK_MAX_KERNELS`` (default 2)
   main kernels already run, since common licences allow only two
   (``utils/count-main-kernels.sh`` counts them, without the parallel
   subkernels).

``utils/wl-leaks.sh [-a] [<base>] [-- <file>...]``
   Reports variables that functions in the changed Wolfram Language
   files assign without localizing them (e.g. a ``For`` loop counter
   missing from the ``Module`` list), and functions defined globally
   inside other functions, on the changed lines.  Such symbols are
   shared by the whole package, so nested calls can overwrite each
   other's values.  Package state and variables localized by ``Block``
   in a caller are reported too, so check each finding.  It uses a
   kernel like ``wl-check.sh``, with the same variables.

The notes ask Claude Code to run them before committing.

Permissions
-----------

``.claude/settings.json`` also lets Claude Code run a few harmless
commands without asking: read-only ``git`` commands (``status``,
``diff``, ``log``, ``show``), the three check scripts, building a test
(``make test/...``), ``./createmodel --name=...``, and the two
read-only scripts of the ``install`` skill: ``check_env.sh`` (only
without options, with ``--no-math`` or with ``--math-cmd=math`` or
``--math-cmd=wolfram``, as ``--math-cmd=`` runs the program it is given)
and ``latest_versions.sh``.  Everything else still needs your
confirmation.  Personal permissions belong in
``.claude/settings.local.json`` (not tracked) or ``~/.claude/settings.json``.
