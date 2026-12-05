Creating a model with Claude Code
=================================

FlexibleSUSY ships a skill for `Claude Code
<https://docs.claude.com/en/docs/claude-code/overview>`_, Anthropic's
command-line coding assistant, that helps to create a new model:

* the SARAH model files (``sarah/<SARAHModel>/``)
* the FlexibleSUSY model file and an SLHA input
  (``model_files/<Model>/``)

It then helps to generate, build and run the spectrum generator, and
to validate the result.  The skill is in
``.claude/skills/create-model/`` and is available in every
FlexibleSUSY checkout.  The repository's ``CLAUDE.md``, which Claude
Code also reads, adds general knowledge about FlexibleSUSY, SARAH and
their pitfalls.

.. contents::
   :local:

Requirements
------------

* **Claude Code**, installed and logged in (see its documentation).
* **A working FlexibleSUSY setup**: Mathematica or the Wolfram Engine,
  SARAH, and a C++ compiler, as for any model (see ``README.rst``).
  For decays, Collier or LoopTools.
* **A FlexibleSUSY checkout.** The skill is used from its root
  directory.  It isn't part of the packages exported with ``make
  install-src``.

Claude Code sends the content of your session to Anthropic's model,
including your model description and the files it reads.  Keep this in
mind for unpublished work.

Usage
-----

Start Claude Code in the root of the FlexibleSUSY checkout and describe
the model:

.. code-block:: shell

   cd FlexibleSUSY
   claude

Then, for example::

   Create a FlexibleSUSY model for the SM extended by a real scalar
   singlet S with a Z2 symmetry S -> -S, potential
   V = mu_H^2 |H|^2 + mu_S^2 S^2/2 + lambda_H |H|^4 + lambda_HS |H|^2 S^2
       + lambda_S S^4/4,
   all parameters given at a scale Qin.  I want the Higgs masses and the
   decays of the scalars.

Claude Code loads the skill when the request matches.  To load it
explicitly, type ``/create-model``, followed by the description.  You
can also point it to a paper ("as in section 2 of arXiv:XXXX.XXXXX")
or to an existing SARAH model to be extended.

What happens
------------

The skill guides Claude through these steps, and you take part in each
of them:

1. **Gathering the physics.** Claude asks for what's missing:
   gauge group, fields and charges, Lagrangian or superpotential,
   symmetry breaking and mixings, the scale of the inputs, and what you
   want to calculate.  It also proposes the closest existing model to
   start from.

2. **SARAH model.** Claude writes ``sarah/<SARAHModel>/``.  It then
   checks it with SARAH in a scratch directory, without touching
   ``Output/``, using the helper script described below: anomalies,
   tadpole equations, tree-level mass matrices, massless states,
   Goldstone bosons and vertices.

3. **FlexibleSUSY model file and SLHA input.** Claude writes
   ``model_files/<Model>/FlexibleSUSY.m.in`` and
   ``LesHouches.in.<Model>``.  It explains each choice: input
   parameters, EWSB output parameters, boundary conditions, decays and
   observables.  See `model_file.rst <model_file.rst>`_ for the variables.

4. **Code generation, build and run.** Claude runs ``createmodel``,
   ``configure`` and ``make``, then the spectrum generator, and reads
   the problems and warnings in the output.  While it iterates, it
   switches off decays and unitarity constraints, which take most of the
   code generation time, and switches them on again at the end.

5. **Validation.** Claude checks limits (decoupling to the SM or the
   parent model) and tree-level relations, and compares with other
   codes where possible.  It reports what was checked and what wasn't.

**You are responsible for the physics.** Confirm the Lagrangian, the
charges and the conventions (normalization of couplings, signs) before
code is generated, and check the results.  Claude can make mistakes like
any author of a model file, and the validation step is there to find
them, not to replace your judgement.

Checking a SARAH model by hand
------------------------------

The helper script of the skill can be used on its own, for any SARAH
model:

.. code-block:: shell

   math -script .claude/skills/create-model/check_sarah_model.m <SARAHModel> [<sub-model>]

It loads the model in a temporary output directory and prints:

* the fields of the EWSB eigenstates and the massless ones
* the SM-like VEV and its definition
* the tree-level tadpole equations and mass matrices
* SARAH's messages while it builds the vertex lists
* the global symmetries

Practical notes
---------------

* **Mathematica licence.** Each code generation, and each run of the
  helper script, needs one Mathematica main kernel.  Common licences
  allow two at a time.  ``make`` runs at most as many code generations
  at once as the licence allows (others wait), but kernels started by
  hand, e.g. the helper script, don't count towards that limit, so
  don't run more at once.
* **Time.** Code generation takes minutes for small models (SM-like,
  2HDM) and up to hours for large SUSY models.  Compilation of the decays
  needs several GB of memory for large models.
* **Recreating a model.** After a change of
  ``model_files/<Model>/FlexibleSUSY.m.in``, run ``./createmodel
  --name=<Model> -f`` and ``./configure`` again.  The generated code in
  ``models/<Model>/`` is overwritten by each code generation, so never
  edit it by hand.
* **Improving the skill.** If you find a pitfall that the skill
  doesn't mention, please report it on GitHub or extend
  ``.claude/skills/create-model/SKILL.md``.

See also `Working on FlexibleSUSY with Claude Code <claude_code.rst>`_ for the
other notes, skills and checks for Claude Code in the repository.
