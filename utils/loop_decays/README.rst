Introduction
------------
This directory contains the scripts that generate the generic 1-loop
amplitudes of the 2-body decays S -> S S, S -> S V, S -> V V, S -> F F,
F -> F S, F -> F V, V -> S S, V -> V S, V -> V V and V -> F F.  They only have to be run again to add a new
process or to change the generic expressions.

The code uses FeynArts and FormCalc.  It was tested with FormCalc 9.5,
9.6 and 9.10 (with FeynArts 3.12); other versions are refused by
``CheckFormCalcVersion`` in ``meta/OneLoopDecaysUtils.m``.  FormCalc
9.10 gives the generic expressions in a different, but equivalent, form
than 9.6 (e.g. other reductions of the two-point functions), so a
regeneration changes the text of the generated files.  The S -> X X
functions generated with 9.10 agree with those of 9.6 numerically to
1e-13.

Processes with external fermions are calculated with SM classes on the
external lines (e.g. ``{F[4]} -> {F[3], V[3]}``), to get on-shell
spinors, whose masses and couplings are then replaced by generic ones.
For decaying fermions the chain is written as ``ubar(k2) ... u(k1)``
(``FermionOrder -> {2, 1}``).

The decays of vectors into bosons (V -> S S, V S, V V) share
``meta/CalcVectorDecayAmplitudes.m``, which the scripts
``calc_amplitudes_VSS.m``, ``calc_amplitudes_VSV.m`` and
``calc_amplitudes_VVV.m`` load after setting the process.  It writes the
amplitudes in a basis of Lorentz structures: the momentum of the
decaying vector is eliminated (``MomElim -> 1``) and its transversality
is used to write e1.k3 as -e1.k2.  V -> F F is calculated with SM
classes on the external lines (Z -> d dbar), like S -> F F.

The processes with two external vectors (S -> V V, V -> V S, V -> V V)
include the tadpole diagrams (``OneLoopDecayTopologies[True]`` in
``meta/OneLoopDecaysUtils.m``), as topologies T11 - T14 after the ten
topologies without tadpoles, so that the names of the existing diagrams
don't change.  FlexibleDecay uses the tree-level vacuum, where the 1-loop
tadpoles aren't zero; they contribute to the coefficient of g^{mu nu}
through a quartic vertex (e.g. W - gamma - H+ - h) and the mixing of a
scalar with a Goldstone boson on an external line, and without them that
coefficient isn't UV finite and violates the Ward identity of an external
photon (e.g. H+ -> W+ gamma).  The other processes are generated without
tadpoles.  For F -> F V with a massless vector only the dipole form
factors are used, to which tadpoles don't contribute; in the other
loop-induced decays (e.g. S -> S S through a quartic vertex) they could
contribute and are missing.  The topologies are mapped to their names in
``FeynArtsTopologyName`` in ``meta/Decays.m``.

Usage
-----
To regenerate the files, simply type ``make``. The script replaces following files in the FS main directory::

  src/decays/one_loop_decay_diagrams.hpp
  src/decays/one_loop_decay_diagrams.cpp
  meta/generic_loop_decay_diagram_classes.m

To write them elsewhere, e.g. to compare them with the shipped files,
set ``srcOutputDir`` and ``metaOutputDir`` (and ``fsDir``, the
FlexibleSUSY directory) before ``meta/generate_loop_decays.m`` is loaded.

Technical details
-----------------

Makefile expects that FormCalc can loaded via the::

<< FormCalc`

command.
Please make sure to set it's path in ``~/.Mathematica/Kernel/init.m`` or apriopriate if you're on a system other than Linux.
