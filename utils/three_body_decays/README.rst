Generic tree-level 3-body decay amplitudes
------------------------------------------

Derives the spin-summed squared amplitudes of the generic tree-level 1 -> 3
decays used by FlexibleDecay (``src/decays/three_body_decays.hpp``):

- ``ffff.py``: F -> F F F through one scalar or vector propagator,
- ``sffs.py``: S -> S F F through a scalar, vector or fermion propagator,
- ``sffv.py``: S -> F F V (massive V) through a fermion, scalar or vector
  propagator.

``generate_cxx.py <form> <FFFF|SFFS|SFFV> <output>`` writes the C++
coefficients (``src/decays/three_body_decays_<class>.cpp``)::

  for c in FFFF SFFS SFFV; do
     python3 generate_cxx.py <form> $c ../../src/decays/three_body_decays_$c.cpp
  done

``check_numeric.py``, ``check_numeric_sffs.py`` and ``check_numeric_sffv.py``
compare the FORM results with explicit Dirac spinors (and polarization
vectors); ``print_reference*.py`` print the reference values of
``test/test_three_body_decays.cpp``.

Conventions (canonical diagram forms, signs, couplings, propagators) are
described at the top of ``ffff.py``.  For two diagram kinds D, E (pairing 1, 2
or 3, scalar or vector) the FORM program from ``ffff.form_program(D, E)``
gives sum_spins M_D M_E^* without the propagator denominators, as a
polynomial in the couplings, the masses m0..m3 and s12, s13, s23.

Requirements: Python 3 with numpy, and FORM (e.g. the one shipped with
FormCalc, ``FormCalc-9.10/Linux-x86-64/form``).

Check::

  python3 check_numeric.py <path to form>

compares all 36 ordered pairs of diagram kinds with an explicit calculation
with Dirac spinors (v = C ubar^T) at a random phase-space point, and checks
the reversal identity and completeness relations used to write the diagrams
in canonical form.

Cross-check with FeynArts/FormCalc
----------------------------------

``feynarts/`` checks the physics conventions (Denner signs of the
pairings, Majorana fermions, the mapping of Lagrangian couplings to the
canonical couplings) independently.  ``Toy3Body.mod`` is a FeynArts model
with two Majorana fermions X0, X1, a Dirac fermion f, a real scalar, a
charged scalar and a massive vector, with complex couplings, so that
X0 -> X1 f fbar has diagrams in all three pairings.  The canonical couplings
of its four diagrams are derived by hand in the docstring of
``check_feynarts.py``.  Steps (one Wolfram kernel each)::

  export PATH=<FormCalc dir>/Linux-x86-64:$PATH
  MathKernel -noprompt -run 'faDir = "<FeynArts dir>"; fcDir = "<FormCalc dir>";
      outFile = "<work dir>/sq.m"; Get["feynarts/squared_me.m"]; Quit[]'
  python3 feynarts/check_feynarts.py <form> <work dir>/sq.m <work dir> [unitary|feynman]

The second step evaluates the FormCalc result at 8 random points (some with
diagrams switched off) and compares it with ffff.py.  In the gauge
``feynman`` (GaugeXi = 1, kappa = 0; the toy model has no Goldstone boson,
so this only tests the -g part of the propagator) and ``unitary``
(GaugeXi = 10^30 at 50 digits) all points agree to 1e-12 (FeynArts 3.12,
FormCalc 9.10, 2026-11-30).

Order of the fermions in SARAH vertices
---------------------------------------

The meta code maps CXXDiagrams vertices onto the canonical couplings, which
needs the meaning of the fermion order in ``Cp[F1, F2, X]`` (and
``Vertex<F1, F2, X>``): the first fermion is the barred field of the
bilinear, ``F1bar G F2``, also for Majorana fermions; swapping the fermions
gives the reversed chain, scalar couplings unchanged, vector couplings
(L, R) -> (-R, -L) (SARAH's ``Vertex`` and ``Vertices`SortCp`` both do this).
``sarah_fermion_order.m`` checks this in the MSSM at random parameter values
(2026-11-30, SARAH 4.15.5): Cp[Chi2, Chi1, VZ] is the reversal of
Cp[Chi1, Chi2, VZ]; Vertex[{Cha, Chi, conj[VWm]}] is the reversal of
Vertex[{Chi, Cha, conj[VWm]}]; Vertex[{bar[Cha], Chi, VWm}] is the hermitian
conjugate of Vertex[{Chi, Cha, conj[VWm]}] only if the first fermion is the
barred one.  (The scalar hermiticity lines need the real mixing matrices ZP,
ZH, ZA to be real in the random values; not yet rerun.)
