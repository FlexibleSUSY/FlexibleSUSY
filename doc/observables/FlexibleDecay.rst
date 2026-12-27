.. role:: raw-latex(raw)
    :format: latex

.. role:: mathematica(code)
   :language: mathematica

FlexibleDecay
=============

FlexibleDecay [2106.05038] calculates two-body decays of the particles of a
model at leading order. A decay that exists at tree level is calculated at
tree level; for scalars and fermions, a decay without a tree-level amplitude
is calculated at one loop with all particles of the model in the loop (e.g.
:math:`h \to \gamma\gamma, gg, Z\gamma` or
:math:`\tilde\chi^0_2 \to \tilde\chi^0_1 \gamma`, see
`Loop-induced decays`_). Known higher-order SM QED, QCD and electroweak
corrections are added where possible. Decays of vectors are calculated at tree
level only.  Optionally, tree-level
three-body decays of fermions and scalars are calculated, for the final
states in which no intermediate particle can be on shell (see
`Three-body decays`_).

The decays are calculated in a modified :math:`\overline{\text{MS}}` scheme in
which heavy BSM particles decouple: the SM-like couplings are fixed by the SM
:math:`\overline{\text{MS}}` parameters, while the BSM parameters stay
:math:`\overline{\text{MS}}` or :math:`\overline{\text{DR}}`. Each particle's
decays are calculated at the scale of its mass.

Creating a model with decays
++++++++++++++++++++++++++++

Whether decays are created for a model is controlled by the variable

.. code-block:: mathematica

  FSCalculateDecays = True;

in the model's ``FlexibleSUSY.m.in`` file.
By default it is :mathematica:`False`.
The models distributed with FlexibleSUSY that support decays set it explicitly to :mathematica:`True`.

The decaying particles are selected with :mathematica:`FSDecayParticles`.
Its possible values are :mathematica:`Automatic`, :mathematica:`All` or a list of particles of the model.
The default is

.. code-block:: mathematica

  FSDecayParticles = Automatic;

which means the CP-even, CP-odd and charged Higgs bosons and all BSM
particles of the model, except particles that can't decay (massless
particles and multiplets that contain only Goldstone bosons).
For example, in SARAH's THDM-II, :mathematica:`Automatic` is equivalent to

.. code-block:: mathematica

  FSDecayParticles = {hh, Ah, Hpm};

and in SARAH's MSSM to

.. code-block:: mathematica

  FSDecayParticles = {hh, Ah, Hpm, Sd, Su, Se, Sv, Chi, Cha, Glu};

Scalars and fermions decay at tree level or, if a decay doesn't exist at
tree level, at one loop; vector bosons decay only at tree level.
Additional states inside the SM fermion multiplets (e.g. vector-like
quarks mixing with the SM quarks) aren't included, since the SM
fermions themselves aren't.
:mathematica:`All` selects all particles of the model, including the SM ones.
The list can also be given explicitly, e.g. to restrict the decays to the
Higgs bosons and the squarks in SARAH's MSSM:

.. code-block:: mathematica

  FSDecayParticles = {hh, Ah, Hpm, Su, Sd};

A shorter list makes the code generation and compilation faster.

Which decay channels are generated
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For each decaying particle, the code generation considers all 2-body
final states that conserve electric charge, colour and the exact global
symmetries of the model (e.g. R-parity), and leaves out those whose
width vanishes at every order:

- final states with Goldstone bosons or ghosts, and decays into the
  decaying particle itself;
- a scalar into another scalar and a massless vector (photon or gluon),
  e.g. :math:`H \to h \gamma`, which is forbidden by gauge invariance
  and angular momentum (the decay into a massive vector, such as
  :math:`H \to A Z`, is kept);
- a scalar into a massless fermion and antifermion that exist in one
  chirality only, e.g. :math:`h \to \nu \bar\nu` in the SM: their
  helicities add up to :math:`\pm 1`, which a spin-0 particle can't
  provide;
- in models with separate CP-even and CP-odd scalars, scalar decays that
  violate CP, such as :math:`h \to h A`, :math:`A \to A A` or
  :math:`h \to h Z`, unless the model has a tree-level vertex for them.

During the code generation, each remaining channel prints a status:
``Done.``, ``No diagrams.`` if the model has no tree-level or 1-loop
diagram for it (e.g. :math:`h \to \nu \nu` without lepton-number
violation), or ``Left out.`` for loop-induced decays into two different
colour octets, which aren't supported yet.  A channel with ``No
diagrams.`` doesn't appear in the ``DECAY`` blocks.

Three-body decays
~~~~~~~~~~~~~~~~~

Tree-level three-body decays are enabled by default.  They are switched off in
the model file with

.. code-block:: mathematica

  FSEnableThreeBodyDecays = False;

(default :mathematica:`True`).  With :mathematica:`True` they are created
for all fermions and scalars in :mathematica:`FSDecayParticles`.  They can
also be enabled for some particles only, e.g.

.. code-block:: mathematica

  FSEnableThreeBodyDecays = {Chi, Cha, Glu};

where each particle must be a fermion or scalar in
:mathematica:`FSDecayParticles` (others are removed with a warning).  This
makes the code generation and compilation faster.  Three-body decays are
only created for particles whose two-body decays are calculated, because
they use the two-body widths (of the decaying particle and of the
propagators): particles without physical decays (massless, ghosts or
Goldstone bosons only) are removed with a warning, and with
:mathematica:`FSCalculateDecays = False` the setting is ignored (with a
warning for a list of particles).  The three-body decays
are created in three classes of final states, with all tree-level diagrams
with one propagator and their interference:

* fermions into three fermions, :math:`F \to F f f'` (e.g.
  :math:`\tilde\chi^0_2 \to \tilde\chi^0_1 f\bar f`,
  :math:`\tilde\chi^\pm_1 \to \tilde\chi^0_1 f\bar f'`,
  :math:`\tilde g \to \tilde\chi q\bar q'`), through scalars and massive vectors;
* scalars into a scalar and two fermions, :math:`S \to S' f\bar f'` (e.g.
  :math:`\tilde t \to b\,\tilde\nu\,\ell^+`, :math:`H \to A f\bar f`), through
  scalars, massive vectors and fermions;
* scalars into two fermions and a massive vector, :math:`S \to f\bar f' V` (e.g.
  :math:`\tilde t \to b W^+ \tilde\chi^0_1`, :math:`H^+ \to b\bar b W^+`), through
  fermions, scalars and massive vectors.

Massive vectors propagate in unitary gauge; Goldstone bosons, ghosts and
massless vectors are not used as propagators, and photons and gluons are not
used as final-state vectors.  The squared amplitudes are generic expressions
(``utils/three_body_decays/``); the widths are integrated numerically over
the Dalitz plot.  The final-state particles have their pole masses (a
final-state Z boson its input pole mass, as in the two-body decays), the
couplings are those of the two-body decays.  The pole masses, also of the
SM-like particles (top and bottom quarks, W boson) in the final state and
in the propagators, are those calculated in the model, not the measured
ones: the W mass is a prediction of the model, and the quarks can mix with
further quarks in models with an extended quark sector.  So the
thresholds of channels with a top quark or a W boson, and the positions of
their resonances, depend on the precision of the pole masses, set by the
pole mass loop order (``FlexibleSUSY[4]``) and the QCD corrections to the
top pole mass (``FlexibleSUSY[13]``); with ``FlexibleSUSY[4] = 0`` they
are tree-level masses at the scale of the pole masses.  They are written to the
``DECAY`` blocks with three daughters, next to the two-body decays, and
count in the total widths and branching ratios.  They make the calculation
of the decays slower: in the MSSM with three-body decays of all sfermions,
neutralinos, charginos, the gluino and the Higgs bosons, the spectrum and
decays of a point with a compressed electroweakino spectrum took 0.15 s
instead of 0.06 s (one thread).  The widths are integrated to a relative
precision of :math:`10^{-4}`, or to :math:`10^{-6}` of the two-body width
of the decaying particle, whichever is larger: channels with branching
ratios below about :math:`10^{-6}`, which took most of the run time, have
only this absolute precision.  The constant ``three_body_negligible_width``
in the generated ``<model>_decays.hpp`` sets this fraction (0: relative
precision only).  For particles without open two-body decays, the fraction
is taken of a rough estimate of the sum of their three-body widths (one
Gauss-Kronrod rule per integration); otherwise channels that vanish up to
rounding, such as flavour-violating ones in a model without flavour mixing,
would be integrated to the iteration limit (seconds each).

A three-body final state is calculated if none of its propagators can be on
shell, i.e. if for no propagator both the two-body decay into it and its decay
into the two other final-state particles are open, independently of the other
decays of the particle.  If a propagator can be on shell, the final state is
the two-body decay followed by the decay of that particle, in the
narrow-width approximation, and is left out: the contributions of its other,
off-shell diagrams and their interference with the resonant one are then
missing.  This matters when the on-shell channel is suppressed: e.g. for a
bino-like :math:`\tilde\chi^0_1` and a wino-like :math:`\tilde\chi^0_2`
about 100 GeV apart with a heavy higgsino (:math:`\mu = 3` TeV), the
:math:`\tilde\chi^0_2\tilde\chi^0_1 Z` coupling is small, and with
:math:`m_{\tilde e_L} = 240` (600) GeV
:math:`\tilde\chi^0_2 \to \tilde\chi^0_1 e^+e^-` through selectrons is
1800 (16) times what the :math:`Z` chain gives, so the width of
:math:`\tilde\chi^0_2` is underestimated accordingly.  Final states with
:math:`m_0 - m_1 - m_2 - m_3 < 10^{-6} m_0` are treated as closed.  The three-body decays are calculated after the two-body
decays of all particles.  The propagators have the total two-body widths of
the decay table, or for the Z boson, W boson and top quark, which aren't in
it, their SM widths.  As in CalcHEP, a width is used only near the pole:
a propagator has its width if its :math:`q^2` comes within
:math:`\sqrt{2.7^2 + 1}\, M\Gamma` of the pole in the Dalitz region, and
zero width otherwise.  Far from the pole a fixed width is not a better
approximation than none (the imaginary part of the self-energy depends on
:math:`q^2`) and breaks gauge invariance.  CalcHEP fades the width out
between :math:`2.7\, M\Gamma` and :math:`\sqrt{2.7^2 + 1}\, M\Gamma` at
each phase-space point; FlexibleDecay decides for the whole diagram,
because an integrand with kinks converges much more slowly, so the two
differ only for a diagram that is partly near its pole.  SPheno
uses no widths in these propagators, and for a final state with an on-shell
propagator it drops only the terms with that propagator (its square and its
interference with the other diagrams) and keeps the other diagrams; the
constant
``use_propagator_widths`` in the generated ``<model>_decays.hpp``
switches them off for such comparisons.  Where all two-body decays of a
particle are closed, this is the same as in CalcHEP/micrOMEGAs, and in the
MSSM the three-body widths agree with CalcHEP at the same parameters to
:math:`2\cdot 10^{-4}`.
Within a few widths below a pole the treatment of the width matters at the
percent level: in the MSSM, :math:`\tilde\chi^+_1 \to \tilde\chi^0_1 f\bar f'`
with a mass difference 0.03--2.7 GeV below :math:`M_W` is 0.8--1.4 % smaller
than in CalcHEP, and :math:`\tilde\chi^0_2 \to \tilde\chi^0_1 f\bar f` 2.4 GeV
below :math:`M_Z` 2--3 % smaller, because FlexibleDecay keeps the width in
the whole diagram, where CalcHEP drops it away from the pole.  A
:math:`q^2`-dependent width (:math:`M\Gamma \to q^2\Gamma/M`) would lie
about half way between the two, so this is the uncertainty of the width
prescription.  Without propagator widths the same channels are up to 70 %
larger (0.03 GeV below :math:`M_W`).

The decays of the Higgs boson into a :math:`W` or :math:`Z` boson and two SM
fermions are not three-body decays: they are part of :math:`h \to Z Z` and
:math:`h \to W W`, which include the off-shell vector bosons with their SM
decays (``FlexibleDecay[4]``), as the LHC Higgs Cross Section Working Group and
the experiments define them; the effective couplings passed to HiggsTools and
Lilith don't change.  With a BSM fermion, e.g.
:math:`h \to Z \tilde\chi^0_1 \tilde\chi^0_1` through an off-shell :math:`Z`,
they are three-body decays.  BSM generations of a field with SM ones (e.g.
heavy neutrinos) count as BSM particles.  With :math:`Z \to \nu\bar\nu`,
:math:`h \to Z\,\mathrm{LSP}\,\mathrm{LSP}` is invisible: its width times
BR(:math:`Z \to \nu\bar\nu`) = 0.2 is added to the invisible width of the
Higgs boson passed to HiggsTools and Lilith.

Known limitations: the width of a final state changes discontinuously at
the threshold where a propagator can go on shell, from the three-body width
below it to the two-body width times the branching ratio above it, which
vanishes at the threshold; the narrow-width result reaches the full width
only a few GeV above the threshold (set by the kinematics, not by the width
of the propagator); off-shell diagrams of final states with an on-shell
propagator are missing (see above); for small mass differences
(:math:`\lesssim 1` GeV) the decays into quarks should be replaced by
hadronic final states
(e.g. :math:`\tilde\chi^\pm \to \tilde\chi^0\pi^\pm`).

Loop-induced decays
+++++++++++++++++++

A decay of a scalar or a fermion without a tree-level amplitude is
calculated at one loop. The amplitude is built from generic one-loop
diagrams (generated with FeynArts and FormCalc, see ``utils/loop_decays``)
for :math:`S \to SS, SV, VV, F\bar{F}` and :math:`F \to FS, FV`, summed
over all particles of the model in the loop. Examples:

* in the MSSM: :math:`h \to \gamma\gamma, gg, Z\gamma`, the radiative decays
  :math:`\tilde\chi^0_j \to \tilde\chi^0_i \gamma` and
  :math:`\tilde\chi^\pm_2 \to \tilde\chi^\pm_1 \gamma`, and
  :math:`\tilde g \to \tilde\chi^0_i g` (or
  :math:`\tilde\chi^0_i \to \tilde g g`);
* in the MRSSM also the decays of the Dirac gluino into a neutralino and a
  sgluon.

A decay of a fermion into a fermion of the same field and a photon or gluon
(e.g. :math:`\tilde\chi^\pm_2 \to \tilde\chi^\pm_1 \gamma`) is always
calculated at one loop: the couplings of a massless gauge boson are diagonal
in the mass eigenstates, so the tree-level vertex of the field doesn't
contribute for different states.

For decays into a massless vector only the gauge-invariant part of the
amplitude enters the width: ``form_factor_21`` for :math:`S \to VV` and the
dipole form factors for :math:`F \to F'V`, where the amplitude
:math:`\bar u(p') [\gamma^\mu (g_L P_L + g_R P_R) + p^\mu (p_L P_L + p_R P_R)] u(p) \epsilon^*_\mu`
gives

.. math::

   \frac{1}{2} \sum |\mathcal{M}|^2 = \frac{1}{4} (m^2 - m'^2)^2
   \left(|p_L|^2 + |p_R|^2\right).

The Ward identity, which fixes :math:`g_{L,R}` in terms of :math:`p_{L,R}`,
is checked in the tests ``test_MSSM_FlexibleDecay_ward`` and
``test_MSSMCPV_rephasing_observables``.

The particles in the loops have the running masses of the model at the scale
of the decaying particle. Codes that use pole masses in the loops (e.g.
SARAH's SPheno for loop-induced decays) can differ by higher-order effects,
which are large where the top-quark mass enters through Yukawa couplings: in
:math:`\tilde\chi^0_j \to \tilde\chi^0_i \gamma` and
:math:`\tilde g \to \tilde\chi^0_i g` with higgsino-like neutralinos up to
a factor 3 in the width.

Configuration
+++++++++++++

FlexibleDecay **requires** FlexibleSUSY to be configured with a dedicated loop library (currently COLLIER or LoopTools).
See `here`__ for instructions.
Without one, the decays are switched off when the code is generated.

__ https://github.com/FlexibleSUSY/FlexibleSUSY/tree/development#support-for-alternative-loop-libraries

Higgs-physics constraints from HiggsTools (HiggsBounds and HiggsSignals) and from Lilith are optional.
They need FlexibleSUSY to be configured with them, see
`HiggsTools support`__ and `Lilith support`_ in the README.

__ https://github.com/FlexibleSUSY/FlexibleSUSY/tree/development#higgstools-support
.. _Lilith support: https://github.com/FlexibleSUSY/FlexibleSUSY/tree/development#lilith-support

Runtime options
+++++++++++++++

SLHA input
~~~~~~~~~~

The runtime options are set in the ``FlexibleDecay`` block of the SLHA_ input file

.. _SLHA: https://inspirehep.net/record/632863

.. code-block::

  Block FlexibleDecay
     0   1       # calculate decays (0 = no, 1 = yes)
     1   1e-5    # minimum BR to print
     2   41      # include higher order corrections in decays SM|BSM (0 = LO, 1 = NLO, 2 = NNLO, 3 = N^3LO, 4 = N^4LO)
     3   1       # use Thomson alpha(0) instead of alpha(m) in decays to γγ and γZ
     4   2       # off-shell decays into VV pair
     5   1       # print loop-induced Higgs couplings
     6   0       # calculate Higgs effc normalized to SM
     7   0       # call HiggsTools
     8   0       # call Lilith
     9   1       # use pole Higgs mixings in decays
    10   0       # number of threads for three-body decays (0 = automatic)

The entries are:

0. Calculate the decays (0 = no, 1 = yes; default 1).
#. Minimum branching ratio to print (default 1e-5).
   Use 0 to print all channels.
#. Maximum order of the included higher-order corrections, as two digits
   (default 41).
   The tens digit sets the order of the SM corrections (0 to 4: LO, NLO, NNLO,
   N\ :sup:`3`\ LO, N\ :sup:`4`\ LO), the units digit that of the BSM
   corrections (0 or 1).
   For example, 41 means SM corrections up to N\ :sup:`4`\ LO and NLO BSM
   corrections, 10 means NLO SM corrections only, and 0 means leading order.
   Other values (e.g. 141 or 42) are an error.
   Not every process has corrections up to every order.
   The BSM corrections are currently the two-loop QCD corrections to the
   colored scalar loops in :math:`h \to \gamma\gamma`.
#. Use :math:`\alpha` in the Thomson limit instead of the running one in decays
   to :math:`\gamma\gamma` and :math:`\gamma Z` (0 = no, 1 = yes; default 1).
   This minimizes the higher-order corrections.
#. Treatment of Higgs decays into gauge bosons :math:`V = W, Z` (default 2):

   0. no off-shell decays
   1. on-shell decays above the :math:`VV` threshold, single off-shell decays
      above the :math:`VV^*` threshold, double off-shell decays below it
   2. double off-shell decays also between the :math:`VV^*` and :math:`VV`
      thresholds

   To keep the widths continuous, the double off-shell width is also used
   near the :math:`VV` threshold, where the other two are not reliable: up
   to 1.2 GeV (:math:`W`) or 1.4 GeV (:math:`Z`) above it, where it falls
   below the on-shell width, and, with 1, from about 4% below it, where the
   single off-shell width, which diverges at the threshold, becomes larger
   than the double off-shell one.

#. Print the loop-induced Higgs couplings to :math:`gg`, :math:`\gamma\gamma`
   and :math:`Z\gamma` in the block ``EFFHIGGSCOUPLINGS`` (0 = no, 1 = yes;
   default 1). Switched off, with a warning, in models with a CP-violating
   Higgs sector.
#. Calculate the Higgs couplings normalized to those of an SM Higgs boson of the
   same mass, and print them in the blocks ``NORMALIZEDEFFHIGGSCOUPLINGS`` and
   ``IMNORMALIZEDEFFHIGGSCOUPLINGS`` (0 = no, 1 = yes; default 0).
   They are calculated anyway when HiggsTools or Lilith is called.
   Higgs bosons lighter than 1 GeV or heavier than 650 GeV are left out, and so
   are not passed to HiggsTools and Lilith either: below 1 GeV the SM Higgs boson
   of the same mass, which defines the normalization, can't be found reliably,
   and above 650 GeV its quartic coupling :math:`\lambda = m_h^2/(2 v^2)` with
   :math:`v \approx 246` GeV would be larger than about 3.5.
#. Call HiggsTools (0 = no, 1 = yes; default 0).
   The results are printed in the blocks ``HIGGSBOUNDS`` and ``HIGGSSIGNALS``.
   The HiggsBounds and HiggsSignals datasets are given on the command line with
   ``--higgsbounds-dataset=<directory>`` and ``--higgssignals-dataset=<directory>``.
   Decays of a neutral Higgs boson into other neutral Higgs bosons (e.g. H → h h,
   h → a a) or into one of them and a Z boson (e.g. A → Z H) are passed to HiggsTools
   as partial widths, so that the searches for these processes apply.  Decays into
   other BSM particles and three-body decays are passed as undetected, invisible
   decays (into the lightest supersymmetric particle) as invisible.
#. Call Lilith (0 = no, 1 = yes; default 0).
   The Lilith database is given on the command line with ``--lilith-db=<file>``.
   The results are printed in the block ``LILITH``.  CP-even Higgs bosons are passed
   to Lilith in its precision ``BEST-QCD``, CP-odd ones and all neutral Higgs bosons
   of CP-violating models in ``LO``; see `Lilith support`_ in the README.
#. Use the Higgs mixing matrices of the pole masses instead of the tree-level ones
   in the decays (0 = no, 1 = yes; default 1).
   With 1, the mixing matrices that diagonalize the loop-corrected Higgs mass
   matrices replace the tree-level ones in the couplings.
#. Number of threads for the three-body decays (default 0 = automatic).
   The three-body decays of the decaying states are calculated in parallel,
   after the two-body decays (also when FlexibleSUSY is configured without
   multi-threading, as they don't use the loop libraries).  With 0 the
   number of threads is the number of physical cores available to the
   process (on Linux the CPU affinity, which respects e.g. ``taskset`` and
   batch systems, with the hardware threads of a core counted once; elsewhere
   the number of hardware threads) minus the load average of the last
   minute, at least 1 and at most 8, so that parallel runs of a scan don't
   oversubscribe the machine; the load average lags behind by up to a
   minute.  More threads add CPU time without making the decays faster:
   4 threads gave about 90% of the possible gain, 8 about all of it, as the
   rest of the run and the longest single decay remain.  The decaying states
   with the most work (open channels times the squared number of diagrams)
   start first.  A value > 0 is used as given (at most one thread per
   decaying state).  The results don't depend on the number of threads.

Entries 2 to 4 and 9 influence only the calculation of Higgs decays.

The loop library used by the decays is selected by entry 31 of the block
``FlexibleSUSY``.
The loop-induced decays (e.g. :math:`h \to \gamma\gamma`, :math:`h \to g g`,
:math:`h \to Z\gamma`) are only calculated with 1 (COLLIER) or 2 (LoopTools).
With the other loop libraries, or if FlexibleSUSY was configured without
COLLIER and LoopTools, all other decays are calculated, ``DCINFO`` contains a
warning, and the outputs that need the loop-induced decays are skipped: the
``EFFHIGGSCOUPLINGS`` block, the normalized effective couplings
(``FlexibleDecay[6]``), HiggsTools (``FlexibleDecay[7]``) and Lilith
(``FlexibleDecay[8]``).
For example:

.. code-block::

   31    1    # loop library (1 = COLLIER, 2 = LoopTools)

The decays are part of the output of ``run_<M>.x``.  The separate program
``run_decays_<M>.x`` calculates only the decays, for the input parameters in an
SLHA file (an input file or the output of ``run_<M>.x``), and writes the file
with the decays added:

.. code-block:: sh

   models/SM/run_decays_SM.x spectrum.spc spectrum_with_decays.spc

It recalculates the spectrum from the input parameters.  If the chosen loop
library can't calculate the loop-induced decays, it uses COLLIER or LoopTools
if available.

LibraryLink interface
~~~~~~~~~~~~~~~~~~~~~

FlexibleDecay can also be used via the LibraryLink interface (see `here`__).
The options of the ``FlexibleDecay`` block (except entry 0) are passed in
:mathematica:`fdSettings`, for example for the SM:

__ https://github.com/FlexibleSUSY/FlexibleSUSY#mathematica-interface

.. code-block:: mathematica

    Get["models/SM/SM_librarylink.m"];

    (* Create a handle to a model given the input parameters.
       See Options[FSSMOpenHandle] for all default options. *)
    handle = FSSMOpenHandle[
      fsSettings -> { precisionGoal -> 1.*^-4, loopLibrary -> 1 },
      fsModelParameters -> { LambdaIN -> 0.192, Qin -> 1000, QEWSB -> 173.34 },
      fdSettings -> {
        minBRtoPrint -> 1*^-5,              (* FlexibleDecay[1] *)
        maxHigherOrderCorrections -> 41,    (* FlexibleDecay[2] *)
        alphaThomson -> 1,                  (* FlexibleDecay[3] *)
        offShellVV -> 2,                    (* FlexibleDecay[4] *)
        printEffCBlock -> 1,                (* FlexibleDecay[5] *)
        calcNormalizedEffC -> 0,            (* FlexibleDecay[6] *)
        callHiggsTools -> 0,                (* FlexibleDecay[7] *)
        callLilith -> 0,                    (* FlexibleDecay[8] *)
        usePoleHiggsMixings -> 1,           (* FlexibleDecay[9] *)
        threeBodyThreads -> 0               (* FlexibleDecay[10] *)
      }
    ];

The FlexibleDecay settings of a handle are listed by
:mathematica:`FSSMGetFDSettings[handle]`, and can be changed with
:mathematica:`FSSMSet`, for example
:mathematica:`FSSMSet[handle, fdSettings -> { minBRtoPrint -> 1*^-3 }]`.
Settings that are not given keep their values.

After computing the spectrum via

.. code-block:: mathematica

    FSSMCalculateSpectrum[handle];

the decays are computed as

.. code-block:: mathematica

    FSSMCalculateDecays[handle];

If the spectrum has a problem (e.g. a tachyon or no convergence), the
decays aren't calculated: ``FSSMCalculateDecays`` gives an error with the
problems and returns ``$Failed``, unless the output is forced
(``forceOutput -> 1`` in :mathematica:`fsSettings`, i.e.
``FlexibleSUSY[12] = 1``).

The normalized effective couplings and the Higgs-physics constraints are
available as

.. code-block:: mathematica

    FSSMCalculateNormalizedEffectiveCouplings[handle];
    FSSMCallHiggsTools[handle, "/path/to/HSDataSet", "/path/to/HBDataSet"];
    FSSMCallLilith[handle, "/path/to/Lilith/data/latestRun2.list"];

All three need the decays, calculated with COLLIER or LoopTools
(``FlexibleSUSY[31] = 1`` or ``2``) and with the corresponding
FlexibleDecay setting, ``calcNormalizedEffC``, ``callHiggsTools`` or
``callLilith``, set to 1 (with it, the decays collect the effective
couplings and, for HiggsTools and Lilith, the invisible widths):

.. code-block:: mathematica

    FSSMSet[handle, fdSettings -> { callHiggsTools -> 1, callLilith -> 1 }];
    FSSMCalculateDecays[handle];

Otherwise they give an error.  ``FSSMCallHiggsTools`` and
``FSSMCallLilith`` use the normalized effective couplings of the last
``FSSMCalculateDecays``, and calculate them first if
``FSSMCalculateNormalizedEffectiveCouplings`` wasn't called after it.

Example output
++++++++++++++

SLHA
~~~~

.. code-block::

    Block DCINFO
         1   FlexibleSUSY
         2   2.9.0
         5   SM
         9   4.15.5
    DECAY        25     4.02018349E-03   # hh decays
         5.88051533E-01   2          -5         5  # BR(hh -> barFd(3) Fd(3))
         2.04761572E-01   2         -24        24  # BR(hh -> conjVWp VWp)
         8.64417393E-02   2          21        21  # BR(hh -> VG VG)
         6.21570890E-02   2         -15        15  # BR(hh -> barFe(3) Fe(3))
         2.84500847E-02   2          -4         4  # BR(hh -> barFu(2) Fu(2))
         2.59561973E-02   2          23        23  # BR(hh -> VZ VZ)
         2.25131718E-03   2          22        22  # BR(hh -> VP VP)
         1.44643725E-03   2          22        23  # BR(hh -> VP VZ)
         2.63302268E-04   2          -3         3  # BR(hh -> barFd(2) Fd(2))
         2.20016469E-04   2         -13        13  # BR(hh -> barFe(2) Fe(2))
    Block EFFHIGGSCOUPLINGS
           25          21          21     6.70326269E-05   # hh-VG-VG
           25          22          22     3.05976327E-05   # hh-VP-VP
           25          22          23     5.44958649E-05   # hh-VP-VZ

The output conforms to the SLHA standard.  Warnings of the decay
calculation are written to ``DCINFO`` entry 3 and errors to entry 4.
An error that stops the decay calculation leaves the decay table
incomplete: then the ``DECAY`` blocks and the blocks derived from them
(effective couplings, HiggsTools, Lilith) are only written with
``FlexibleSUSY[12] = 1`` (force output), and ``FSSMCalculateDecays``
returns ``$Failed``.
A channel whose partial width isn't finite is set to zero and reported
as an error, but the decays are written as usual.

LibraryLink
~~~~~~~~~~~

The example above gives

.. code-block:: mathematica

    {
      SM -> {
        hh -> {
          25, 0.00399381, {
            {25, {-3,3},   1.05865*10^-6},
            {25, {-4,4},   0.000114401},
            {25, {22,22},  9.05069*10^-6},
            {25, {-13,13}, 8.84506*10^-7},
            {25, {23,23},  0.000104363},
            {25, {-5,5},   0.00233759},
            {25, {-24,24}, 0.000823168},
            {25, {22,23},  5.81436*10^-6},
            {25, {-15,15}, 0.000249883},
            {25, {21,21},  0.000347594}
          }
        }
      }
    }

For each decaying particle the output contains its PDG identifier and its total
width in GeV, followed by the channels with a branching ratio above
``minBRtoPrint``.
The output for every channel, e.g.

.. code-block:: mathematica

    {25, {-15,15}, 0.000249883}

contains the PDG identifiers of the initial and final particles and the partial width in GeV.

Comparison with NMSSMCALC
+++++++++++++++++++++++++

NMSSMCALC_ [1312.4788] calculates the Higgs masses and decays of the
:math:`\mathbb{Z}_3`-invariant NMSSM. Its decay part, BHDECAY, is an
extension of HDECAY [hep-ph/9704448, 1801.09506]; the corrections it includes
are described in section 5 of [1312.4788]. With ``iewh`` in ``bhdecay.in`` it
also includes the NLO SUSY-EW and SUSY-QCD corrections to the two-body
on-shell decays of NMSSMCALCEW [1907.12060, 2012.14889]; the default
``iewh = 0`` switches them off. When comparing NMSSMCALC with FlexibleDecay
for the same parameter point, note the following differences in setup and in
the higher-order corrections. The comparison refers to the code of
NMSSMCALC 3.00 with BHDECAY_rEWN 2.00 and the default settings of both
programs. Where the code and the publications differ, this is noted.

.. _NMSSMCALC: https://www.itp.kit.edu/~maggie/NMSSMCALC/

Setup
~~~~~

* **Parameters:** FlexibleDecay calculates the decays in a modified
  :math:`\overline{\text{MS}}` scheme in which heavy BSM particles decouple:
  the gauge and Yukawa couplings are fixed by the SM :math:`\overline{\text{MS}}`
  parameters at the decay scale, and the remaining BSM parameters are
  :math:`\overline{\text{MS}}` or :math:`\overline{\text{DR}}` [2106.05038].
  NMSSMCALC uses the parameters of its own spectrum calculation (on-shell or
  :math:`\overline{\text{DR}}`, depending on the parameter).
* **Higgs mixing:** with ``FlexibleDecay[9] = 1`` (the default) FlexibleDecay
  replaces the tree-level Higgs mixing matrices by those that diagonalize the
  loop-corrected mass matrices at the pole masses. NMSSMCALC uses the
  loop-corrected mixing matrix of its mass calculation, evaluated at zero
  external momentum so that it is unitary [1312.4788, sec. 3.2], and, for
  ``iewh >= 1``, the finite wave-function normalization factors
  :math:`\mathbf{Z}^H` [0710.5320] of the external Higgs bosons
  [1907.12060].
* **Masses:** both programs use the pole mass of the decaying Higgs boson.

Corrections in FlexibleDecay but not in NMSSMCALC
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* :math:`\phi \to q\bar{q}`: the :math:`\mathcal{O}(\alpha)` QED and the mixed
  :math:`\mathcal{O}(\alpha\alpha_s)` corrections. NMSSMCALC includes QED
  corrections only with ``iewh >= 1`` [1907.12060, sec. 4]; [1312.4788]
  includes no electroweak corrections beyond the SUSY-EW part of
  :math:`\Delta_b`.
* :math:`\phi \to \ell^+\ell^-`: the :math:`\mathcal{O}(\alpha)` QED correction
  (in NMSSMCALC only with ``iewh >= 1``).
* :math:`\phi \to gg`: the NLO and NNLO QCD corrections to the top loop include
  terms of higher order in :math:`\tau = m_\phi^2/(4 m_t^2)` (up to
  :math:`\tau^5` at NLO and :math:`\tau^2` at NNLO for CP-even states); NMSSMCALC
  uses the heavy-top limit.
* :math:`h \to Z\gamma`: the QCD correction to the quark loops (in the
  heavy-quark limit, for :math:`m_h < 0.8\, m_q` and :math:`m_Z < 0.75\, m_h`).
  NMSSMCALC leaves it out as numerically small [1312.4788, sec. 5.1].
* :math:`\phi \to Z\gamma`: all particles of the model run in the loop,
  including charginos, sfermions and (for CP-even states) charged Higgs bosons.
  The NMSSMCALC code (``bhdecay_rEWN.F``, and likewise ``bhdecay.f``) includes
  only the top, bottom and charm quarks and the :math:`\tau` lepton, and, for
  CP-even states, the :math:`W` boson and the charged Higgs boson. This
  differs from [1312.4788, sec. 5.1], which lists sfermion and chargino loops
  for CP-even and chargino loops for CP-odd states. For a singlet-like CP-odd
  state, whose :math:`Z\gamma` width comes mainly from chargino loops, this
  makes a large difference.
* Every loop-induced decay is calculated at one loop with the full particle
  content of the model, including channels that NMSSMCALC doesn't calculate,
  such as :math:`H^\pm \to W^\pm\gamma` and :math:`H^\pm \to W^\pm Z`.

Corrections in NMSSMCALC but not in FlexibleDecay
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* :math:`\phi \to b\bar{b}`: the resummation of the
  :math:`\tan\beta`-enhanced SUSY-QCD and top-induced SUSY-EW corrections
  (:math:`\Delta_b`) in the effective bottom Yukawa couplings
  [hep-ph/9912516, hep-ph/0305101], with the higher-order corrections to them
  [0808.0087, 1001.1935, 1007.0693], plus the remaining
  :math:`\mathcal{O}(\alpha_s)` SUSY-QCD corrections (real NMSSM only)
  [1312.4788, secs. 5.1 and 5.3]. In FlexibleDecay the
  bottom Yukawa coupling is fixed by the SM :math:`\overline{\text{MS}}` bottom
  mass with the tree-level relation, so :math:`\Delta_b` is not included.
* :math:`\phi \to \ell^+\ell^-` and :math:`s\bar{s}`: the corresponding
  resummation (:math:`\Delta_\ell`, from bino and wino loops, and
  :math:`\Delta_s`) in the lepton and strange-quark Yukawa couplings
  [1312.4788, sec. 5.3].
* :math:`\phi \to gg`:

  * the QCD correction factors (derived for the top loop) multiply the whole
    LO amplitude squared, including the bottom, charm and squark loops; in
    FlexibleDecay the corrections are
    added only for the top loop (as :math:`\Gamma^\text{LO}_{\text{top}}
    \delta`), and they are switched off for :math:`\tau > 0.7`
  * an additional QCD correction for squark loops in the heavy-squark limit
    [1312.4788, sec. 5.1]
  * the separation :math:`\phi \to g g^* \to g q\bar{q}` into the
    :math:`q\bar{q}` channels (``NF-GG``)

* :math:`\phi \to Z\gamma`: NMSSMCALC returns zero below the :math:`Z`
  threshold, so this is not a correction but a difference for light states.
* :math:`H^\pm` decays: QCD corrections, e.g. to :math:`H^+ \to t\bar{b}`
  [1312.4788, sec. 5.1].
  FlexibleDecay calculates charged Higgs decays at tree level without
  corrections.
* Decays into squarks: SUSY-QCD corrections (real NMSSM)
  [1312.4788, sec. 5.1]. FlexibleDecay calculates decays
  into BSM particles at tree level.
* Three-body decays below threshold: :math:`\phi \to t t^*`,
  :math:`A_i \to Z^* h_j`, :math:`\phi \to W^{\mp *} H^\pm`,
  :math:`H^+ \to t^* b` and similar (``ON-SHELL = 0``), and off-shell Higgs
  pairs [1312.4788, sec. 5.1]. By default FlexibleDecay includes
  off-shell decays only for :math:`\phi \to VV^*` and :math:`V^*V^*`
  (:math:`V = W, Z`).  With three-body decays of the Higgs bosons enabled,
  the final states of the off-shell top quark, :math:`Z`, :math:`W` and
  Higgs bosons decaying into fermions are calculated (e.g.
  :math:`\phi \to t\bar b W^-`, :math:`A_i \to h_j f\bar f`,
  :math:`H^+ \to b\bar b W^+`, and :math:`\phi \to h_j f\bar f` through
  an off-shell :math:`h_k`), but not final states with two bosons from an
  off-shell particle (e.g. :math:`h_k^* \to W W`).
* With ``iewh = 2``: NLO SUSY-EW and SUSY-QCD corrections to the two-body
  on-shell decays of the neutral Higgs bosons into fermions, :math:`VV`,
  :math:`hZ`, Higgs pairs, charginos, neutralinos and squarks [1907.12060],
  and of the charged Higgs bosons into fermions, electroweakinos, sleptons
  and squarks [2012.14889]. The loop-induced decays into :math:`gg`,
  :math:`\gamma\gamma` and :math:`Z\gamma` get no such corrections, as they
  would be of two-loop order [1907.12060].

Corrections in both
~~~~~~~~~~~~~~~~~~~

* :math:`\phi \to q\bar{q}`: massless QCD corrections up to
  :math:`\mathcal{O}(\alpha_s^4)`, the massive :math:`\mathcal{O}(\alpha_s)`
  correction with an interpolation between the running- and pole-mass
  regimes, and the top-induced :math:`\mathcal{O}(\alpha_s^2)` correction
  (for NMSSMCALC see [1312.4788, sec. 5.1]).
* :math:`\phi \to gg`: the QCD corrections to the top loop in the heavy-top
  limit up to N\ :sup:`3`\ LO for CP-even and NNLO for CP-odd states
  (NMSSMCALC: [1312.4788, sec. 5.1], which states N\ :sup:`3`\ LO without
  distinguishing the CP-odd case).
* :math:`\phi \to \gamma\gamma`: the two-loop QCD corrections to the quark
  loops with the full mass dependence [hep-ph/9504378], and to the squark
  loops of CP-even states [hep-ph/0612254]. Both use :math:`\alpha` in the Thomson limit for the photon couplings
  (in FlexibleDecay with ``FlexibleDecay[3] = 1``, the default).
* :math:`\phi \to VV`: double and single off-shell decays below the threshold.
  Neither includes electroweak corrections to them by default; NMSSMCALC adds
  the NLO SUSY-EW corrections with ``iewh = 2`` [1907.12060].

References
~~~~~~~~~~

* [0710.5320] K. Williams, G. Weiglein, Phys. Lett. B 660 (2008) 217,
  `arXiv:0710.5320 <https://arxiv.org/abs/0710.5320>`__
* [0808.0087] D. Noth, M. Spira, Phys. Rev. Lett. 101 (2008) 181801,
  `arXiv:0808.0087 <https://arxiv.org/abs/0808.0087>`__
* [1001.1935] D. Noth, M. Spira, JHEP 1106 (2011) 084,
  `arXiv:1001.1935 <https://arxiv.org/abs/1001.1935>`__
* [1007.0693] L. Mihaila, C. Reisser, JHEP 1008 (2010) 021,
  `arXiv:1007.0693 <https://arxiv.org/abs/1007.0693>`__
* [1312.4788] J. Baglio et al., *NMSSMCALC: A Program Package for the
  Calculation of Loop-Corrected Higgs Boson Masses and Decay Widths in the
  (Complex) NMSSM*, Comput. Phys. Commun. 185 (2014) 3372,
  `arXiv:1312.4788 <https://arxiv.org/abs/1312.4788>`__
* [1801.09506] A. Djouadi, J. Kalinowski, M. Mühlleitner, M. Spira,
  *HDECAY: Twenty++ Years After*,
  `arXiv:1801.09506 <https://arxiv.org/abs/1801.09506>`__
* [1907.12060] J. Baglio, T. N. Dao, M. Mühlleitner, *One-Loop Corrections to
  the Two-Body Decays of the Neutral Higgs Bosons in the Complex NMSSM*,
  Eur. Phys. J. C 80 (2020) 960,
  `arXiv:1907.12060 <https://arxiv.org/abs/1907.12060>`__
* [2012.14889] T. N. Dao, M. Mühlleitner, S. Patel, K. Sakurai, *One-loop
  Corrections to the Two-Body Decays of the Charged Higgs Bosons in the Real
  and Complex NMSSM*, `arXiv:2012.14889 <https://arxiv.org/abs/2012.14889>`__
* [2106.05038] FlexibleDecay, Comput. Phys. Commun. 283 (2023) 108584,
  `arXiv:2106.05038 <https://arxiv.org/abs/2106.05038>`__
* [hep-ph/0305101] J. Guasch, P. Häfliger, M. Spira, Phys. Rev. D 68 (2003)
  115001, `arXiv:hep-ph/0305101 <https://arxiv.org/abs/hep-ph/0305101>`__
* [hep-ph/0612254] M. Mühlleitner, M. Spira, Nucl. Phys. B 790 (2008) 1,
  `arXiv:hep-ph/0612254 <https://arxiv.org/abs/hep-ph/0612254>`__
* [hep-ph/9504378] M. Spira, A. Djouadi, D. Graudenz, P. M. Zerwas,
  Nucl. Phys. B 453 (1995) 17,
  `arXiv:hep-ph/9504378 <https://arxiv.org/abs/hep-ph/9504378>`__
* [hep-ph/9704448] A. Djouadi, J. Kalinowski, M. Spira, *HDECAY*,
  Comput. Phys. Commun. 108 (1998) 56,
  `arXiv:hep-ph/9704448 <https://arxiv.org/abs/hep-ph/9704448>`__
* [hep-ph/9912516] M. Carena, D. Garcia, U. Nierste, C. E. M. Wagner,
  Nucl. Phys. B 577 (2000) 88,
  `arXiv:hep-ph/9912516 <https://arxiv.org/abs/hep-ph/9912516>`__
