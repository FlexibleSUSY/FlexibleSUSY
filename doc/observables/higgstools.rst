==========================
HiggsTools interface
==========================

FlexibleSUSY can test the Higgs sector of a model against the searches
for additional Higgs bosons (HiggsBounds) and against the measurements of
the 125 GeV Higgs boson (HiggsSignals), both part of HiggsTools_
[2210.09332]. The input to HiggsTools is derived from the decays computed
by FlexibleDecay_.

.. _HiggsTools: https://gitlab.com/higgsbounds/higgstools
.. _FlexibleDecay: FlexibleDecay.rst

Requirements and usage
======================

* FlexibleSUSY must be configured with HiggsTools (see `HiggsTools
  support`__ in the README) and with COLLIER or LoopTools, as the decays
  are only calculated with one of them. HiggsTools 1.3.0 with HBDataSet 1.7
  and HSDataSet 1.1 has been tested.
* The model must calculate decays (``FSCalculateDecays = True``, the
  default), and the Higgs bosons to be tested must be in
  ``FSDecayParticles``. Some shipped models switch the decays off; see
  their ``FlexibleSUSY.m.in``.
* In the SLHA input, set ``31`` in ``Block FlexibleSUSY`` to 1 (COLLIER)
  or 2 (LoopTools), and ``0`` and ``7`` in ``Block FlexibleDecay`` to 1.
* The datasets are given on the command line:

  .. code-block:: shell

      models/<M>/run_<M>.x --slha-input-file=LesHouches.in.<M> \
         --higgsbounds-dataset=/path/to/HBDataSet \
         --higgssignals-dataset=/path/to/HSDataSet

  The HiggsBounds dataset is required; without a HiggsSignals dataset,
  only HiggsBounds is run, with a warning. In the Mathematica interface,
  ``FS<M>CallHiggsTools[handle, "/path/to/HSDataSet", "/path/to/HBDataSet"]``
  does the same (see `the LibraryLink documentation <../librarylink.rst>`_).

The datasets are loaded once per process and kept, so scans with one
spectrum generator process pay the loading time (about 0.5 s for
HBDataSet 1.7) only once.

__ https://github.com/FlexibleSUSY/FlexibleSUSY/tree/development#higgstools-support

What is passed to HiggsTools
============================

All couplings and widths are those of the decay calculation, i.e. at the
decay scale of each particle and with the higher-order corrections
selected in ``FlexibleDecay[2]``.

Neutral Higgs bosons
--------------------

The CP-even and CP-odd Higgs bosons of the model (SARAH's ``HiggsBoson``
and ``PseudoScalar``, without the Goldstone bosons) with masses between
1 GeV and 650 GeV are passed. Heavier or lighter states are left out,
since no SM-like normalization is constructed for them (see
`Limitations`_). Each state gets

* its mass, with a relative uncertainty of 3%, and its CP property (even,
  odd, or undefined when the CP-even and CP-odd states mix);
* effective couplings to d, u, s, c, b, t, e, μ, τ, W W, Z Z, γγ, Zγ and
  g g, normalized to those of an SM Higgs boson of the same mass. Both are
  derived from FlexibleDecay's partial widths, the SM ones from a
  FlexibleDecay calculation in the SM with the Higgs mass set to that of
  the state, so most QCD corrections cancel in the ratio. For fermions
  the coupling is complex: real part CP-even, imaginary part CP-odd.
  These are the couplings printed in ``NORMALIZEDEFFHIGGSCOUPLINGS`` and
  ``IMNORMALIZEDEFFHIGGSCOUPLINGS`` with ``FlexibleDecay[6] = 1``.
  HiggsTools computes the production cross sections and the SM partial
  widths from them, with its reference model ``SMHiggsInterp``; the
  widths into γγ and g g are rescaled SM widths;
* partial widths for the channels that have no effective coupling in
  HiggsTools:

  * the lepton-flavour-violating decays into e μ, e τ and μ τ;
  * the decays into a pair of the lightest neutral, colourless particle
    that can be the LSP (e.g. the lightest neutralino), as invisible;
  * the decays into two neutral Higgs bosons (e.g. H → h h, h → a a) and
    into one of them and a Z boson (e.g. A → Z H), so that the searches
    for these chains apply;
  * all other decays (e.g. into charginos, sfermions, a W boson and a
    charged Higgs boson) as undetected.

  HiggsTools identifies the final states of these decays by the names of
  the particles passed to it (e.g. ``hh(1)``): a decay into ``hh(1) hh(1)``
  is matched by HiggsBounds to the searches for H → h h, with the mass and
  the decays of ``hh(1)``. The undetected decays are passed as decays into
  a pair of particles named ``Undetected``, which is only a label: no such
  particle is passed, so these decays only add to the total width (and
  lower all other branching ratios), and no search applies to them.

Charged Higgs bosons
--------------------

The singly charged Higgs bosons of the model (SARAH's ``ChargedHiggs``,
without the Goldstone bosons) are passed if they are in
``FSDecayParticles``. HiggsTools has no effective-coupling input for
them, so each state gets

* its mass, without an uncertainty (with one, HiggsTools doesn't apply
  limits on pairs of identical particles, such as the LEP limits on
  H⁺H⁻);
* its partial widths into SM final states (ud, us, ub, cd, cs, cb, tb,
  eν, μν, τν, WZ, Wγ), into a W boson and a neutral Higgs boson (as a
  decay chain), into two Higgs bosons, and the rest as undetected;
* BR(t → H⁺b), from the tree-level widths Γ(t → H⁺b) and Γ(t → W⁺b);
* its couplings to t b̄ normalized to the SM Yukawa couplings (κ_t and κ_b
  of [2006.06007]), for pp → H^± t b;
* its couplings to the light quarks ([2109.10366]), for q q̄' → H^± and
  q q̄' → H^± γ;
* the cross section of e⁺e⁻ → H⁺H⁻ at LEP relative to that of a 2HDM, from
  s-channel photon and Z exchange;
* its couplings to a W boson and the neutral Higgs bosons passed, for
  pp → H^± φ.

The couplings are normalized to those of the SM that the decoupling scheme
matches to.

Output
======

The results are written to two SLHA blocks (the examples are from the SM
and the MSSM).

``HIGGSBOUNDS``: for each particle with an applicable limit, the most
sensitive limit chosen by HiggsBounds (the one with the largest expected
ratio):

.. code-block:: text

    Block HIGGSBOUNDS
     37  1     1.11800423E-01   # LHC13 [Hpmtb>taunu] from 1807.07915 (ATLAS 36.1fb-1, M=(90, 2000))
     37  2     8.27927038E-02   # expRatio

The first index is the PDG code of the particle. Entry 1 is the observed
ratio, the predicted signal rate divided by the observed upper limit,
with the analysis in the comment; entry 2 is the expected ratio. A point
with an observed ratio above 1 is excluded at 95% CL by that analysis.
HiggsBounds combines particles with close masses and identical signals
into one, so several particles can show the same ratio. Particles
without any applicable limit (e.g. too heavy for all searches in the
dataset) aren't listed.

``HIGGSSIGNALS``:

.. code-block:: text

    Block HIGGSSIGNALS
         1     1.59000000E+02   # number of degrees of freedom
         2     1.51658283E+02   # 𝜒²
         3     1.52552773E+02   # SM 𝜒² for mh = 125.090000 GeV
         4     1.00000000E+00   # p-value (1d)
         5     1.00000000E+00   # p-value (2d)

Entry 1 is the number of observables of the dataset, 2 the χ² of the
model, and 3 the χ² of the SM with the Higgs mass given in
``Block FlexibleSUSYInput`` entry 1 (default 125.09 GeV). Entries 4 and 5
are p-values of the model relative to the SM, from Δχ² = χ² − χ²_SM with a
χ² distribution of 1 and 2 degrees of freedom; they are 1 if the model
fits better than the SM. Small p-values mean that the measurements of the
125 GeV Higgs boson disfavour the point.

Limitations
===========

* Neutral Higgs bosons heavier than 650 GeV (or lighter than 1 GeV) are
  not passed, so searches for heavier neutral states don't apply, nor do
  pp → H^± φ with such a φ.
* Not included for charged Higgs bosons: production through vector-boson
  fusion, with a W or Z boson, and LHC pair production (HiggsTools has no
  cross sections for these), and doubly charged scalars.
* Decays of neutral Higgs bosons into a W boson and a charged Higgs boson,
  or into two charged Higgs bosons, are passed as undetected.
* In HBDataSet 1.7 the limits of the searches for doubly charged scalars
  are given in fb instead of pb, which makes them a factor 1000 too weak.
