======
Lepton
======

++++++++++++++++++++++++
:math:`\mu \to e \gamma`
++++++++++++++++++++++++

...

+++++++++++++++++++++++++++++++++++++++++
:math:`\mu \to e` conversion in nucleus
+++++++++++++++++++++++++++++++++++++++++

The coherent :math:`\mu^- \to e^-` conversion rate in a nucleus
:math:`N`, normalized to the muon capture rate of the nucleus,

.. math::

   \text{CR}(\mu \to e, N) = \frac{\Gamma(\mu^- N \to e^- N)}{\Gamma_{\text{capture}}(N)},

is requested in the model file with ::

   FlexibleSUSYObservable`MuToEConversion[N, contr, n]
   FlexibleSUSYObservable`MuToEConversion[Fe, N, contr, n]

``N`` is the nucleus: ``Al`` (Mu2e, COMET), ``Au`` or ``Ti`` (SINDRUM II).
``contr`` selects the contributions (``All``, ``NoScalars``, ``Penguins``,
or a list of ``Scalars``, ``Vectors``, ``Boxes``) and ``n`` the loop order
(0 or 1).  The charged-lepton field (``Fe`` above) is needed only in
models with more than one charged-lepton field; by default it is the
field of the SM charged leptons.  The muon and the electron are the
members of this field with the PDG codes 13 and 11, so the observable
works also in models with extra charged leptons (e.g. ``SMVLL``, where
``Fe`` has five members).  Example (MSSM)::

   ExtraSLHAOutputBlocks = {
      {FlexibleSUSYLowEnergy,
         {{41, FlexibleSUSYObservable`MuToEConversion[Al, All, 1]}}}
   };

FlexibleSUSY calculates the Wilson coefficients of the dipole and of the
scalar, vector and tensor lepton-quark operators (with FeynArts and
FormCalc, through NPointFunctions [2402.14630]), at the mass of the
lightest electrically charged BSM particle, and combines them with the
overlap integrals and the capture rates of muonic atoms of Kitano, Koike
and Okada [hep-ph/0203110] following [1902.06650].  The nucleon form
factors can be changed in the SLHA input block ``LToLConversion``:

======= ================================================================ ======================================
entry   setting                                                          default
======= ================================================================ ======================================
0       include the tensor contribution (0 or 1)                         0
1       include the gluonic contribution (0 or 1)                        0
2-7     scalar form factors :math:`G^S_{N,q}` without the quark masses,  0.021, 0.019, 0.041, 0.045, 0.043, 0.043
        N q = pu, nu, pd, nd, ps, ns
8-11    vector form factors :math:`G^V_{N,q}`, N q = pu, nu, pd, nd       2, 1, 1, 2
12-17   tensor form factors :math:`G^T_{N,q}`, N q = pu, nu, pd, nd,     0.77, -0.23, -0.23, 0.77, 0.008, 0.008
        ps, ns
======= ================================================================ ======================================

In the block ``FlexibleSUSYLowEnergy`` the rate is written.  Requested in
the blocks ``FWCOEF`` and ``IMFWCOEF``, the observable writes the real and
imaginary parts of the Wilson coefficients instead (key ``1113`` for :math:`\mu \to e`, followed
by ``0202`` for the up and ``0101`` for the down quark).

Only :math:`\mu \to e` is defined: the incoming lepton must be bound in an
atom so that the nucleus takes the recoil coherently.  A stopped muon falls
to the 1s orbit and lives about 2 :math:`\mu\text{s}` there, which the
overlap integrals and capture rates describe.  A tau decays long before it
could be captured, so there are no tauonic atoms; its analogues are the
semileptonic decays :math:`\tau \to l P` and :math:`\tau \to l V` and
LFV deep-inelastic scattering, which need other formulas.

**Deprecated form.**  Before FlexibleSUSY 2.9.1 the observable was called
``LToLConversion[Fe, i -> j, N, contr, n]``, and it accepted any pair of
generations, although its result is only meaningful for
:math:`\mu \to e`.  This form still works for ``i -> j`` = muon ->
electron (``2 -> 1``), with a deprecation warning during the code
generation; any other pair stops the code generation with an error.  The
C++ names (``<M>_l_to_l_conversion``, ``calculate_FeFe_for..._1loop``),
the entries of ``<M>_observables``, the descriptions in the SLHA output and
the input block ``LToLConversion`` are unchanged.  The Mathematica
interface returns the observable as it was written in the model file.

+++++++++++++++++++++
:math:`\mu \to e e e`
+++++++++++++++++++++

...