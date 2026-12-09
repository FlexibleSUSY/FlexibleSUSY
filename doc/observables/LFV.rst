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

...

+++++++++++++++++++++
:math:`\mu \to e e e`
+++++++++++++++++++++

``BrLTo3L[Fe, i -> {j, k, k}, All, 1]`` (see :doc:`../model_file`) also
writes its coefficients to ``WC_<model>.json`` in flavio's names, for the
decays that flavio calculates: :math:`\mu \to 3e`, :math:`\tau \to 3e`,
:math:`\tau \to 3\mu`, :math:`\tau \to \mu e e` and :math:`\tau \to e \mu\mu`
(e.g. ``CVLL_eemue``, ``CVLR_mueee``, ``CSRR_eemue`` and the dipoles
``Cgamma_mue``, ``Cgamma_emu``), so that flavio predicts the same decays
from the json file together with :math:`\ell \to \ell'\gamma` and
:math:`\mu \to e` conversion, e.g. for a global fit. For
:math:`\tau \to \mu e e` and :math:`\tau \to e \mu\mu`, flavio's basis
contains the scalar and tensor operators only in Fierz-rearranged forms
(e.g. ``CSRR_taueemu`` for :math:`(\bar{e}_L \tau_R)(\bar{\mu}_L e_R)`), into
which the coefficients are converted. Only the complete one-loop result
(``All`` or ``{Scalars, Vectors, Boxes}`` at loop order 1) is written. The
coefficients in the json file are calculated at the scale of the model, as
those of the other observables, whereas the branching ratio of ``BrLTo3L``
is calculated with the model run to the mass of the lightest new particle
in the loops; flavio also applies the QED running of the coefficients to the
lepton mass, which ``BrLTo3L`` leaves out. The two branching ratios
therefore differ by about 10% (11% in MSSMCKM with slepton flavour mixing,
of which 7-8% appear in the same way in :math:`\ell \to \ell'\gamma`).
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
:math:`\tau \to \pi^0 \ell` and lepton-quark Wilson coefficients
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

``BrLToLP[Fe[3] -> Fe[2], {Vectors, Scalars, Boxes}, {0, 1}]`` calculates
:math:`\text{BR}(\tau \to \mu \pi^0)` (``Fe[3] -> Fe[1]`` for
:math:`\tau \to e \pi^0`) and the coefficients of the lepton-quark operators
of :math:`\ell \to \ell' q \bar{q}` for :math:`q = u, d, s`,

.. math::

   \mathcal{L} = \sum_{X,Y} C^q_{S,XY} (\bar{\ell}' P_X \ell)(\bar{q} P_Y q)
   + C^q_{V,XY} (\bar{\ell}' \gamma^\mu P_X \ell)(\bar{q} \gamma_\mu P_Y q)
   + C^q_{T,XX} (\bar{\ell}' \sigma^{\mu\nu} P_X \ell)(\bar{q} \sigma_{\mu\nu} P_X q)

(in :math:`\text{GeV}^{-2}`). The first entry (written to
``FlexibleSUSYLowEnergy``) is the branching ratio, followed by
:math:`C_{S,LL}, C_{S,LR}, C_{S,RL}, C_{S,RR}, C_{V,LL}, C_{V,LR}, C_{V,RL},
C_{V,RR}, C_{T,LL}, C_{T,RR}` for u, d and s (written to the FLHA blocks,
e.g. ``13150202 4141`` for :math:`C^u_{V,LL}` of
:math:`(\bar{\mu} \ldots \tau)(\bar{u} \ldots u)`). The coefficients are also
written to ``WC_<model>.json`` in flavio's names (sectors ``mutau``, ``taue``,
``mue``, e.g. ``CVLL_taumuuu``), from which flavio predicts e.g.
:math:`\text{BR}(\tau \to \pi^0 \ell)` and, together with the coefficients
of :math:`s \to d \tau \ell` from ``DLToDLCoefficients``, :math:`\text{BR}(\tau \to K^0
\ell)`. The amplitude of :math:`\ell q \to \ell' q` is calculated at zero
external momenta at the leading order of each coefficient: tree-level
exchange of vector and scalar bosons where present, otherwise one loop
(photon penguin from the lepton-photon form factors, Z and Higgs penguins,
boxes). The branching ratio uses the formula of flavio with
:math:`f_\pi = 130.2` MeV, the :math:`\tau` lifetime of the PDG and the
scalar coefficients combined with the quark masses at the scale of the
model; it agrees with flavio's result from the json file within the effect
of the running of the coefficients (about 1%). The dipole coefficients of
the same transition, :math:`C_\gamma` of :math:`(\bar{\ell}'_L
\sigma^{\mu\nu} \ell_R) F_{\mu\nu}` and of :math:`(\bar{\ell}_L
\sigma^{\mu\nu} \ell'_R) F_{\mu\nu}` (e.g. ``Cgamma_taumu``,
``Cgamma_mutau``, from the lepton-photon form factors with the lepton mass at
the scale of the model), are written to the json file too, so that flavio
also predicts :math:`\ell \to \ell'\gamma`, :math:`\tau \to \rho\ell` and
:math:`\mu \to e` conversion from it. Not included: decays into
:math:`\eta, \eta'` (no prediction in flavio; they need the strange-quark
coefficients, which are given, and the :math:`\eta`-:math:`\eta'` mixing). All models with a CKM matrix
calculate
:math:`\tau \to e \pi^0, \mu \pi^0` (``FlexibleSUSYLowEnergy`` 67, 68,
FWCOEF 70-72 including :math:`\mu \to e`) and :math:`s \to d \tau \ell`
(FWCOEF 73, 74).
