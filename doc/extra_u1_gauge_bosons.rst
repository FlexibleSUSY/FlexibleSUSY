Neutral gauge bosons in models with an extra U(1)
=================================================

This page describes how FlexibleSUSY, through SARAH, treats the
neutral gauge bosons of models with an extra U(1) gauge group (Z′
models such as BLSM, UMSSM, U1xMSSM3G or the E6SSM family):
how their masses and mixing are computed, how the mixing enters the
couplings, and what this means for model files and for the SLHA
output used by other programs.

.. contents::
   :local:

Mixing of the neutral gauge bosons
----------------------------------

In the SARAH model file the neutral gauge bosons are rotated like any
other mixed fields, e.g. in BLSM (SARAH model ``B-L-SM``)::

    DEFINITION[EWSB][GaugeSector] = {
      {{VB, VWB[3], VBp}, {VP, VZ, VZp}, ZZ},
      ...
    };

Unlike the mixing matrices of scalars and fermions, the matrix ``ZZ`` is
usually not kept as a numerical matrix in the couplings. SARAH's global
parameter file (``Models/parameters.m``) gives it a ``Dependence`` on
the weak mixing angle :math:`\theta_W` (``ThetaW``) and the Z–Z′ mixing
angle :math:`\theta'` (``ThetaWp``),

.. math::

   \begin{pmatrix} B \\ W^3 \\ B' \end{pmatrix} = ZZ
   \begin{pmatrix} \gamma \\ Z \\ Z' \end{pmatrix}, \qquad
   ZZ = \begin{pmatrix}
     \cos\theta_W & -\sin\theta_W \cos\theta' &  \sin\theta_W \sin\theta' \\
     \sin\theta_W &  \cos\theta_W \cos\theta' & -\cos\theta_W \sin\theta' \\
     0            &  \sin\theta'              &  \cos\theta'
   \end{pmatrix},

and substitutes it before it derives the vertices. All vertices with
:math:`\gamma`, :math:`Z` or :math:`Z'` are therefore written directly
in the mass basis, with ``Cos[ThetaW]``, ``Sin[ThetaWp]`` etc., as in the
SM. The same holds for the CalcHEP/micrOMEGAs model that SARAH writes,
which reads :math:`\theta'` from the SLHA entry ``ANGLES 10``.

This parametrization assumes that the photon has no :math:`B'`
component. With kinetic mixing this holds in the triangular basis of
the gauge couplings, where the coupling of the extra U(1) charge to
:math:`B` is zero (e.g. ``g1p1 = 0`` in BLSM). Renormalization group
running away from the scale where this is imposed makes that coupling
non-zero, so couplings written with the angles are only consistent at
that scale (see also the decay scale below).

How the masses and the angles are computed
------------------------------------------

The angles are not input parameters. In the generated model class
(``<M>_mass_eigenstates``):

1. ``get_mass_matrix_VPVZVZp()`` returns the 3×3 tree-level mass matrix.
   Its name lists the mass eigenstates (``VPVZpVZ`` in BLSMlightZp), but
   the matrix is in the **gauge** basis :math:`(B, W^3, B')`.

2. ``calculate_MVPVZVZp()`` diagonalizes it numerically. The
   eigenvalues are sorted by size, so the photon, :math:`Z` and
   :math:`Z'` masses are the first, second and third eigenvalue, and
   the eigenvectors give the numerical matrix ``ZZ``.

3. ``ThetaW()`` and ``ThetaWp()`` compute the angles from this ``ZZ``,
   using the parameter's ``DependenceSPheno`` in the SARAH model (not
   its ``DependenceNum``). The default from SARAH's global parameter file
   is ``ArcCos[Abs[ZZ[1,1]]]`` for :math:`\theta_W` and
   ``ArcCos[Abs[ZZ[3,3]]]`` for :math:`\theta'`.

The vertices then use these angles. The masses come directly from the
numerical eigenvalues, so they don't depend on how the angles are
extracted. This is not an approximation: as long as the photon has no
:math:`B'` component, the two angles describe the tree-level mixing
exactly, for any :math:`Z'` mass and any size of :math:`\theta'`.

When the angles are recomputed
``````````````````````````````

``ThetaW()`` and ``ThetaWp()`` are not stored parameters: each call
evaluates them from the current ``ZZ``. ``ZZ`` itself, like all other
tree-level masses and mixing matrices, changes only when the tree-level
spectrum is recalculated (``calculate_DRbar_masses()``), not when the
model is run to another scale with ``run_to()``. Therefore:

- **Spectrum and SLHA output:** ``ZZ`` and the angles are those of the
  pole-mass calculation (at the pole-mass scale, by default the SUSY
  scale). If a different parameter output scale is chosen
  (``MODSEL 12``), the running parameters are written at that scale but
  ``ANGLES 10`` still corresponds to the pole-mass scale.
- **Observables:** the spectrum generator (``run_<M>.x``, the
  Mathematica interface) evaluates them at the pole-mass scale, where
  ``ZZ`` is current. The lepton anomalous magnetic moments and the
  lepton-flavour-violating observables (:math:`l \to l'\gamma`,
  :math:`l \to 3l'`, :math:`\mu`–:math:`e` conversion) run a copy of
  the model to their own scale and recalculate the tree-level spectrum
  there, so ``ZZ`` and the angles are recomputed at that scale.
  (``calculate_observables()`` called directly with a different scale
  runs the model without recalculating the spectrum.)
- **Decays:** the decoupling-scheme model built for each decaying
  particle solves the tree-level EWSB and recalculates the tree-level
  spectrum at the decay scale, so ``ZZ`` and the angles are recomputed
  there.

Wherever the angles are recomputed at a scale other than the one where
the triangular kinetic-mixing basis was imposed, the parametrization of
``ZZ`` by two angles is no longer exact (see the decay scale below).

The sign of :math:`\theta'`
```````````````````````````

The default ``ArcCos[Abs[ZZ[3,3]]]`` is never negative, while
:math:`\theta'` has the sign of minus the :math:`Z^0`–:math:`B'` element
of the mass matrix and can be negative (e.g. in BLSM for a negative
kinetic mixing ``g11p``, in models such as UMSSM and the
E6SSM family depending on the U(1)′ charges of the Higgs doublets and
on :math:`\tan\beta`). With the wrong sign, the fields
called :math:`Z` and :math:`Z'` in the vertices are not the mass
eigenstates: suppressed couplings (e.g. :math:`H \to Z A`,
:math:`Z' \to Z h`, spin-dependent dark matter scattering through
:math:`Z`–:math:`Z'` interference) are wrong, while the masses are
unaffected. Models whose weak-mixing-angle calculation uses
:math:`\theta'` (UMSSM's tree-level :math:`\hat\rho`) are affected as
well.

A signed definition that doesn't depend on the arbitrary signs of the
numerical eigenvectors is

.. math::

   \theta' = \arctan\frac{|ZZ_{11}|\, ZZ_{32}}{ZZ_{22}} .

To use it, give ``ThetaWp`` this ``DependenceSPheno`` in the SARAH
model's ``parameters.m``::

    {ThetaWp, { Description -> "Theta'",
                DependenceNum -> None,
                DependenceSPheno -> ArcTan[Abs[ZZ[1,1]] ZZ[3,2]/ZZ[2,2]] }},

and regenerate the model. The spectrum generator checks the angles at
each parameter point: after the tree-level masses it builds the matrix
``ZZ`` above from ``ThetaW()`` and ``ThetaWp()``, compares it with the
numerical ``ZZ`` (up to the signs of the eigenvectors), and gives the
warning "mixing angles inconsistent with ZZ" in ``SPINFO`` if they differ
by more than :math:`10^{-6}`. This is done for every mixing matrix whose
SARAH ``Dependence`` is written in terms of such derived angles, except
for fields with Goldstone bosons.

A Z′ lighter than the Z
```````````````````````

The formula above, and the assignment of the second eigenvalue to
:math:`Z`, assume that :math:`Z'` is heavier than :math:`Z` (not that it
is much heavier). If it is lighter, the eigenvalues swap: the field
called ``VZ`` (PDG code 23) becomes the light state, and everything that
treats ``VZ`` as the SM :math:`Z` (the :math:`M_Z` input, the weak mixing
angle, the decays) is wrong. For a light :math:`Z'`, order the fields by
mass in the SARAH model and don't use the angles:
``sarah/B-L-SM-lightZp`` (FlexibleSUSY model BLSMlightZp) rotates to
``{VP, VZp, VZ}`` and sets ``Dependence -> None`` for ``ZZ``, so its
vertices use the numerical matrix ``ZZ`` directly. Such a model is in
turn only valid for :math:`M_{Z'} < M_Z`.

Kinetic mixing
--------------

With two U(1) factors, gauge invariance allows a kinetic mixing term
:math:`\chi\, B_{\mu\nu} B'^{\mu\nu}`. Equivalently, the gauge couplings
form a :math:`2\times 2` matrix :math:`G`, and a field with charges
:math:`Q_i = (Y_i, Q'_i)` couples to the gauge fields through
:math:`G^T Q_i` (Fonseca, Malinský, Porod, Staub, arXiv:1107.2670). Only
:math:`G G^T` is physical. In the *triangular basis* one off-diagonal
entry is zero, so that :math:`B` couples to hypercharge only, e.g.
``g1p1 = 0`` in BLSM.

Even if the off-diagonal couplings vanish at one scale, the running
generates them. At one loop their beta function is proportional to

.. math::

   \text{Tr}[Y Q'] = \sum_i Y_i\, Q'_i ,

summed over all components of the chiral multiplets (in a non-SUSY
model over the Weyl fermions and complex scalars, with the usual
weights 2/3 and 1/3). Complete multiplets of
a simple group containing both U(1)s give zero (e.g. complete
:math:`\mathbf{27}` of :math:`E_6`). At two loops, the Yukawa and gauge
terms generate mixing even when the trace vanishes. So zero kinetic
mixing is in general not stable under RG running.

How the shipped models treat it
```````````````````````````````

- **Kinetic mixing included:** BLSM, BLSMlightZp (off-diagonal couplings
  ``g11p``, ``g1p1``) and U1xMSSM3G (``g1X``, ``gX1``, and an
  off-diagonal gaugino mass ``MassBBX``). SARAH writes the full matrix
  RGEs of arXiv:1107.2670. The triangular basis holds only at the scale
  where the constraints impose it: U1xMSSM3G sets ``gX1 = 0`` at the
  high scale and rotates back to the triangular basis at the SUSY scale.
  Elsewhere the off-diagonal entry is non-zero (see the parametrization
  with angles above and the decay scale below).

- **Kinetic mixing neglected:** UMSSM and the E6SSM family (E6SSM,
  CE6SSM, E6SSMEFTHiggs, CSE6SSM) use SARAH models with
  ``NoU1Mixing = True``. The off-diagonal gauge couplings and gaugino
  masses are not parameters of the model, and the mixing that the
  running generates is dropped. The beta functions of the remaining
  parameters still contain the mixed U(1) vacuum polarization at two
  loops. These are the rules of arXiv:1107.2670 with diagonal
  :math:`G` and gaugino masses, e.g. a term
  :math:`16\, g_1^2 g'^2\, Y_i Q'_i\, \text{Tr}[Y Q']\,(M_1^2 + M'^2 + M_1 M')`
  in the two-loop beta function of the soft mass :math:`m_i^2`.
  The generated beta functions of UMSSM and E6SSM have been checked
  against the general two-loop formulas with these rules.

Size of the neglected mixing
````````````````````````````

- **E6SSM family:** the three complete :math:`\mathbf{27}` give no
  contribution. The trace comes from the extra pair
  :math:`H'`, :math:`\bar H'` (``Hp``, ``Hpbar``):
  :math:`\text{Tr}[Y N] = -4/\sqrt{40}`. These models run between
  the SUSY scale and the GUT scale (``HighScale = g1 == g2``). Starting
  from zero mixing at :math:`M_\text{GUT}`, one-loop running gives an
  off-diagonal coupling :math:`g_{1N} \approx 0.02` at 2 TeV in the
  triangular basis, about 4% of :math:`g_1` (for
  :math:`g_1 \approx g_N \approx 0.47`; estimate).

- **UMSSM:** the :math:`U(1)'` charges are inputs. If the superpotential
  is gauge invariant (which fixes :math:`Q'_u`, :math:`Q'_d`,
  :math:`Q'_e`, :math:`Q'_s`, :math:`Q'_\nu` in terms of the others),
  then

  .. math::

     \text{Tr}[Y Q'] = 6 Q'_q - 6 Q'_l - 7 Q'_{H_d} + 7 Q'_{H_u} .

  The singlets :math:`s` and :math:`\nu_R` don't contribute. Kinetic
  mixing is absent at one loop only for charges with
  :math:`\text{Tr}[Y Q'] = 0`. The :math:`E_6` charges of the shipped
  input give :math:`1/\sqrt{40}`, because the UMSSM has no exotics to
  complete the :math:`\mathbf{27}`. UMSSM sets its inputs at the SUSY
  scale, so only the running between :math:`M_Z` and the SUSY scale
  generates mixing. Running from a GUT scale would give
  :math:`g_{1N}/g_1 \approx 1\%` for these charges (estimate).

Kinetic mixing changes the :math:`Z'` couplings to hypercharged
fields and the :math:`Z`–:math:`Z'` mixing at the relative size of
:math:`g_{1N}/g_1`. If that matters, for example when matching to
measured :math:`Z'` couplings, use a model that includes kinetic mixing.
Such a SARAH model has no ``NoU1Mixing`` (as U1xMSSM3G or B-L-SM) and
fixes the triangular basis in the constraints.

Normalization of the couplings and of their inputs
``````````````````````````````````````````````````

FlexibleSUSY keeps the U(1) couplings GUT normalized, as SARAH's
RGEs and SARAH's SPheno do. A diagonal coupling is normalized with the
factor of its group: in BLSM the B−L coupling is
:math:`g_{B-L} = \sqrt{3/2}\, g_{1p}` (``BLSM_info::normalization_g1p``),
so the tree-level :math:`Z'` mass (for :math:`g_{1p1} = g_{11p} = 0`) is
:math:`M_{Z'} = 2 g_{B-L} v_X = \sqrt{6}\, g_{1p} v_X`. An off-diagonal
coupling is normalized with the factor of the group whose charge it
multiplies: the coupling of :math:`B'` to hypercharge is
:math:`\sqrt{3/5}\, g_{11p}`, that of :math:`B` to B−L is
:math:`\sqrt{3/2}\, g_{1p1}`, and in U1xMSSM3G the coupling of
:math:`B_X` to hypercharge is :math:`\sqrt{3/5}\, g_{1X}` (``gX1``
multiplies the unnormalized charge :math:`X` and has the factor 1).
The vertices, mass matrices and EWSB equations contain the products,
the model parameters and their RGEs the normalized couplings.

The inputs set the normalized couplings: ``g1pINPUT``, ``g1p1INPUT``
and ``g11pINPUT`` (BLSM and BLSMlightZp ``MINPAR`` 10, 11, 12), and
``gXInput``, ``g1XInput`` in U1xMSSM3G. The SLHA output writes the
products, as for :math:`g_1`: ``GAUGE`` 4 is :math:`g_{B-L}`
(``g1p * 1.2247``), ``GAUGE`` 11 is :math:`\sqrt{3/5}\, g_{11p}` and
``GAUGE`` 10 is :math:`\sqrt{3/2}\, g_{1p1}`. SARAH's SPheno for the
same SARAH model uses the same conventions, so the same SLHA input is
the same point in both programs. With it, BLSM and SPheno (SARAH 4.15.5)
agree on the EWSB solution and on the Higgs and neutrino pole masses at
the same DR-bar parameters to :math:`10^{-5}` or better.

Before FlexibleSUSY 2.9.1 the off-diagonal couplings were not normalized in the
vertices and mass matrices, while their RGEs, written by SARAH, assumed
the normalization. The RG running of models with kinetic mixing was
therefore inconsistent (in U1xMSSM3G, where the running generates
``gX1``, and in BLSM with ``FSRGELoopOrder > 0``), and the BLSM inputs
``g11pINPUT``, ``g1p1INPUT`` meant the unnormalized couplings.

Loop corrections
----------------

SARAH generates only the diagonal self-energies of the neutral gauge
bosons, :math:`\Sigma_Z` and :math:`\Sigma_{Z'}`, and FlexibleSUSY
calculates each pole mass from its own self-energy,
:math:`M^2 = M^2_{\text{tree}} - \text{Re}\,\Sigma(M)`. There is no
:math:`Z`–:math:`Z'` (or :math:`\gamma`–:math:`Z'`) mixing
self-energy, so 1-loop :math:`Z`–:math:`Z'` mixing is neglected. Its
effect on the masses is of order
:math:`\Sigma_{ZZ'}^2/(M_{Z'}^2 - M_Z^2)`, small unless the two masses
are close. The :math:`\gamma`–:math:`Z` self-energy, which
FlexibleSUSY needs for the weak mixing angle, is added by FlexibleSUSY
itself (``meta/createVPVZ.m``).

When comparing with SARAH's SPheno: its vector-boson pole masses
(SARAH 4.15.5) add the self-energy with the opposite sign,
:math:`M^2 = M^2_{\text{tree}} + \text{Re}\,\Sigma(M)`, although its own
matching to :math:`M_Z` uses the convention above. Its :math:`Z'` pole
mass is therefore shifted from the tree-level mass by the same amount
as FlexibleSUSY's, in the other direction (in BLSM with
:math:`g_{B-L} = 0.6` and :math:`M_{Z'} \approx 3` TeV: −15% in SPheno,
+16% in FlexibleSUSY). The fermion loops alone, which are gauge
independent, raise the pole mass above the :math:`\overline{\text{MS}}`
mass at scales below :math:`M_{Z'}`, as in FlexibleSUSY.

Low-energy input
----------------

The low-scale constraint usually fixes the electroweak VEVs from
:math:`M_Z`. A simple input such as ::

    {vd, 2 MZDRbar / Sqrt[GUTNormalization[g1]^2 g1^2 + g2^2] Cos[ArcTan[TanBeta]]}

identifies :math:`M_Z` with the :math:`Z^0` mass before mixing and
neglects the shift from :math:`Z`–:math:`Z'` mixing, of relative order
:math:`\theta'^2 |M_{Z'}^2 - M_Z^2|/M_Z^2`. For a heavy :math:`Z'` this is
tiny, but for a light one it can be at the percent level: at the default
point of BLSMlightZp (:math:`M_{Z'} = 74` GeV), the tree-level
:math:`M_Z` comes out as 93.6 GeV instead of 91.19 GeV. Models in which
this matters can include the mixing in the constraint (U1xMSSM3G does
so for :math:`g_Y`).

Decay scale
-----------

FlexibleDecay calculates each particle's decays after running the model
to the particle's mass. Relations imposed only at the input scale, such
as the triangular kinetic-mixing basis, no longer hold there, which
breaks couplings written with the angles (e.g. :math:`Z' \to W^+W^-`).
When changing :math:`Z'` decays, check the equivalence theorem,
:math:`\Gamma(Z' \to W^+W^-) \approx \Gamma(Z' \to Z h)`.

SLHA output for CalcHEP and micrOMEGAs
--------------------------------------

The angles aren't part of the SLHA standard, so FlexibleSUSY writes
them only when the model file asks for them in
``ExtraSLHAOutputBlocks``. SARAH's CalcHEP models read :math:`\theta'`
from ``ANGLES 10`` (``TWp |slhaVal("ANGLES",Q,1,10)`` in
``func1.mdl``); without that entry micrOMEGAs stops. Write the signed
angle as an expression in ``ZZ``::

    ExtraSLHAOutputBlocks = {
       ...
       {ANGLES, {
             {10, ArcTan[Abs[ZZ[1,1]] ZZ[3,2]/ZZ[2,2]]} (* ThetaWp *)
          }
       }
    };

``{10, ThetaWp}`` doesn't work at present: parameters defined through
``DependenceSPheno`` aren't converted to their getter in
``ExtraSLHAOutputBlocks``, and the generated code doesn't compile.
