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
