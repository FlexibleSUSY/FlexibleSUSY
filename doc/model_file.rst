.. sectnum::

FlexibleSUSY model file
=======================

.. contents:: Table of Contents

Model information
-----------------

**Symbol**: ``FSModelName``

**Default value**: *unset*

**Description**:

Name of the model class within the generated code.  If ``FSModelName``
is set to the string ``"@CLASSNAME@"``, it will be replaced by the
``createmodel`` script to the name of the FlexibleSUSY model given
during the ``./createmodel --name=<model_name>`` command.

_____________________________________________________________________

**Symbol**: ``FSEigenstates``

**Default value**: ``SARAH`EWSB``

**Description**:

The name of the particle eigenstates in SARAH.  Usually,
````SARAH``EWSB```` corresponds to the mass eigenstates after breaking of
the electroweak symmetry.

_____________________________________________________________________

**Symbol**: ``FSDefaultSARAHModel``

**Default value**: *unset*

**Description**:

Name of the SARAH model to be used.  A sub-model can be specified
after a ``/``.

Example: In the constrained CP-conserving MSSM (``CMSSM``) the SARAH
model ``MSSM`` is used as::

    FSDefaultSARAHModel = MSSM;

Example: In the constrained CP-violating MSSM (``CMSSMCPV``) the SARAH
model ``MSSM`` together with the sub-model ``CPV`` is used::

    FSDefaultSARAHModel = MSSM/CPV;

_____________________________________________________________________

**Symbol**: ``FSBVPSolvers``

**Default value**: ``{ TwoScaleSolver }``

**Description**:

A list of algorithms to use for solving the boundary value problem:
``TwoScaleSolver``, ``SemiAnalyticSolver`` and ``ShootingSolver``.
The semi-analytic solver can't be used with ``FlexibleEFTHiggs = True``.
The shooting solver can only be used with ``FlexibleEFTHiggs = True``
and ``OnlyLowEnergyFlexibleSUSY = True`` (for example in
``NMSSMEFTHiggs``); for other models the code generation stops with an
error.  It can't be combined with ``TwoScaleSolver`` in the same model.

If several solvers are given, the spectrum generator tries them in this
order until one succeeds.  A single one can be chosen at run time with
``FlexibleSUSY[2]``, see `SLHA input file`_.

Input parameters
----------------

**Symbol**: ``MINPAR``

**Default value**: ``{}``

**Description**:

In the ``MINPAR`` variable a list of input parameters for the spectrum
generator can be given, which is read of the ``MINPAR`` block of the
SLHA input file.

``MINPAR`` is supposed to contain a list.  The list elements are
two-component lists, where the first in element is an integer number
representing the index inside the ``MINPAR`` block.  The second element
is the input parameter.  The input parameter must be either a symbol
or a sign of the form ``Sign[p]``, where ``p`` is the name of a model
parameter.

**Example**: In the CMSSM the ``MINPAR`` block has the form::

    MINPAR = {
        {1, m0},
        {2, m12},
        {3, TanBeta},
        {4, Sign[\[Mu]]},
        {5, Azero}
    };

In this case the input parameters can be given in the SLHA input file
as::

    Block MINPAR                 # Input parameters
        1   125                  # m0
        2   500                  # m12
        3   10                   # TanBeta
        4   1                    # SignMu
        5   0                    # Azero

.. note:: Unspecified parameters are assumed to be zero.

_____________________________________________________________________

**Symbol**: ``EXTPAR``

**Default value**: ``{}``

**Description**:

The ``EXTPAR`` variable is a list of input parameters for the spectrum
generator, which is read of the ``EXTPAR`` block of the SLHA input file.
The list assigned to the ``EXTPAR`` variable must have the same form as
the ``MINPAR`` variable.

**Example**: In the NUTNMSSM the ``EXTPAR`` block has the form::

    EXTPAR = {
        {61, LambdaInput},
        {62, KappaInput},
        {63, ALambdaInput},
        {64, AKappaInput},
        {65, MuEff}
    };

In this case the input parameters can be given in the SLHA input file
as::

    Block EXTPAR                 # Input parameters
       61   0.650                # LambdaInput
       62   0.164                # KappaInput
       63   763.8                # ALambdaInput
       64   1268.2               # AKappaInput
       65   265.2                # MuEff

.. note:: Unspecified parameters are assumed to be zero.

_____________________________________________________________________

**Symbol**: ``IMMINPAR``

**Default value**: ``{}``

**Description**:

The ``IMMINPAR`` variable is a list of input parameters for the spectrum
generator, which is read of the ``IMMINPAR`` block of the SLHA input
file.  The list assigned to the ``IMMINPAR`` variable must have the same
form as the ``MINPAR`` variable.

**Example**: In the CP-violating MSSM (``CMSSMCPV``) the ``IMMINPAR`` block
has the form::

    IMMINPAR = {
        {2, Imm12},
        {5, ImAzero}
    };

In this case the input parameters can be given in the SLHA input file
as::

    Block IMMINPAR
        2   10                   # Imm12
        5   10                   # ImAzero

.. note:: Unspecified parameters are assumed to be zero.

_____________________________________________________________________

**Symbol**: ``IMEXTPAR``

**Default value**: ``{}``

**Description**:

The ``IMEXTPAR`` variable is a list of input parameters for the spectrum
generator, which is read of the ``IMEXTPAR`` block of the SLHA input
file.  The list assigned to the ``IMEXTPAR`` variable must have the same
form as the ``MINPAR`` variable.

**Example**: In the CP-violating MSSM (``MSSMCPV``) the ``IMEXTPAR`` block
has the form::

    IMEXTPAR = {
        {1, ImM1Input},
        {2, ImM2Input},
        {3, ImM3Input},
        {23, ImMuInput}
    };

In this case the input parameters can be given in the SLHA input file
as::

    Block IMEXTPAR
        1    100                 # Im(M1(MSUSY))
        2    100                 # Im(M2(MSUSY))
        3    100                 # Im(M3(MSUSY))
       23    100                 # Im(Mu(MSUSY))

.. note:: Unspecified parameters are assumed to be zero.

_____________________________________________________________________

**Symbol**: ``FSAuxiliaryParameterInfo``

**Default value**: ``{}``

**Description**:

In the ``FSAuxiliaryParameterInfo`` variable additional input or extra
parameters can be defined, and extra information provided can be
provided about existing input parameters.  ``FSAuxiliaryParameterInfo``
is expected to be a list, whose element are two-component lists.  The
first element of this list is a symbol representing the parameter.
The second element is a list of properties for that parameter,
specified as replacement rules.  The supported properties are

 - ``InputParameter``: A value of ``True`` or ``False`` indicating if the
   parameter is an input parameter.
 - ``LesHouches``: The name of the SLHA block from which the
   parameter should be read, if it is an input parameter.
 - ``MassDimension``: A number specifying the mass dimension of the
   parameter.
 - ``ParameterDimensions``: A list specifying the vector- or
   matrix-type of the input parameter.  A list of the form ``{N,M}``
   with ``N`` and ``M`` being integer numbers defines a NxM matrix.  A
   list of the form ``{N}``, with ``N`` > 1 defines a vector with ``N``
   rows.  A list of the form ``{1}`` or ``{}`` defines a scalar.

**Example**: In the MSSM the ``FSAuxiliaryParameterInfo`` variable has
the form::

    FSAuxiliaryParameterInfo = {
        {Aeij, { LesHouches -> AeijIN,
                 ParameterDimensions -> {3,3},
                 InputParameter -> True
               } },
        {Adij, { LesHouches -> AdijIN,
                 ParameterDimensions -> {3,3},
                 InputParameter -> True
               } },
        {Auij, { LesHouches -> AuijIN,
                 ParameterDimensions -> {3,3},
                 InputParameter -> True
               } }
    };

Here, three 3x3 matrix-valued parameters are specified: ``Aeij``,
``Adij`` and ``Auij``.  They are defined as input parameters.  These
matrices are read from the blocks ``AeijIN``, ``AdijIN`` and ``AuijIN``,
respectively.

These input parameters can be given in the SLHA input file as::

    Block AeijIN
        1   1   100
        1   2   100
        1   3   100
        2   1   100
        2   2   100
        2   3   100
        3   1   100
        3   2   100
        3   3   100
    Block AdijIN
        1   1   200
        1   2   200
        1   3   200
        2   1   200
        2   2   200
        2   3   200
        3   1   200
        3   2   200
        3   3   200
    Block AuijIN
        1   1   300
        1   2   300
        1   3   300
        2   1   300
        2   2   300
        2   3   300
        3   1   300
        3   2   300
        3   3   300

.. note:: Unspecified parameters are assumed to be zero.

_____________________________________________________________________

**Symbol**: ``RealParameters``

**Default value**: ``{ All }``

**Description**:

``RealParameters`` is a list, which contains the names of all model
parameters, which should be treated as real parameters.  By default,
``RealParameters`` is set to ``{ All }``, meaning that by default all
paramerters are treated to be real.  If ``RealParameters`` is set to the
empty list ``{}``, FlexibleSUSY takes the information which paramerters
are real and which are complex from the SARAH model file.

Example: In the complex Standard Model (``cSM``), the parameters ``mu2``
and ``\[Lambda]`` should be defined to be real::

    RealParameters = { mu2, \[Lambda] };

Note: The gauge couplings and VEVs are always assumed to be real in
SARAH.

Example: In the CP-violating MSSM (``CMSSMCPV``), the ``B[\[Mu]]``
parameter should be defined to be real::

    RealParameters = { B[\[Mu]] };

Boundary conditions
-------------------

In FlexibleSUSY, spectrum generators with maximum 3 boundary
conditions can be generated.  These boundary conditions are named
"high-scale", "susy-scale" and "low-scale" boundary condition and are
described in the following.

However, it is possible to disable the high-scale boundary condition.
In order to do so, set::

    OnlyLowEnergyFlexibleSUSY = True;  (* disable high-scale BC, default: False *)

_____________________________________________________________________

**Symbol**: ``LowScale``

**Default value**: *unset*

**Description**:

The scale of the low-scale boundary condition, at which the model is
matched to the Standard Model.

.. note:: ``LowScale`` is ignored if ``FlexibleEFTHiggs == True``

Example: In the CMSSM the low-energy scale should be set to the Z or
top pole mass.  This choice is achieved by the following expression::

    LowScale = LowEnergyConstant[MZ];

_____________________________________________________________________

**Symbol**: ``LowScaleFirstGuess``

**Default value**: *unset*

**Description**:

First guess of the low-energy scale.

.. note:: ``LowScaleFirstGuess`` is ignored if ``FlexibleEFTHiggs == True``

Example: In the CMSSM the first guess for the low-energy scale should
be set to the Z or top pole mass::

    LowScaleFirstGuess = LowEnergyConstant[MZ];

_____________________________________________________________________

**Symbol**: ``LowScaleInput``

**Default value**: ``{}``

**Description**:

With the ``LowScaleInput`` variable boundary conditions at the
low-energy scale can be specified.  ``LowScaleInput`` is a list.  Please
refer to \ref input_format for details about the list format.

At the low-energy scale, FlexibleSUSY automatically determines the
three gauge couplings from the SLHA input parameters
:math:`\alpha_{em}`, :math:`M_Z` and :math:`G_F` or :math:`M_W`.

.. note:: ``LowScaleInput`` is ignored if ``FlexibleEFTHiggs == True``

Example: In the CMSSM ``LowScaleInput`` is given as follows::

    LowScaleInput = {
       {Yu, Automatic},
       {Yd, Automatic},
       {Ye, Automatic},
       {vd, 2 MZDRbar / Sqrt[GUTNormalization[g1]^2 g1^2 + g2^2] Cos[ArcTan[TanBeta]]},
       {vu, 2 MZDRbar / Sqrt[GUTNormalization[g1]^2 g1^2 + g2^2] Sin[ArcTan[TanBeta]]}
    };

.. note:: The code generation checks VEVs set from ``MZDRbar`` or
          ``MZMSbar`` (in ``LowScaleInput``, ``SUSYScaleInput`` and
          ``HighScaleInput``) numerically: at random parameter values,
          :math:`M_Z^2` must be an eigenvalue of the tree-level mass
          matrix of the neutral vector bosons, else a warning is
          printed.  VEVs that are neither set nor used by these
          settings, and gauge couplings other than the hypercharge and
          :math:`SU(2)_L` ones, are set to zero for the check, so that
          the mixing with a :math:`Z'` or the contributions of
          additional VEVs, which such formulas usually neglect, don't
          count.

In the low-scale constraint, the Yukawa couplings can also be built
from the fermion masses and mixing matrices of the SLHA input:
``upQuarksDRbar``, ``downQuarksDRbar``, ``downLeptonsDRbar`` and
``neutrinoDRbar`` are the diagonal matrices of the DR-bar masses (for
the neutrinos: the pole masses ``SMINPUTS`` 12, 14 and 8), and ``CKM``
and ``PMNS`` are the CKM and PMNS matrices of the input blocks
``VCKMIN`` and ``UPMNSIN``, in the PDG convention.  Example: the CKM
models (``model_files/CMSSMCKM/FlexibleSUSY.m.in``) and UMSSM, with
Dirac neutrinos (``W = Yv l.Hu.vR``)::

    {Yu, Sqrt[2] MatMul[upQuarksDRbar, CKM] / vu},
    {Yv, Sqrt[2] Tp[MatMul[neutrinoDRbar, Adj[PMNS]]] / vu},

If a real model parameter is set from ``CKM`` or ``PMNS``, the real
CKM or PMNS matrix is used: a phase delta of the input is replaced by 0
or pi (with a warning), and the Majorana phases are dropped.  To keep
the CP phase, make the Yukawa couplings complex (``RealParameters``,
as in CMSSMCKM).

The method to determine the weak mixing angle can be chosen by setting
the variable ``FSWeakMixingAngleInput`` to either ``Automatic``,
``FSFermiConstant`` or ``FSMassW``.  ``FSWeakMixingAngleInput`` is set to
``Automatic`` by default.

====================================== =======================================================
 Value of ``FSWeakMixingAngleInput``    Parameters from which weak mixing angle is determined  
====================================== =======================================================
 ``FSFermiConstant``                    :math:`G_F` and :math:`M_Z`                                
 ``FSMassW``                            :math:`M_W` and :math:`M_Z`                                
 ``Automatic`` (default) (recommended)  chose most precise method automatically                
====================================== =======================================================

With ``Automatic``, the weak mixing angle is calculated from
:math:`G_F` if FlexibleSUSY's :math:`\Delta r` calculation supports the
model, and otherwise from :math:`M_W`, with a warning during the code
generation that gives the reason.  :math:`\Delta r` needs, among other
things, the SM charged leptons and neutrinos as one field each, with at
least 3 generations, one W boson, and the SM-like VEV defined through the VEVs of the model
(in SARAH's ``parameters.m``, e.g. ``DependenceSPheno -> Sqrt[v1^2 +
v2^2]`` for the parameter with ``Description -> "EW-VEV"``).  Models
for which :math:`\Delta r` isn't possible should set ``FSMassW``
explicitly.

If the charged leptons or the neutrinos have more than 3 generations,
e.g. with vector-like leptons that mix with the SM leptons (the
electron and the muon are then the two lightest charged leptons),
:math:`\Delta r` includes the tree-level change of the W couplings of
the electron and the muon by the mixing, which changes the muon decay
amplitude, :math:`G_\mu = G_F^{(0)}\sqrt{R}` with

.. math::

   R = \frac{\sum_i \left(|g_L^{e\nu_i}|^2 + |g_R^{e\nu_i}|^2\right)
             \sum_j \left(|g_L^{\mu\nu_j}|^2 + |g_R^{\mu\nu_j}|^2\right)}
            {(g_2^2/2)^2} ,

summed over the neutrinos lighter than the muon.  The BSM vertex, box
and wave-function corrections of the muon decay in such models are
calculated with NPointFunctions if FeynArts and FormCalc are available
(see ``FSDeltaVBNPointFunctions`` below), and left out otherwise (a
warning is printed during the code generation).

The BSM vertex, box and wave-function corrections of the muon decay,
:math:`\delta_{\text{VB}}^{\text{BSM}}`, are calculated with analytic
expressions for loops with fermions and scalars (Eqs. (C.13)-(C.20) of
`hep-ph/9606211 <https://arxiv.org/abs/hep-ph/9606211>`_ for the MSSM).  These assume 3 charged leptons and 3
neutrinos, and one neutrino mass eigenstate for each charged lepton.
The variable ``FSDeltaVBNPointFunctions`` chooses to calculate them
with NPointFunctions instead, from the amplitudes of
:math:`\mu\,\nu_j \to \nu_k\, e` and the self-energies of the leptons
at zero external momenta, summed over the neutrinos lighter than the
muon, so that the result doesn't depend on the basis of the neutrinos:

========================================= =================================================================
 Value of ``FSDeltaVBNPointFunctions``     Calculation of :math:`\delta_{\text{VB}}^{\text{BSM}}`
========================================= =================================================================
 ``Automatic`` (default)                   NPointFunctions with more than 3 charged leptons or neutrinos
                                           (if FeynArts and FormCalc are available and the weak mixing
                                           angle isn't calculated from :math:`M_W`), analytic otherwise
 ``True``                                  NPointFunctions (needs FeynArts and FormCalc)
 ``False``                                 analytic
========================================= =================================================================

Both calculations leave out loops with vector bosons and Goldstone
bosons, and loops with SM fields only, which are part of the SM
corrections; with more than 3 generations the SM fields are the first 3.
NPointFunctions also leaves out the self-energies on the neutrino legs
that turn a light neutrino into a heavy one (suppressed by the
light-heavy mixing).
The boxes are normalized as in the analytic calculation, with
:math:`\hat{s}^2 \hat{c}^2 M_Z^2/(2\pi\hat{\alpha})` and the pole mass
:math:`M_Z`, so that both calculations give the same result where both
apply.

Example: Automatically chose most precise method to determine the weak
mixing angle::

    FSWeakMixingAngleInput = Automatic; (* recommended *)

.. note:: If ``FSWeakMixingAngleInput = FSMassW;`` is chosen,
          FlexibleSUSY looks for the definition of the weak mixing
          angle in the symbol ``SARAH`Weinberg``.  If
          ``SARAH`Weinberg`` is not defined, FlexibleSUSY uses the
          expression assigned to ``FSWeakMixingAngleExpr``, which is
          by default set to
          ``ArcSin[Sqrt[1-Mass[SARAH`VectorW]^2/Mass[SARAH`VectorZ]^2]]``.

_____________________________________________________________________

**Symbol**: ``SUSYScale``

**Default value**: *unset*

**Description**:

The scale of the susy-scale boundary condition, which is defined to be
between the low-scale and the high-scale.  This is the scale at which
the electroweak symmetry breaking conditions are imposed by default,
see \ref input_format.

Example: In the CMSSM the SUSY scale should be set to the geometric
average of the two stop masses.  This choice is achieved by the
following expression::

    SUSYScale = Sqrt[Product[M[Su[i]]^(Abs[ZU[i,3]]^2 + Abs[ZU[i,6]]^2), {i,6}]];

_____________________________________________________________________

**Symbol**: ``SUSYScaleFirstGuess``

**Default value**: *unset*

**Description**:

First guess of the SUSY scale.

Example: In the CMSSM a reasonable first guess for the SUSY scale can
be given by the following combination of the mSUGRA parameters::

    SUSYScaleFirstGuess = Sqrt[m0^2 + 4 m12^2];

_____________________________________________________________________

**Symbol**: ``SUSYScaleInput``

**Default value**: ``{}``

**Description**:

With the ``SUSYScaleInput`` variable boundary conditions at the SUSY
scale can be specified.  ``SUSYScaleInput`` is a list.  Please refer to
\ref input_format for details about the list format.

Example: In the NUTNMSSM ``SUSYScaleInput`` is given as follows::

    SUSYScaleInput = {
       {\[Lambda], LambdaInput},
       {\[Kappa], KappaInput},
       {vS, Sqrt[2] MuEff / LambdaInput}
    };

_____________________________________________________________________

**Symbol**: ``HighScale``

**Default value**: *unset*

**Description**:

This is the scale of the high-scale boundary condition.

Example: In the CMSSM the high-energy scale, :math:`M_X`, is given by
the equality of the gauge couplings :math:`g_1(M_X)` and :math:`g_2(M_X)`::

    HighScale = g1 == g2;

_____________________________________________________________________

**Symbol**: ``HighScaleFirstGuess``

**Default value**: *unset*

**Description**:

First guess of the high-energy scale.

Example: In the CMSSM a reasonable initial guess for the high-energy
scale is::

    HighScaleFirstGuess = 2.0 10^16;

_____________________________________________________________________

**Symbol**: ``HighScaleMinimum``

**Default value**: *unset*

**Description**:

Minimum value of the high-energy scale during the iteration.

Example: In the E6SSM the high-energy scale can vary a lot between the
iteration steps.  For this reason, it makes sense to use a minimum
high-energy scale in intermediate steps as::

    HighScaleMinimum = 1.0 10^4;

_____________________________________________________________________

**Symbol**: ``HighScaleMaximum``

**Default value**: *unset*

**Description**:

Maximum value of the high-energy scale during the iteration.

Example: In the E6SSM the high-energy scale can vary a lot between the
iteration steps.  For this reason, it makes sense to use a maximum
high-energy scale in intermediate steps as::

    HighScaleMaximum = 5.0 10^17;

_____________________________________________________________________

**Symbol**: ``HighScaleInput``

**Default value**: ``{}``

**Description**:

With the ``HighScaleInput`` variable boundary conditions at the
high-energy scale can be specified.  ``HighScaleInput`` is a list.
Please refer to \ref input_format for details about the list format.

Example: In the CMSSM ``HighScaleInput`` is set to the mSUGRA boundary
conditions::

    HighScaleInput = {
       {T[Ye], Azero Ye},
       {T[Yd], Azero Yd},
       {T[Yu], Azero Yu},
       {mHd2, m0^2},
       {mHu2, m0^2},
       {mq2, UNITMATRIX[3] m0^2},
       {ml2, UNITMATRIX[3] m0^2},
       {md2, UNITMATRIX[3] m0^2},
       {mu2, UNITMATRIX[3] m0^2},
       {me2, UNITMATRIX[3] m0^2},
       {MassB, m12},
       {MassWB,m12},
       {MassG, m12}
    };

_____________________________________________________________________

**Symbol**: ``InitialGuessAtLowScale``

**Default value**: ``{}``

**Description**:

With the ``InitialGuessAtLowScale`` variable initial values for the
model MS-bar/DR-bar parameters can be given at the low-energy scale
``LowScale``.

.. note:: ``InitialGuessAtLowScale`` is ignored if ``FlexibleEFTHiggs == True``

Example: In the CMSSM ``InitialGuessAtLowScale`` is given as follows::

    InitialGuessAtLowScale = {
       {vd, LowEnergyConstant[vev] Cos[ArcTan[TanBeta]]},
       {vu, LowEnergyConstant[vev] Sin[ArcTan[TanBeta]]},
       {Yu, Automatic},
       {Yd, Automatic},
       {Ye, Automatic}
    };

_____________________________________________________________________

**Symbol**: ``InitialGuessAtSUSYScale``

**Default value**: ``{}``

**Description**:

.. note:: ``InitialGuessAtSUSYScale`` is only used if ``FlexibleEFTHiggs == True``

With the ``InitialGuessAtSUSYScale`` variable initial values for the
model MS-bar/DR-bar parameters can be given at the SUSY scale
``SUSYScale``.

Example: In the MSSMEFTHiggs ``InitialGuessAtSUSYScale`` is given as follows::

    InitialGuessAtSUSYScale = {
        {Yu, Automatic},
        {Yd, Automatic},
        {Ye, Automatic}
        {MassB, Ms},
        {MassWB, Ms},
        {MassG, Ms},
        {mq2, UNITMATRIX[3] Ms^2},
        {mu2, UNITMATRIX[3] Ms^2},
        {md2, UNITMATRIX[3] Ms^2},
        {ml2, UNITMATRIX[3] Ms^2},
        {me2, UNITMATRIX[3] Ms^2},
        {\[Mu], Ms},
        {B[\[Mu]], Sqr[Ms]/(TanBeta + 1/TanBeta)},
        {T[Yu], Ms/TanBeta Yu},
        {T[Yd], Ms TanBeta Yd},
        {T[Ye], Ms TanBeta Ye},
        {T[Yu][3,3], (Ms/TanBeta + Xtt Ms) Yu[3,3]}
    };

_____________________________________________________________________

**Symbol**: ``InitialGuessAtHighScale``

**Default value**: ``{}``

**Description**:

With the ``InitialGuessAtHighScale`` variable initial values for the
model MS-bar/DR-bar parameters can be given at the high-energy scale
``HighScale``.

Example: In the CMSSM ``InitialGuessAtHighScale`` is given as
follows::

    InitialGuessAtHighScale = {
       {\[Mu]   , 1.0},
       {B[\[Mu]], 0.0}
    };

_____________________________________________________________________

**Symbol**: ``EWSBOutputParameters``

**Default value**: ``{}``

**Description**:

In the ``EWSBOutputParameters`` variable the model parameters must be
specified, which are fixed by the electroweak symmetry breaking (EWSB)
conditions, :math:`\partial V_\text{Higgs}/\partial v_i = 0`.  The
length of the ``EWSBOutputParameters`` list must be equal to the number
of EWSB conditions.

Example: In the CMSSM ``EWSBOutputParameters`` is given as follows::

    EWSBOutputParameters = { B[\[Mu]], \[Mu] };

The elements of the ``EWSBOutputParameters`` must be _real_ parameters.
In a model with complex parameters, as in the CMSSMCPV for example,
``EWSBOutputParameters`` is set to be::

    EWSBOutputParameters = { Re[B[\[Mu]]], Im[B[\[Mu]]], \[Mu] };

_____________________________________________________________________

**Symbol**: ``EWSBInitialGuess``

**Default value**: ``{}``

**Description**:

In the ``EWSBInitialGuess`` variable initial guesses for some or all
of the EWSB output parameters can be specified.

Example: In the VCMSSM ``EWSBInitialGuess`` is defined as::

    EWSBInitialGuess = {
       {TanBeta, vu / vd},
       {MuSq, \[Mu]^2}
    };

_____________________________________________________________________

**Symbol**: ``EWSBSubstitutions``

**Default value**: ``{}``

**Description**:

In the ``EWSBSubstitutions`` variable, substitutions for model
parameters in terms of other parameters can be given.
``EWSBSubstitutions`` should be a list of two-component lists, in which
the first element is the parameter to be substituted for, and the
second element is the expression to be substituted in its place.

Example: In the VCMSSM ``EWSBSubstitutions`` is defined as::

    EWSBSubstitutions = {
       {vd, vMSSM Cos[ArcTan[TanBeta]]},
       {vu, vMSSM Sin[ArcTan[TanBeta]]},
       {\[Mu], Sign[\[Mu]] Sqrt[MuSq]}
    };

_____________________________________________________________________

**Symbol**: ``FSSolveEWSBTreeLevelFor``

**Default value**: ``{}``

**Description**:

In the ``FSSolveEWSBTreeLevelFor`` variable the model parameters can be
specified, which are fixed by the tree-level electroweak symmetry
breaking (EWSB) conditions when the running (tree-level) masses are
calculated.  The length of the ``FSSolveEWSBTreeLevelFor`` list must be
either zero (default) or equal to the number of EWSB conditions.  If
``FSSolveEWSBTreeLevelFor`` is the empty list, then the temporary EWSB
output parameters are chosen automatically as follows:

- In SUSY models, by default the soft-breaking squared Higgs mass
  parameters are fixed by the tree-level EWSB equation temporarily
  when the running (tree-level) masses are calculated.

- In non-SUSY models, by default the parameters given in
  ``EWSBOutputParameters`` are fixed by the tree-level EWSB equation
  temporarily when the running (tree-level) masses are calculated.

_____________________________________________________________________

**Symbol**: ``FSEWSBSolvers``

**Default value**: ``{ FPIRelative, GSLHybridS, GSLBroyden }``

**Description**:

List of the numerical algorithms that solve the loop-corrected EWSB
conditions.  They are tried in the given order until one succeeds.

=============== ==========================================================
Symbol          Algorithm
=============== ==========================================================
``FPIRelative`` fixed-point iteration, stops when the relative change of
                the parameters is small enough
``FPIAbsolute`` fixed-point iteration, stops when the absolute change of
                the parameters is small enough
``FPITadpole``  fixed-point iteration, stops when the relative change of
                the parameters and the tadpoles are small enough
``GSLHybrid``   GSL's hybrid method
``GSLHybridS``  GSL's hybrid method with dynamic step size
``GSLBroyden``  GSL's Broyden method
``GSLNewton``   GSL's Newton method
=============== ==========================================================

The fixed-point iterations need an analytic solution of the tree-level
EWSB conditions (found by FlexibleSUSY or given in
``TreeLevelEWSBSolution``).  Without one, ``FPIRelative`` and
``FPIAbsolute`` are removed from the list with a warning.

Example: The E6SSM with the semi-analytic solver (``CSE6SSM``) uses
only one algorithm::

    FSEWSBSolvers = { GSLBroyden };

_____________________________________________________________________

**Symbol**: ``MatchingScaleInput``

**Default value**: ``{}``

**Description**:

.. note:: ``MatchingScaleInput`` is only used if ``FlexibleEFTHiggs == True``

In the ``MatchingScaleInput`` variable, relations between the parameters
of the full model and the Standard Model (the EFT) at the ``SUSYScale``
can be specified.

An important application is the relation between the vacuum
expectation values (VEVs) in a SUSY model and :math:`v` in the Standard
Model: In ``FlexibleEFTHiggs`` the running Yukawa couplings of the full
model are determined from a pole mass matching of the Standard Model
fermions (which need to be present in both models).  For this
determination the running VEVs of the full model must be known and
non-zero.  ``MatchingScaleInput`` allows the user for example to fix the
running VEVs of the full model as a function of the running SM-like
VEV :math:`v` in the full model.

Example: In the MSSM the vacuum expectation values :math:`v_u` and
:math:`v_d` are related to the MSSM SM-like VEV :math:`v = \sqrt{v_u^2 +
v_d^2}` as

.. math::

   v_u &= v \sin\beta , \\
   v_d &= v \cos\beta .

To fix :math:`v_u` and :math:`v_d` in the MSSM in this way,
``MatchingScaleInput`` can be used::

    MatchingScaleInput = {
        {vu, VEV Sin[ArcTan[TanBeta]]},
        {vd, VEV Cos[ArcTan[TanBeta]]}
    };

where ``TanBeta`` is an input parameter.  The symbol ``VEV`` is a
FlexibleSUSY constant which is assigned the value

.. math::

   \text{VEV} = \frac{2 m_Z}{\sqrt{g_Y^2 + g_2^2}} ,

where :math:`m_Z` is the running Z boson mass in the full model,
detetermined by requiring the equality of the Z boson pole masses of
the full model and the Standard Model.  :math:`g_Y` and :math:`g_2`
are the running gauge couplings of :math:`U(1)_Y` and :math:`SU(2)_L`
in the full model, respectively.  These two gauge couplings are
calculated using the 1-loop threshold correction for
:math:`\alpha_{\text{em}}` and the running weak mixing angle,
:math:`\cos\theta_W = m_W / m_Z`.  :math:`m_W` is the running W boson
mass in the full model, detetermined by requiring the equality of the
W boson pole masses of the full model and the Standard Model.

_____________________________________________________________________

**Symbols**: ``FSMSSMLimit``, ``FSGaugeLessLimit``, ``FSYukawaLessLimit``

**Default values**: ``{}``; :math:`g_1` and :math:`g_2` set to a small
number; all elements of ``Yu``, ``Yd`` and ``Ye`` except (3,3) set to 0

**Description**:

.. note:: These variables are only used if ``FlexibleEFTHiggs == True``
          and the 2- or 3-loop MSSM or NMSSM Higgs mass corrections are
          switched on (e.g. ``UseHiggs2LoopNMSSM``).

These corrections are known only in the limit of vanishing electroweak
gauge couplings and Yukawa couplings of the first two generations, and
in the NMSSM partly only in the MSSM limit.  In the 2- and 3-loop
matching of the quartic Higgs coupling the model is therefore evaluated
in these limits too.  The variables are lists of two-component lists
``{parameter, value}``, which define how the parameters of the model are
set in each limit: ``FSMSSMLimit`` is applied together with
``FSGaugeLessLimit``, and ``FSYukawaLessLimit`` on top of them.  The
symbol ``FSGaugeLess`` is a small number (:math:`10^{-10}`), which
avoids divisions by zero.

Example (``NMSSMEFTHiggs``)::

    FSMSSMLimit = {
       {\[Kappa], FSGaugeLess},
       {\[Lambda], FSGaugeLess},
       {vS, Sqrt[2] MuInput/FSGaugeLess},
       {T[\[Lambda]], ALambdaInput FSGaugeLess},
       {T[\[Kappa]], AKappaInput FSGaugeLess}
    };

If ``FSYukawaLessLimit`` is set, it replaces the default list, so it
must contain the Yukawa couplings as well as any other parameters, such
as the trilinear couplings ``T[Yu][1, 1]``.

Boundary condition format
`````````````````````````

The variables ``LowScaleInput``, ``SUSYScaleInput`` and ``HighScaleInput``
are lists which specify the boundary conditions for the running model
parameters at the corresponding scale.  The boundary conditions can be
expressed as follows.

Setting a running model parameter to a value or expression
''''''''''''''''''''''''''''''''''''''''''''''''''''''''''

A running model parameter can be assigned at the corresponding scale
to a fixed numerical value or a value which is the result of the
evaluation of an expression.  Such an assignment is made by a
two-component list, ``{p, v}``, where the first list element must be the
model parameter (``p`` in this case) and the second list element is a
numerical value or an expression.

Example: An example is the mSUGRA boundary condition in the CMSSM at
the GUT scale::

    HighScaleInput = {
       {T[Ye], Azero*Ye},
       {T[Yd], Azero*Yd},
       {T[Yu], Azero*Yu},
       {mHd2, m0^2},
       {mHu2, m0^2},
       {mq2, UNITMATRIX[3] m0^2},
       {ml2, UNITMATRIX[3] m0^2},
       {md2, UNITMATRIX[3] m0^2},
       {mu2, UNITMATRIX[3] m0^2},
       {me2, UNITMATRIX[3] m0^2},
       {MassB, m12},
       {MassWB,m12},
       {MassG, m12}
    };

The model parameters in the expression in the second list element are
running parameters at the corresponding scale.  I.e. the setting
``{T[Ye], Azero*Ye}`` means :math:`T_{y_e}(Q) := A_0 y_e(Q)`, where
:math:`Q` is the scale.

For matrix- or vector-valued assignments, the following convenient
symbols can be used in the second list element::

    UNITMATRIX[rows]              (* quadratic unit matrix with ``rows' rows *)
    UNITMATRIXCOMPLEX[rows]       (* complex quadratic unit matrix with ``rows' rows *)
    ZEROMATRIX[rows,cols]         (* zero matrix with ``rows' rows and ``cols' columns *)
    ZEROMATRIXCOMPLEX[rows,cols]  (* complex zero matrix with ``rows' rows and ``cols' columns *)
    ZEROVECTOR[rows]              (* zero vector with ``rows' rows *)
    ZEROVECTORCOMPLEX[rows]       (* complex zero vector with ``rows' rows *)

On the r.h.s. of the assignment it is possible to refer to a model
parameter, which is read from an SLHA input block.  These model
parameter input blocks are named after the model parameter output
blocks concatenated with an additionan "IN" (see the SLHA-2 standard,
arXiv:0801.0045, Section 4.1.3).  To refer to such an input model
parameter on the r.h.s. of an assignment one can either add an entry
in ``FSAuxiliaryParameterInfo`` or use the ``LHInput[p]`` symbol,
where ``p`` is the name of the model parameter.

Example::

    SUSYScaleFirstGuess = Sqrt[Sqrt[LHInput[mq2[3,3]] * LHInput[mu2[3,3]]]];
    
    SUSYScaleInput = {
       {mq2, 2 g2^2 LHInput[mq2]}
    };

Soft-breaking parameters in the super-CKM basis
"""""""""""""""""""""""""""""""""""""""""""""""

In models with flavour mixing of the quarks (or leptons), the SLHA-2
standard gives the soft-breaking squared masses and trilinear
couplings in the super-CKM (super-PMNS) basis, the basis where the
Yukawa couplings are diagonal and the CKM matrix is in the PDG
convention.  The SLHA output of FlexibleSUSY uses this basis.  The input,
however, is not rotated implicitly: ``LHInput[p]`` is the value of the
input block as given, so ``{mq2, LHInput[mq2]}`` sets ``mq2`` in the
interaction basis (in models without quark flavour mixing the two
bases coincide).  To read the input in the super-CKM basis, rotate it
to the interaction basis with
``SLHA[Z]``, where ``Z`` is one of the fermion mixing matrices ``ZDL``,
``ZDR``, ``ZUL``, ``ZUR``, ``ZEL`` and ``ZER`` (SARAH's names in the
MSSM).  ``SLHA[Z]`` is the mixing matrix of the SLHA output,
calculated from the Yukawa couplings at the scale of the boundary
condition, so that an SLHA output file read back as input gives the
same point.  In models with a 3x3 neutrino mixing matrix (e.g. ``ZVL``
of the Dirac neutrinos of UMSSM, ``UV`` of the Majorana neutrinos of
MSSMD5O), ``SLHA[ZVL]`` (``SLHA[UV]``) is the neutrino mixing matrix of
the super-PMNS basis: it diagonalizes the neutrino mass matrix of the
current parameters, and together with ``SLHA[ZEL]`` it gives the PMNS
matrix of the ``UPMNS`` output in the PDG convention
(``SLHA[ZEL] SLHA[ZVL]^+``), with the neutrino mass eigenstates in the
order of their masses.  The charged lepton matrices ``SLHA[ZEL]`` and
``SLHA[ZER]`` are rephased accordingly.  For Dirac neutrinos,
``SLHA[ZVR]`` is the mixing matrix of the right-handed neutrinos, with
the same phases as ``SLHA[ZVL]``, so that the neutrino mass matrix
:math:`\frac{v_u}{\sqrt{2}} Y_\nu` is
``MatMul[Tp[SLHA[ZVL]], diag(m), SLHA[ZVR]]`` with positive masses.
Neutrino mixing matrices larger than 3x3 aren't available as
``SLHA[]``.  The mixing matrices are calculated from the
parameters before the boundary condition is applied, so a boundary
condition that sets the Yukawa couplings and uses ``SLHA[]`` rotates
with the mixing of the previous Yukawa couplings.  Example (from ``model_files/CMSSMCKM/FlexibleSUSY.m.in``)::

    HighScaleInput = {
       {T[Yd], MatMul[Tp[SLHA[ZDR]], LHInput[T[Yd]], SLHA[ZDL]]},
       {mq2, MatMul[Adj[SLHA[ZDL]], LHInput[mq2], SLHA[ZDL]]},
       {md2, MatMul[Tp[SLHA[ZDR]], LHInput[md2], Conj[SLHA[ZDR]]]},
       ...
    };

The mixing matrices without ``SLHA[]`` (``ZDL`` etc.) are those of the
last calculation of the DR-bar masses, possibly at another scale, and
their phases are those of the diagonalization, so they must not be used
for this purpose.

It is also possible to access the :math:`\beta` functions on the
r.h.s. of an assignment using the ``BETA`` head: ``BETA[p]``
represents the :math:`\beta` function of the parameter ``p`` using the
loop level given in the SLHA input.  ``BETA[l,p]`` represents the
``l``-loop :math:`\beta` function of the parameter ``p``.

Example::

    HighScaleInput = {
        {\[Lambda], BETA[g1] + BETA[g2] + BETA[1,Yu][3,3]}
    };

Temporary parameter re-definitions
''''''''''''''''''''''''''''''''''

Since FlexibleSUSY 1.4.0, the user can perform a temporary parameter
definition to be used in the boundary conditions using the
``FSTemporary[]`` head.

If a parameter ``p`` set in a boundary conditions in the form
``FSTemporary[p,<expr>]``, the following happens: Immediately after the RG
running the value of the parameter is saved locally.  Afterwards, the
parameter is assigned to ``<expr>``.  Now, all further boundary
conditions are imposed and calculations are performed (calculation of
running masses, solution of the EWSB conditions, etc.).  Finally, the
parameter ``p`` is restored to the locally saved value.

Example in ``U1xMSSM3G``: Temporarily rotate the gauge couplings to the
triangular basis::

    g1T  = (g1*gX - g1X*gX1)/Sqrt[gX^2 + gX1^2];
    gXT  = Sqrt[gX^2 + gX1^2];
    g1XT = (g1X*gX + g1*gX1)/Sqrt[gX^2 + gX1^2];
    
    SUSYScaleInput = {
        {FSTemporary[g1], g1T},
        {FSTemporary[gX], gXT},
        {FSTemporary[g1X], g1XT},
        {FSTemporary[gX1], 0},
        {xS, vSInput},
        {x2, Sqrt[4*MZpInput^2 - gX^2*(vu^2 + vd^2)]/(2*gX*Sqrt[1 + TanBetaX^2])},
        {x1, (TanBetaX*Sqrt[4*MZpInput^2 - gX^2*(vu^2 + vd^2)])/(2*gX*Sqrt[1 + TanBetaX^2])},
        {L[lw], 0},
        FSSolveEWSBFor[{mHd2, mHu2, mC12, lw, mS2}]
    };

In this example the gauge couplings, defined in the triangular basis,
are used in every calculation performed at the SUSY scale.  This
includes the calculation of ``x1`` and ``x2`` as well as solving the EWSB
conditions.

Imposing the electroweak symmetry breaking conditions
'''''''''''''''''''''''''''''''''''''''''''''''''''''

The scale, at which the electroweak symmetry breaking (EWSB)
conditions are imposed can be specified by adding
``FSSolveEWSBFor[parameters]`` to the corresponding boundary condition.
The argument ``parameters`` must be the list of model parameters which
are fixed by the electroweak symmetry breaking conditions.

Example: Impose the EWSB conditions at the low-energy scale::

    LowScaleInput = {
       FSSolveEWSBFor[EWSBOutputParameters]
    };

If ``FSSolveEWSBFor[EWSBOutputParameters]`` is not given in any boundary
condition, then it is added to ``SUSYScaleInput``.  This implies, that
by default, the EWSB conditions are imposed at the scale ``SUSYScale``.

In some models FlexibleSUSY cannot solve the EWSB conditions for the
desired parameter(s) given in ``EWSBOutputParameters``. In this case
one can implement the solution of the EWSB conditions by hand in the
FlexibleSUSY model file using the variable ``TreeLevelEWSBSolution``.
The variable ``TreeLevelEWSBSolution`` must be a list. The list
elements are two-component lists, where the first entry is the symbol
of the parameter to be fixed, and the second entry is the expression
used to fix the value of the parameter::

    TreeLevelEWSBSolution = {
       {<parameter-1>, <expression-1>},
       {<parameter-2>, <expression-2>},
       ...
    };

Example: (``CMSSMSemiAnalytic``)::

    TreeLevelEWSBSolution = {
       {m0Sq, ((mHd2Coeff2 vd^2 - mHu2Coeff2 vu^2) m12^2
               + (mHd2Coeff3 vd^2 - mHu2Coeff3 vu^2) m12 Azero
               + (mHd2Coeff4 vd^2 - mHu2Coeff4 vu^2) Azero^2
               + (Abs[\[Mu]]^2 + (g2^2 + GUTNormalization[g1]^2 g1^2)
                  ( vd^2 + vu^2) / 8) (vd^2 - vu^2)
               - vd tadpole[1] + vu tadpole[2])
               / (mHu2Coeff1 vu^2 - mHd2Coeff1 vd^2)},
       {BMu0, vd vu ((mHd2Coeff1 + mHu2Coeff1) m0Sq
                     + (mHd2Coeff2 + mHu2Coeff2) m12^2
                     + (mHd2Coeff3 + mHu2Coeff3) m12 Azero
                     + (mHd2Coeff4 + mHu2Coeff4) Azero^2 + 2 Abs[\[Mu]]^2
                     - tadpole[1] / vd - tadpole[2] / vu)
              / (BMuCoeff1 (vd^2 + vu^2)) - BMuCoeff2 MuBV m12 / BMuCoeff1
              - BMuCoeff3 MuBV Azero / BMuCoeff1}
    };

Note: To express the tadpole loop expressions the symbol
``tadpole[n]`` can be used, where ``n`` is a positive integer (``n > 0``)
enumerating the tadpole expressions. The order of the enumeration
refers to the order of the list ``DEFINITION[EWSB][VEVs]`` in the
SARAH model file.

Note: The code generation checks the solution numerically: it
evaluates it at random real parameter values (including the tadpoles),
in the given order, and inserts it into the tree-level EWSB equations.
If they aren't solved, a warning is printed.  Typical errors are a
wrong normalization of the hypercharge coupling (FlexibleSUSY uses the
GUT-normalized ``g1``) and wrong signs of the tadpole terms.  Solutions
that can't be evaluated at random values (e.g. ``Which[]`` depending on
an input parameter) are not checked.

Note: If the EWSB conditions are quadratic in a parameter ``p``, its
solution can select one of the two roots with an input parameter
``Sign[p]``, in the form ``p -> c + Sign[p] k Sqrt[X]``, where ``c``
and ``k`` don't depend on the EWSB output parameters (example:
``SMSSM``, where ``Sign[\[Mu]]`` is the sign of the effective mu
parameter).  The tree-level solution is only used by the fixed-point
iteration; the other EWSB solvers (root finders) then search for
``p = c + Sign[p] Sign(k) |x - c|``, so that they find the root
selected by ``Sign[p]`` too.  If ``Sign[p]`` appears in the solution
for ``p`` in another form, a warning is printed during code generation
and the root finders can find either root.

Automatic input of unspecified model parameters
'''''''''''''''''''''''''''''''''''''''''''''''

In low-energy models (models where ``OnlyLowEnergyFlexibleSUSY ===
True``) parameters, which are _not_ set in any boundary condition are
automatically input at the ``SUSYScale``.  The values of these
parameters are automatically read from the corresponding SLHA input
blocks.

To disable the automatic input of unspecified parameters, set::

    AutomaticInputAtMSUSY = False;   (* default: True *)

Sub-iterations
''''''''''''''

It is possible to fix model parameters at a scale by performing an
iteration.  Two kinds of iterations are supported:

Minimization
""""""""""""

Model parameters can be fixed by requiring that a function is minimal.
The parameters to be fixed and the function to be minimized must be
specified by the symbol ``FSMinimize[parameters, f]``, where
``parameters`` is the list of parameters to be fixed and ``f`` is the
scalar function to be minimized.

Example::

    SUSYScaleInput = {
       FSMinimize[{vd,vu}, (LowEnergyConstant[MZ] - Pole[M[VZ]])^2 / STANDARDDEVIATION[MZ]^2
                         + (LowEnergyConstant[MH] - Pole[M[hh[1]]])^2 / STANDARDDEVIATION[MH]^2]
    };

Root finding
""""""""""""

Model parameters can be fixed by requiring that a function is zero.
The parameters to be fixed and the function whose zero should be found
must be specified by the symbol ``FSFindRoot[parameters, f]``, where
``parameters`` is the list of parameters to be fixed and ``f`` is the
vector-valued function to be zero.

Example::

    SUSYScaleInput = {
       FSFindRoot[{vd,vu}, {LowEnergyConstant[MZ] - Pole[M[VZ]], LowEnergyConstant[MH] - Pole[M[hh[1]]]}]
    };

Convergence tester
------------------

FlexibleSUSY solves the given boundary value problem (BVP) by running
to each scale and imposing the corresponding boundary conditions until
a convergent solution has been found.

The convergence criterion can be customized using the
``FSConvergenceCheck`` variable.  The default is::

    FSConvergenceCheck = Automatic; (* default *)

If ``FSConvergenceCheck`` is set to ``Automatic``, then the following
convergence criteria are used:

- In SUSY models the BVP solver stops if the maximum number of
  iterations has been reached (``FlexibleSUSY[1]``, see `SLHA input
  file`_ or the maximum relative difference of the DR-bar masses of
  the SUSY particles at the SUSY scale between two successive
  iterations is less than the precision goal (``FlexibleSUSY[0]``, see
  `SLHA input file`_).

- In non-SUSY models the BVP solver stops if the maximum number of
  iterations has been reached (``FlexibleSUSY[1]``, see `SLHA input
  file`_ or the maximum relative difference of all MS-bar masses of
  the model at the SUSY scale between two successive iterations is
  less than the precision goal (``FlexibleSUSY[0]``, see `SLHA input
  file`_).

- In both cases the Yukawa matrices (``Yu``, ``Yd``, ``Ye``) must
  converge as well: their relative change in the Frobenius norm,
  :math:`|Y_\text{new} - Y_\text{old}| / |Y_\text{old}|`, must be less
  than the precision goal.  The masses don't depend on the flavour
  structure of the Yukawa matrices (the quark and lepton mixing), which
  can converge more slowly, e.g. through tan(beta)-enhanced
  flavour-violating threshold corrections, and the flavour observables
  depend on it.

To create a custom convergence tester, the ``FSConvergenceCheck``
variable must be set to a list containing the running masses and/or
running parameters to be compared between two successive iterations.
The BVP solver stops if the maximum number of iterations has been
reached (``FlexibleSUSY[1]``) or the maximum relative difference of all
running masses and/or parameters given in the ``FSConvergenceCheck``
list at the SUSY scale between two successive iterations is less than
the precision goal (``FlexibleSUSY[0]``).

Example: In the following MSSM example the running masses of all
massive particles as well as the running parameters ``g1, g2, g3, Yu,
Yd[3,3], Ye, B[\[Mu]], \[Mu]`` are tested for convergence.
::

    FSConvergenceCheck = {
        M[hh], M[Ah], M[Hpm],
        M[Su], M[Sd], M[Se],
        M[Chi], M[Cha], M[Glu],
        M[Fu], M[Fd], M[Fe],
        M[VZ], M[VWm],
        g1, g2, g3, Yu, Yd[3,3], Ye, B[\[Mu]], \[Mu]
    };

.. note:: For matrix- or vector-valued parameters every component is
          used in the convergence test, if the matrix/vector indices
          are omitted.

The semi-analytic solver contains an inner two-scale iteration, which
determines the parameters that don't depend on the semi-analytic
solutions.  Its convergence criterion is set in the same way with the
variable ``SemiAnalyticSolverInnerConvergenceCheck``.  With the default
``Automatic``, all model parameters are compared that have no
semi-analytic solution (in SUSY models the gauge and Yukawa couplings,
the other superpotential parameters and the VEVs, as far as they aren't
fixed by the EWSB conditions).

Example (``munuSSMSemiAnalytic``)::

    SemiAnalyticSolverInnerConvergenceCheck = {
        g1, g2, g3, vd, vL, vR, vu, Yd, Ye[1,1], Ye[2,2], Ye[3,3],
        Yu, Yv, \[Kappa], \[Lambda]
    };


Renormalization group equations (RGEs)
--------------------------------------

The loop order of the RGEs to be used can be selected in the model
file using the ``FSRGELoopOrder`` variable: By setting ``FSRGELoopOrder =
0;`` no RGEs will be generated by SARAH.  By setting ``FSRGELoopOrder =
1;`` only one-loop RGEs will be generated by SARAH.  By setting
``FSRGELoopOrder = 2;`` the two-loop RGEs will be generated by SARAH
(this is the default).

Example::

    FSRGELoopOrder = 2; (* generate two-loop RGEs using SARAH *)

The generated beta functions are simplified before they are written to
C++.  ``FSSimplifyBetaFunctionsTimeConstraint`` (default: ``120``) is
the time limit in seconds for the simplification of each expression;
if it is exceeded, the expression is used as it is.  A small value
shortens the code generation of models with very long beta functions.

Example (``LeptoSplitMSSM``)::

    FSSimplifyBetaFunctionsTimeConstraint = 2;

Perturbativity
--------------

At ``HighScale`` FlexibleSUSY checks that the dimensionless model
parameters are perturbative.  If the absolute value of one of them is
larger than ``FSPerturbativityThreshold``, the parameter point gets the
problem "non-perturbative".  Models with ``OnlyLowEnergyFlexibleSUSY =
True`` have no high scale, so they don't do this check.  The default is
:math:`\sqrt{4\pi}`::

    FSPerturbativityThreshold = N[Sqrt[4 Pi]];

``FSCheckPerturbativityOfDimensionlessParameters = False`` switches the
check off (default: ``True``).

Pole masses
-----------

In order to tune the spectrum generator for speed, the precision of
the pole mass calculation can be selected for each particle.  There
are three different pole mass calculation algorithms available:
``LowPrecision``, ``MediumPrecision`` and ``HighPrecision``.  Please
refer to Section 6.5 of Ref. [1406.2319]_ for details.

By default, the pole masses of all particles are calculated with
``MediumPrecision``.  We recommend ``HighPrecision`` for the CP-even,
CP-odd and charged Higgs bosons, as in most shipped models, in order to
include some momentum-dependent 2-loop corrections.

Example::

    DefaultPoleMassPrecision = MediumPrecision;
    HighPoleMassPrecision    = {hh, Ah, Hpm};
    MediumPoleMassPrecision  = {};
    LowPoleMassPrecision     = {};

Lightest supersymmetric particle (LSP)
--------------------------------------

FlexibleSUSY can generate the helper function ``get_lsp()``, which
returns the mass of the lightest supersymmetric particle (LSP) as well
as the particle type.  The particles which are candidates for being an
LSP must be specified in the ``PotentialLSPParticles`` variable.

Example: In the MSSM the lightest supersymmetric particles might be::

    PotentialLSPParticles = { Chi, Sv, Su, Sd, Se, Cha, Glu };

User-defined replacement rules
------------------------------

User-defined replacement rules can be applied to the beta functions,
self-energies/ tadpoles and vertices.  The rules are specified by the
``FSBetaFunctionRules``, ``FSSelfEnergyRules`` and ``FSVertexRules``
variables, respectively.

Example: Set the gauge couplings ``g1`` and ``g2`` to zero in all 1-loop,
2-loop and 3-loop beta functions::

    FSBetaFunctionRules = {
        {g1 -> 0, g2 -> 0}, (* applied to 1L beta functions *)
        {g1 -> 0, g2 -> 0}, (* applied to 2L beta functions *)
        {g1 -> 0, g2 -> 0}  (* applied to 3L beta functions *)
    };

Example: Set the mass of the Z boson and the corresponding ghost field
to zero in the 1-loop self-energies/ tadpoles::

    FSSelfEnergyRules = {
        { (Mass|Mass2)[VZ|gZ] -> 0 } (* applied to 1L self-energies/tadpoles *)
    };

Example: Set the gauge couplings ``g1`` and ``g2`` to zero in all
vertices::

    FSVertexRules = {
        g1 -> 0,
        g2 -> 0
    };

Observables
-----------

FlexibleSUSY can calculate various observables.  To enable the
calculation of a specific observable, the corresponding symbol must be
added to an extra SLHA output block, see `Output blocks`_ .  The
observables are checked at the start of the code generation: an
unknown observable (e.g. a misspelt or removed one), an observable
without the ``FlexibleSUSYObservable``` context, one with arguments of
the wrong form, or one with a field or generation index that the model
doesn't have stops the code generation with an error message.  In the
following the supported observables are listed.  A field with several
generations is given with its generation index, counted from 1, e.g.
``Fe[2]`` for the muon in the MSSM; a field with a single generation
(e.g. ``Fm`` in the MSSMNoFV) without one.

.. note:: The effective Higgs couplings to two photons or gluons
          (``CpHiggsPhotonPhoton``, ``CpHiggsGluonGluon``, ...) were
          removed in version 2.6.0, as FlexibleDecay calculates them
          (see `FlexibleDecay <observables/FlexibleDecay.rst>`_).
          ``aMuon`` and ``aMuonUncertainty`` were replaced by
          ``AMM[f]`` and ``AMMUncertainty[f]``.

BSM contributions to anomalous magnetic moments
```````````````````````````````````````````````

FlexibleSUSY can calculate the BSM contributions to the anomalous
magnetic moment :math:`a_f = (g_f-2)/2` of a fermion :math:`f` at the
1-loop level, including the leading 2-loop QED logarithmic corrections.

=================================== =============================================
 Observable                          Symbol
=================================== =============================================
 :math:`a_f^{\text{BSM}}`            ``FlexibleSUSYObservable`AMM[f]``
 :math:`\Delta a_f^{\text{BSM}}`     ``FlexibleSUSYObservable`AMMUncertainty[f]``
=================================== =============================================

:math:`\Delta a_f^{\text{BSM}}` is obtained by varying the
renormalization scale by a factor 2.  It therefore represents a
*lower* bound of the theoretical uncertainty.

Example (muon in the MSSM)::

    ExtraSLHAOutputBlocks = {
       {FlexibleSUSYLowEnergy,
               {{21, FlexibleSUSYObservable`AMM[Fe[2]]},
                {22, FlexibleSUSYObservable`AMMUncertainty[Fe[2]]} } }
    };

MSSM and 2HDM contributions to the anomalous magnetic moment of the muon with GM2Calc
`````````````````````````````````````````````````````````````````````````````````````

FlexibleSUSY contains an interface to GM2Calc_, which can be used to
calculate the BSM contributions to the anomalous magnetic moment of
the muon, :math:`a_\mu^{\text{BSM}}`, in the MSSM and in the
two-Higgs-doublet model (2HDM) [2110.13238]_.  In the MSSM, GM2Calc
calculates them at the 1-loop level, takes all known 2-loop
contributions into account and performs a resummation of
:math:`\tan\beta`-enhanced contributions.  In the 2HDM it takes the 1-
and 2-loop contributions into account.

.. note:: In the MSSM, GM2Calc is restricted to CP conservation and no
          sfermion flavour violation.  Thus, the GM2Calc interface in
          FlexibleSUSY can only be used for MSSM models with CP and
          sfermion flavour conservation.

=================================== ====================================================
 Observable                          Symbol
=================================== ====================================================
 :math:`a_\mu^{\text{BSM}}`          ``FlexibleSUSYObservable`aMuonGM2Calc``
 :math:`\Delta a_\mu^{\text{BSM}}`   ``FlexibleSUSYObservable`aMuonGM2CalcUncertainty``
=================================== ====================================================

Example::

    ExtraSLHAOutputBlocks = {
       {FlexibleSUSYLowEnergy,
               {{2, FlexibleSUSYObservable`aMuonGM2Calc},
                {3, FlexibleSUSYObservable`aMuonGM2CalcUncertainty} } }
    };

In the MSSM the parameters are passed to GM2Calc automatically.  In the
2HDM the variable ``FSGM2CalcInput`` relates the input parameters of
GM2Calc (gauge basis, in the conventions of [2110.13238]_) to those of
the model.  All entries must be given.

Example (``THDMII``)::

    FSGM2CalcInput = {
        yukawaType -> 2,
        lambda1 -> 2 Lambda1,
        lambda2 -> 2 Lambda2,
        lambda3 -> Lambda3,
        lambda4 -> Lambda4,
        lambda5 -> Lambda5,
        lambda6 -> Lambda6,
        lambda7 -> Lambda7,
        tanBeta -> v2 / v1,
        m122 -> M122,
        zetau -> 0,
        zetad -> 0,
        zetal -> 0,
        deltau -> ZEROMATRIX[3,3],
        deltad -> ZEROMATRIX[3,3],
        deltal -> ZEROMATRIX[3,3],
        piu -> ZEROMATRIX[3,3],
        pid -> ZEROMATRIX[3,3],
        pil -> ZEROMATRIX[3,3]
    };

``yukawaType`` is 1 (type I), 2 (type II), 3 (type X), 4 (type Y), 5
(flavour-aligned) or 6 (general).  ``zetau``, ``zetad`` and ``zetal``
are only used for type 5, ``piu``, ``pid`` and ``pil`` only for type 6,
and ``deltau``, ``deltad`` and ``deltal`` for all types except 6.  The
factor 2 in ``lambda1`` and ``lambda2`` converts from the normalization
of the quartic couplings in this SARAH model.

BSM contributions to the electric dipole moment (EDM)
`````````````````````````````````````````````````````

FlexibleSUSY can calculate the BSM contributions to the electric
dipole moments (EDM) of fermions at the 1-loop level in models with
complex parameters.  For colourless fermions (leptons) the EDM includes
the leading-logarithmic QED correction
:math:`1 - \frac{4\alpha Q_f^2}{\pi}\ln\frac{M}{m_f}`, with
:math:`M` the mass of the lightest electrically charged BSM particle,
as :math:`a_f^{\text{BSM}}` and ``BrLToLGamma`` (about -14% for the
electron EDM for :math:`M` of a few hundred GeV); the EDMs of quarks
don't include it.  The following table lists the Mathematica symbols
to enable the calculation of the EDM :math:`d_f^{\text{BSM}}` of the
fermion :math:`f`.

=================================== ====================================================
 Observable                          Symbol
=================================== ====================================================
 :math:`d_f^{\text{BSM}}`            ``FlexibleSUSYObservable`EDM[f]``
=================================== ====================================================

Example: To calculate the EDMs of the electron, muon and tau lepton in
the CP-violating MSSM, add the following to the FlexibleSUSY model file::

    ExtraSLHAOutputBlocks = {
       {FlexibleSUSYLowEnergy,
               {{23, FlexibleSUSYObservable`EDM[Fe[1]]},
                {24, FlexibleSUSYObservable`EDM[Fe[2]]},
                {25, FlexibleSUSYObservable`EDM[Fe[3]]} } }
    };

Lepton flavour violation
````````````````````````

=========================================================== ====================================================================
 Observable                                                  Symbol
=========================================================== ====================================================================
 :math:`\text{BR}(l_i \to l_j \gamma)`                       ``FlexibleSUSYObservable`BrLToLGamma[Fe, i -> j]``, or
                                                             ``FlexibleSUSYObservable`BrLToLGamma[Fe[i] -> {Fe[j], VP}]``
 :math:`\text{BR}(l_i \to l_j l_k \bar{l}_k)`                ``FlexibleSUSYObservable`BrLTo3L[Fe, i -> {j, k, k}, contr, n]``
 :math:`l_i \to l_j` conversion rate in the nucleus ``N``    ``FlexibleSUSYObservable`LToLConversion[Fe, i -> j, N, contr, n]``
=========================================================== ====================================================================

``Fe`` stands for the charged leptons of the model and ``VP`` for the
photon.  ``n`` is the loop order (0 or 1), ``contr`` the contributions
included: ``All``, ``NoScalars`` or ``Penguins``.  The supported nuclei
``N`` are ``Al``, ``Au`` and ``Ti``.  ``BrLTo3L`` and
``LToLConversion`` need FeynArts and FormCalc; without them they are
left out with a warning.  At one loop they include the photon and Z
penguins and the boxes, also those with W and Z bosons in the loop
(Feynman gauge), which dominate when the lepton flavour violation comes
from neutrino mixing; boxes with a photon or gluon in the loop are left
out.  The result at one loop is the one-loop amplitude alone, without
the tree-level one.  In models with lepton flavour violation at tree
level (e.g. leptoquarks contributing to the conversion), the one-loop
penguins and boxes are therefore only a part of the one-loop corrections
to the tree-level amplitude: the vertex corrections and self-energies of
the tree-level couplings and the boxes with a photon or gluon are
missing, so the boxes with W and Z bosons are an incomplete,
gauge-dependent set there.

``BrLToLGamma`` includes the leading-logarithmic QED correction to the
dipole operator between the mass :math:`M` of the lightest electrically
charged BSM particle and the mass :math:`m_{l_i}` of the decaying
lepton, the same as in :math:`a_f^{\text{BSM}}`: the amplitude is
multiplied by :math:`1 - \frac{4\alpha}{\pi}\ln\frac{M}{m_{l_i}}`,
which lowers the branching ratio by about 8-18% for :math:`M` between
200 GeV and 1 TeV.  In models without electrically charged BSM particles the
factor is 1.

``BrLTo3L`` runs its coefficients from the scale of the model down to
the mass of the decaying lepton in the weak effective theory below the
electroweak scale (WET).  The dipoles and the four-lepton coefficients
are matched to the operator basis of the WCxf/JMS convention
(arXiv:1709.04486) and run with the one-loop QED and QCD anomalous
dimensions of arXiv:1711.05270 (as in the Python package ``wilson``):
with QED and QCD down to the larger of the lepton mass and 1 GeV, with
the b and c quarks decoupled at their masses, and below 1 GeV with QED
alone.  The running mixes the four-lepton operators into the dipoles
through lepton loops and changes the vector coefficients by a few
percent.  Where the dipole contributes much, the BR is lowered by about
10-25% (the leading QED logarithm of the dipole, and :math:`\alpha` at
the lepton mass instead of the scale of the model), e.g. by 20% at the
point of ``test_MSSM_lfv_reference``.
Only operators of leptons are matched, so the mixing of four-fermion
operators with quarks into the leptonic ones is left out.  The QED
logarithm of each step is the exact :math:`\ln(\mu_1/\mu_2)`, while
``wilson`` counts it with the running of :math:`\alpha_s`; the two
differ by an effect of next-to-leading-logarithmic order, about 1% in
:math:`\text{BR}(\mu \to e \gamma)`.  The Wilson coefficients written
to the output (block ``FWCOEF``) are those at the scale of the model.

When ``BrLTo3L`` is calculated in the model for the same leptons (it
needs FeynArts and FormCalc), ``BrLToLGamma`` runs its dipoles together
with the four-lepton coefficients in the same way, instead of the
leading-logarithmic factor above, which the running includes.  Without
``BrLTo3L``, ``BrLToLGamma`` keeps the factor.  ``LToLConversion``
isn't run yet.

Example (MSSM)::

    ExtraSLHAOutputBlocks = {
       {FlexibleSUSYLowEnergy,
               {{26, FlexibleSUSYObservable`BrLToLGamma[Fe, 2 -> 1]},
                {31, FlexibleSUSYObservable`BrLTo3L[Fe, 2 -> {1, 1, 1}, All, 1]},
                {41, FlexibleSUSYObservable`LToLConversion[Fe, 2 -> 1, Al, All, 1]} } }
    };

:math:`b \to s \gamma`
``````````````````````

``FlexibleSUSYObservable`bsgamma`` calculates the Wilson coefficients
:math:`C_7` and :math:`C_8` of :math:`b \to s \gamma`, see
`b-physics <observables/b_physics.rst>`_.


Decays
------

The decays (FlexibleDecay) are configured with
:code:`FSCalculateDecays` (default :code:`False`), the decaying particles
:code:`FSDecayParticles` and the tree-level three-body decays
:code:`FSEnableThreeBodyDecays` (default :code:`True`; :code:`False` or a
list of fermions and scalars, e.g. :code:`{Chi, Cha, Glu}`).  See
`FlexibleDecay <observables/FlexibleDecay.rst>`_.

Unitarity constraints
---------------------

With ``FSUnitarityConstraints = True`` (default) FlexibleSUSY generates
the calculation of the tree-level unitarity constraints in the limit of
infinite scattering energy, written to the SLHA output block
``FlexibleSUSYUnitarity``.  It requires SARAH 4.13.0 or newer and is
switched off with a warning for older versions.  In models with many
scalars it takes a large part of the code generation time; ``False``
switches it off.  See `Unitarity constraints
<observables/unitarity.rst>`__.

Output blocks
-------------

The user can define additional SLHA output blocks.  These additional
blocks must be defined in the FlexibleSUSY model file using the
``ExtraSLHAOutputBlocks`` variable.  The ``ExtraSLHAOutputBlocks``
variable is a nested list of the following form::

    ExtraSLHAOutputBlocks = {
       {<blockname>, [<scale>,]
          {{<index>, <expression>},
           {<index>, <expression>},
           {<index>, <expression>}}
       },
       ...
    };

``<blockname>`` is the name of the output block.

Optionally, the renormalization scale can be added to the block head.
``NoScale`` (default) specifies that the block head should have no
scale.  ``CurrentScale`` specifies that the scale written in the block
head should be the current scale of the model.  Otherwise, ``<scale>``
can be numeric value.

The fields inside the block are specified in form of a list of
2-component lists, where the first entry is an integer number
representing the field index.  The second entry is an expression to be
evaluated and whose numeric result is written to the field value.
Blocks of matrices and rank-3 tensors have two or three indices per
entry (``{i, j, <expression>}``, ``{i, j, k, <expression>}``), and a
block with a single number has the entry ``{<expression>}``.

Example: In the MSSM mode file the following additional output blocks
are defined::

    ExtraSLHAOutputBlocks = {
       {FlexibleSUSYOutput, NoScale,
               {{0, Hold[HighScale]},
                {1, Hold[SUSYScale]},
                {2, Hold[LowScale]} } },
       {FlexibleSUSYLowEnergy,
               {{21, FlexibleSUSYObservable`AMM[Fe[2]]} } },
       {ALPHA, NoScale,
               {{ArcSin[Pole[ZH[2,2]]]}}},
       {HMIX , {{1, \[Mu]},
                {2, vu / vd},
                {3, Sqrt[vu^2 + vd^2]},
                {4, M[Ah[2]]^2},
                {101, B[\[Mu]]},
                {102, vd},
                {103, vu} } },
       {Au,    {{1, 1, T[Yu][1,1] / Yu[1,1]},
                {2, 2, T[Yu][2,2] / Yu[2,2]},
                {3, 3, T[Yu][3,3] / Yu[3,3]} } },
       {Ad,    {{1, 1, T[Yd][1,1] / Yd[1,1]},
                {2, 2, T[Yd][2,2] / Yd[2,2]},
                {3, 3, T[Yd][3,3] / Yd[3,3]} } },
       {Ae,    {{1, 1, T[Ye][1,1] / Ye[1,1]},
                {2, 2, T[Ye][2,2] / Ye[2,2]},
                {3, 3, T[Ye][3,3] / Ye[3,3]} } },
       {MSOFT, {{1, MassB},
                {2, MassWB},
                {3, MassG},
                {21, mHd2},
                {22, mHu2},
                {31, SignedAbsSqrt[ml2[1,1]]},
                {32, SignedAbsSqrt[ml2[2,2]]},
                {33, SignedAbsSqrt[ml2[3,3]]},
                {34, SignedAbsSqrt[me2[1,1]]},
                {35, SignedAbsSqrt[me2[2,2]]},
                {36, SignedAbsSqrt[me2[3,3]]},
                {41, SignedAbsSqrt[mq2[1,1]]},
                {42, SignedAbsSqrt[mq2[2,2]]},
                {43, SignedAbsSqrt[mq2[3,3]]},
                {44, SignedAbsSqrt[mu2[1,1]]},
                {45, SignedAbsSqrt[mu2[2,2]]},
                {46, SignedAbsSqrt[mu2[3,3]]},
                {47, SignedAbsSqrt[md2[1,1]]},
                {48, SignedAbsSqrt[md2[2,2]]},
                {49, SignedAbsSqrt[md2[3,3]]} } }
    };

Model-specific switches
-----------------------

Two- and three-loop corrections to pole masses
``````````````````````````````````````````````

MSSM
''''

In the MSSM the dominant two-loop Higgs pole mass corrections
[arxiv:hep-ph/0105096, arxiv:hep-ph/0112177, arxiv:hep-ph/0212132,
arxiv:hep-ph/0206101, arxiv:hep-ph/0305127] can be used by setting in
the model file
::

    UseHiggs2LoopMSSM = True; (* use 2-loop Higgs corrections *)

The known 3-loop Higgs pole mass corrections of the order
:math:`O(\alpha_t\alpha_s^2 + \alpha_b\alpha_s^2)`
[arxiv:hep-ph/0803.0672, arxiv:hep-ph/1005.5709, arxiv:1409.2297,
arxiv:1708.05720] can be used by setting in the model file
::

    UseHiggs3LoopMSSM = True; (* use 3-loop Higgs corrections *)

.. note:: The Himalaya_ library must be linked to FlexibleSUSY in
          order to enable the 3-loop contributions::

              ./configure \
                 --with-models=MSSMNoFVatMGUTHimalaya \
                 --enable-himalaya \
                 --with-himalaya-incdir=${HIMALAYA_DIR}/source/include \
                 --with-himalaya-libdir=${HIMALAYA_DIR}/build

``MSSMNoFVatMGUTHimalaya`` is a pre-defined FlexibleSUSY model which
includes the 3-loop contributions to the light CP-even Higgs mass from
Himalaya.  ``${HIMALAYA_DIR}`` is the path to the Himalaya directory.

The variable ``FSHimalayaInput`` relates the input parameters of
Himalaya to those of the model.  The default is suited for models with
the MSSM parameters in the DR-bar scheme, so it needs to be set only for
other models::

    FSHimalayaInput = {
        RenormalizationScheme -> DRbar, (* or MSbar *)
        Lambda3L -> 1,
        Lambda3LUncertainty -> 0,
        \[Mu] -> \[Mu],
        g1 -> g1, g2 -> g2, g3 -> g3,
        vu -> vu, vd -> vd,
        MSQ2 -> mq2, MSD2 -> md2, MSU2 -> mu2, MSL2 -> ml2, MSE2 -> me2,
        Au -> T[Yu][3,3] / Yu[3,3],
        Ad -> T[Yd][3,3] / Yd[3,3],
        Ae -> T[Ye][3,3] / Ye[3,3],
        Yu -> Yu, Yd -> Yd, Ye -> Ye,
        M1 -> 0, M2 -> 0,
        M3 -> M[Glu],
        mA -> M[Ah][2]
    };

If it is set, all entries must be given.  ``Au``, ``Ad`` and ``Ae`` are
the trilinear couplings divided by the Yukawa couplings; they can be
3x3 matrices or, as here, the (3,3) elements.  ``Lambda3L`` and
``Lambda3LUncertainty`` multiply the 3-loop correction to the quartic
Higgs coupling and its uncertainty in the matching to the Standard Model
(see ``HSSUSY``).

To make use of the 2-loop and/or 3-loop corrections the effective
:math:`\mu` parameter must be specified using the ``EffectiveMu``
variable::

    EffectiveMu = \[Mu];

.. note:: When the 3-loop corrections are used, the following switches
          will be set automatically for consistency::

                SARAH`UseHiggs2LoopMSSM = True;
                UseMSSMYukawa2Loop = True; (* use 2-loop SQCD corrections to yt and yb *)
                UseMSSMAlphaS2Loop = True; (* use 2-loop SQCD corrections to alpha_s *)
                UseMSSM3LoopRGEs = True;   (* use 3-loop RGEs *)

.. note:: These SUSY-QCD corrections, and the ones to :math:`y_t`,
          :math:`y_b` and :math:`\alpha_s` below, depend on the sign
          of the gluino mass parameter :math:`M_3` relative to
          :math:`\mu` and the trilinear couplings.  They are only known
          for real parameters: in models with a complex :math:`M_3`,
          the sign of its real part is used, together with the absolute
          value of the gluino mass.

NMSSM
'''''

In the NMSSM the dominant two-loop Higgs pole mass corrections from
Ref.  [arXiv:0907.4682] plus the MSSM-like contributions from Refs.
[hep-ph/0105096, hep-ph/0112177, hep-ph/0212132, hep-ph/0206101,
hep-ph/0305127] can be used by setting in the model file::

    UseHiggs2LoopNMSSM = True; (* use 2-loop Higgs corrections *)

In addition, the effective :math:`\mu` parameter must be specified using
the ``EffectiveMu`` variable, Furthermore, the tree-level value of the
effective CP-odd MSSM-like Higgs must be specified in the
``EffectiveMASqr`` variable::

    EffectiveMu = \[Lambda] vS / Sqrt[2];
    EffectiveMASqr = (T[\[Lambda]] vS / Sqrt[2] + 0.5 \[Lambda] \[Kappa] vS^2) (vu^2 + vd^2) / (vu vd);

The MSSM-like 3-loop corrections of the order
:math:`O(\alpha_t\alpha_s^2 + \alpha_b\alpha_s^2)` from Himalaya_ (see
the MSSM above) can be used in the NMSSM by setting in the model file::

    UseHiggs3LoopNMSSM = True; (* use 3-loop Higgs corrections *)

They need the same two variables, and ``FSHimalayaInput`` as in the
MSSM.  ``NUHNMSSMHimalaya`` is a pre-defined model with these
corrections.

.. note:: When the 3-loop corrections are used, the following switches
          will be set automatically for consistency::

                UseHiggs2LoopNMSSM = True;
                UseMSSMYukawa2Loop = True; (* use 2-loop SQCD corrections to yt and yb *)
                UseMSSMAlphaS2Loop = True; (* use 2-loop SQCD corrections to alpha_s *)
                UseMSSM3LoopRGEs = True;   (* use 3-loop RGEs *)

.. note:: When the MSSM or NMSSM higher-order corrections that use them
          are switched on, the code generation checks ``EffectiveMu``
          and ``EffectiveMASqr`` numerically against the tree-level
          mass matrices of the model and prints a warning if they
          disagree: ``EffectiveMu`` must equal the higgsino entry of
          the chargino mass matrix (with its sign), and
          ``EffectiveMASqr`` the tree-level mass squared of the
          MSSM-like CP-odd Higgs boson (the doublet part of the CP-odd
          mass matrix in the Landau gauge, where the EWSB conditions
          are solved for the soft Higgs masses).

          These corrections also assume the conventions of the MSSM for
          the VEVs and the third-generation fermions and sfermions,
          which are checked in the same way:
          :math:`M_W^2 = g_2^2 (v_d^2 + v_u^2)/4`, :math:`m_t = y_t v_u/\sqrt{2}`,
          :math:`m_b = y_b v_d/\sqrt{2}` and :math:`m_\tau = y_\tau
          v_d/\sqrt{2}` (with signs, so that :math:`\tan\beta` is
          ``VEVSM2/VEVSM1``), and the mass matrices of the
          third-generation squarks and sleptons must equal the MSSM ones
          that the corrections use (``sfermions::diagonalize_sfermions_2x2``),
          built from the soft masses, the Yukawa couplings, the
          trilinears :math:`T = A y`, the VEVs and ``EffectiveMu``.
          Flavour violation is switched off for the check, and
          D-terms of additional gauge groups and VEVs are neglected.

Standard Model
''''''''''''''

In the Standard Model the two-loop Higgs pole mass corrections of the
order :math:`O(\alpha_t\alpha_s + \alpha_b\alpha_s)` [arxiv:1407.4336],
:math:`O((\alpha_t + \alpha_b)^2)` [arxiv:1205.6497] and
:math:`O(\alpha_\tau^2)` can be used by setting in the model file::

    UseHiggs2LoopSM = True;

The Standard Model the three-loop Higgs pole mass corrections of the
order :math:`O(\alpha_t\alpha_s^2 + \alpha_t^2\alpha_s + \alpha_t^3)`
[arxiv:1407.4336, Eq.(3.2)] can be used by setting in the model file::

    UseHiggs3LoopSM = True;

.. note:: When the 3-loop corrections are used, the following switches
          will be set automatically for consistency::

              UseHiggs2LoopSM = True;
              UseSMYukawa2Loop = True;    (* use 2-loop non-QCD corrections to m_t *)
              UseSMAlphaS3Loop = True;    (* use 2- and 3-loop QCD corrections to alpha_s *)
              UseYukawa3LoopQCD = True;   (* use 2- and 3-loop QCD corrections to m_t *)
              UseSM3LoopRGEs = True;      (* use 3-loop RGEs *)

The Standard Model the 4-loop Higgs pole mass corrections of the order
:math:`O(\alpha_t\alpha_s^3)` [arxiv:1508.00912, Eq.(5.5)] can be used
by setting in the model file::

    UseHiggs4LoopSM = True;

.. note:: When the 4-loop corrections are used, the following switches
          will be set automatically for consistency::

           UseHiggs2LoopSM = True;
           UseHiggs3LoopSM = True;
           UseSMAlphaS4Loop = True;    (* use 2-, 3- and 4-loop QCD corrections to alpha_s *)
           UseYukawa4LoopQCD = True;   (* use 2-, 3- and 4-loop QCD corrections to m_t *)
           UseSM3LoopRGEs = True;      (* use 3-loop RGEs *)
           UseSM4LoopRGEs = True;      (* use 4-loop RGEs *)
           UseSM5LoopRGEs = True;      (* use 5-loop RGEs *)

.. note:: The SM corrections assume :math:`|m_f| = |y_f| v/\sqrt{2}`
          for the top and bottom quark and the tau lepton, with
          :math:`v = 2 M_W/g_2 \approx 246` GeV.  The code generation
          checks this numerically against the model's tree-level mass
          matrices, also for ``UseHiggs3LoopSplit``, and warns if it
          doesn't hold.  The normalization of the model's own VEV
          (``VEVSM``) doesn't matter: in ``SplitMSSM`` it is
          :math:`v/\sqrt{2} \approx 174` GeV.

Split-MSSM
''''''''''

In the split-MSSM (``SplitMSSM``) the two-loop Higgs pole mass
corrections from [arxiv:1312.5220, Eq. (4.8)] of the order
:math:`O(\alpha_t \alpha_s^2)` can be used by setting in the model
file::

    UseHiggs3LoopSplit = True;

Three-loop RGEs for specific models
```````````````````````````````````

Standard Model
''''''''''''''

In the Standard Model the known three-loop RGEs from [arxiv:1303.4364,
arXiv:1307.3536] can be used by setting in the model file::

    UseSM3LoopRGEs = True; (* use three-loop SM RGEs *)

.. note:: ``UseSM3LoopRGEs``, ``UseSM4LoopRGEs`` and ``UseSM5LoopRGEs``
          add the beta functions of the pure Standard Model to those
          calculated by SARAH, which requires ``FSRGELoopOrder = 2``
          (the default).  A flag for a higher loop order also switches
          on the lower ones.  The flags can be used in models with
          further fields, but the contributions of these fields are
          then missing beyond two loops, so the result is only an
          approximation.  The code generation prints a warning in this
          case.  The approximation is poor if the further fields
          dominate: with a gluino (``SplitMSSM``), the pure QCD
          three-loop coefficient of the beta function of
          :math:`g_3` is about 20 times larger than in the Standard
          Model.

MSSM
''''

In the MSSM the known three-loop RGEs from [hep-ph:0308231]_,
[http://www.liv.ac.uk/~dij/betas/allgennb.log] can be used by setting
in the model file::

    UseMSSM3LoopRGEs = True; (* use three-loop MSSM RGEs *)

Four-loop RGEs for specific models
``````````````````````````````````

Standard Model
''''''''''''''

In the Standard Model the known four-loop RGEs from [arxiv:1508.00912,
arXiv:1604.00853, arxiv:1508.02680] can be used by setting in the
model file::

    UseSM4LoopRGEs = True; (* use four-loop SM RGEs *)

Five-loop RGEs for specific models
``````````````````````````````````

Standard Model
''''''''''''''

In the Standard Model the known five-loop QCD RGE from
[arxiv:1606.08659] can be used by setting in the model file::

    UseSM5LoopRGEs = True; (* use five-loop SM QCD RGE *)

Two-loop threshold corrections
``````````````````````````````

Standard Model
''''''''''''''

The known SM 2-, 3- and 4-loop QCD threshold corrections of order
:math:`O(\alpha_s^2 + \alpha_s^3 + \alpha_s^4)` to the strong coupling
constant are known by [hep-ph/0004189, hep-ph/0512060].  They can be
taken into account by setting in the model file::

    UseSMAlphaS4Loop = True; (* use 2-, 3- and 4-loop threshold for αs *)

The known SM 2-loop threshold corrections of order :math:`O(\alpha_t
\alpha_s + \alpha_t^2)` to the running top mass are known by
[arXiv:1604.01134].  They can be taken into account by setting in the
model file::

    UseSMYukawa2Loop = True; (* use 2-loop thresholds for mt *)

.. note:: These corrections require FlexibleSUSY to be configured with
          TSIL_ support.


MSSM
''''

In the MSSM the known two-loop SQCD relation between the top pole mass
and the DR-bar top mass from
[arxiv:hep-ph/0210258,arxiv:hep-ph/0507139] as well as between the
MS-bar bottom mass in the Standard Model and the DR-bar bottom mass in
the MSSM [arxiv:0707.0650] can be used by setting in the model file::

    UseMSSMYukawa2Loop = True; (* use two-loop threshold for yt and yb *)

The known MSSM two-loop corrections of order :math:`O(\alpha_s^2 +
\alpha_s\alpha_t + \alpha_s\alpha_b)` to the strong coupling
constant are known by [hep-ph/0509048, arXiv:0810.5101,
arXiv:1009.5455]. They can be taken into account by setting in the
model file::

    UseMSSMAlphaS2Loop = True; (* use two-loop threshold for alpha_s *)

Three-loop threshold corrections
````````````````````````````````

Standard Model
''''''''''''''

In non-SUSY models the known 3-loop (Standard Model) QCD corrections
:math:`O(\alpha_s^3)` [arxiv:hep-ph/9911434, arxiv:hep-ph/9912391] can
be used in the determination of the running :math:`\overline{MS}` top
Yukawa coupling :math:`y_t` at the low-energy scale by setting::

    UseYukawa3LoopQCD = Automatic;

or::

    UseYukawa3LoopQCD = True;

Note, that these 3-loop corrections are only applied at run-time if
the threshold correction loop order (block ``FlexibleSUSY[7]``) is set
to a value > 2.

In addition, the 3-loop (Standard Model) QCD corrections
:math:`O(\alpha_s^3)` [arxiv:hep-ph/0004189] to the running
:math:`\overline{MS}` strong coupling :math:`\alpha_s` can be used at
the low-energy scale by setting::

    UseSMAlphaS3Loop = True;

Note, that these 3-loop corrections are only applied at run-time if
the threshold correction loop order (block ``FlexibleSUSY[7]``) is set
to a value > 2.

Four-loop threshold corrections
```````````````````````````````

Standard Model
''''''''''''''

In non-SUSY models the known 4-loop (Standard Model) QCD corrections
:math:`O(\alpha_s^4)` [1604.01134]_, [1502.01030]_, [1606.06754]_ can
be used in the determination of the running :math:`\overline{MS}` top
Yukawa coupling :math:`y_t` at the low-energy scale by setting::

    UseYukawa4LoopQCD = Automatic;

or::

    UseYukawa4LoopQCD = True;


References
----------

.. _GM2Calc: https://github.com/GM2Calc/GM2Calc
.. _Himalaya: https://github.com/Himalaya-Library/Himalaya
.. _TSIL: https://www.niu.edu/spmartin/tsil/

.. _`SLHA input file`: slha_input.rst

.. [hep-ph:0308231] `Phys.Lett. B579 (2004) 180-188 <https://inspirehep.net/record/626390>`_ [`arxiv:hep-ph/0308231 <https://arxiv.org/abs/hep-ph/0308231>`_]
.. [2110.13238] `arxiv:2110.13238 <https://arxiv.org/abs/2110.13238>`_
.. [1406.2319] `CPC 190 (2015) 139-172 <https://inspirehep.net/record/1299998>`_ [`arxiv:1406.2319 <https://arxiv.org/abs/1406.2319>`_]
.. [1602.05581] `Eur.Phys.J. C76 (2016) no.9, 516 <https://inspirehep.net/record/1422208>`_ [`arxiv:1602.05581 <https://arxiv.org/abs/1602.05581>`_]
.. [1604.01134] `Phys.Rev. D93 (2016) no.9, 094017 <https://inspirehep.net/record/1442368>`_ [`arXiv:1604.01134 <https://arxiv.org/abs/1604.01134>`_]
.. [1502.01030] `Phys.Rev.Lett. 114 (2015) 14, 142002 <https://inspirehep.net/literature/1342942>`_ [`arXiv:1502.01030 <https://arxiv.org/abs/1502.01030>`_]
.. [1606.06754] `Phys.Rev.D 94 (2016) 7, 074025 <https://inspirehep.net/literature/1471728>`_ [`arXiv:1606.06754 <https://arxiv.org/abs/1606.06754>`_]
