Models shipped with FlexibleSUSY
================================

FlexibleSUSY ships with ready-made model files in ``model_files/``.
Each one can be created with ::

    ./createmodel --name=<model>
    ./configure --with-models=<model>
    make

and comes with an example SLHA input, ``model_files/<model>/LesHouches.in.<model>``.
Besides being usable for physics, many of them serve as an example of a
particular feature of FlexibleSUSY: a type of boundary condition, a
solver, a higher-order correction, an observable or a way to set up a
model. The tables below list them by type, with the SARAH model they
are based on (models from FlexibleSUSY's ``sarah/`` directory are marked
with \*) and the feature they illustrate.

Models with a detailed description: `HSSUSY <models/HSSUSY.rst>`_,
`MSSMEFTHiggs <models/MSSMEFTHiggs.rst>`_,
`NUHMSSMNoFVHimalaya <models/NUHMSSMNoFVHimalaya.rst>`_.

Models used only by the test suite are in ``test/model_files/`` and
aren't listed here.

.. contents::
   :local:

Standard Model and simple extensions
------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 18 18 64

   * - Model
     - SARAH model
     - Description
   * - SM
     - SM
     - Standard Model with the Higgs quartic coupling given at a scale
       ``Qin``; uses the highest-order SM corrections available (RGEs up
       to 5 loops, Higgs mass up to 4 loops, top Yukawa and
       :math:`\alpha_s` up to 4 loops).
   * - SMSemiAnalytic
     - SM
     - The SM solved with the semi-analytic boundary value problem
       solver (``FSBVPSolvers = {SemiAnalyticSolver}``).
   * - SMHighScale
     - SM2\*
     - SM with the Higgs quartic coupling given at a high scale and run
       down to the Higgs mass, which sets the pole-mass scale; based on
       the variant SM2 of the SARAH SM (hypercharge coupling ``gY``).
   * - SMEFTHiggs
     - SM
     - The SM with FlexibleEFTHiggs; a minimal example of the EFT Higgs
       mass calculation.
   * - cSM
     - SM
     - SM with all parameters at the electroweak scale and complex
       Yukawa couplings (only :math:`\mu^2` and :math:`\lambda` real); an
       example of ``RealParameters``.
   * - SSM
     - SSM
     - SM extended by a real scalar singlet with a VEV, inputs at a
       scale ``Qin``.
   * - SSMMhInput
     - SSM
     - The singlet extension with the Higgs pole mass as input: the
       quartic coupling is found with ``FSFindRoot`` so that
       :math:`M_h` matches.
   * - SSMSemiAnalytic
     - SSM
     - The singlet extension solved with the semi-analytic solver.
   * - MDM
     - MDM\*
     - Minimal dark matter: SM extended by a fermion SU(2) quintuplet.
   * - S3
     - S3\*
     - SM extended by the scalar leptoquark :math:`S_3` (SU(2) triplet);
       example of flavour observables (:math:`a_\ell`,
       :math:`\ell\to\ell'\gamma`, :math:`b\to s\gamma`).
   * - ScalarLeptoquarks
     - Leptoquarks/ScalarLeptoquarks
     - SM extended by a singlet scalar leptoquark and a scalar singlet,
       with lepton-flavour-violating observables.
   * - SMVLL
     - SMVLL\*
     - SM extended by a vector-like lepton doublet and a vector-like
       charged lepton singlet that mix with the SM leptons; lepton flavour
       violation at tree level (Z and h exchange in
       :math:`\ell\to 3\ell'` and :math:`\mu\to e` conversion, LFV Higgs
       decays) and chirally enhanced dipoles (:math:`a_\ell`,
       :math:`\ell\to\ell'\gamma`).  Example of extra charged leptons
       mixing with the SM ones: ``Fe`` has 5 generations, so ``Ye`` is set
       from the lepton masses (not ``Automatic``) and the weak mixing angle
       from :math:`M_W` (``FSWeakMixingAngleInput = FSMassW``).

Two-Higgs-doublet models and other non-supersymmetric models
------------------------------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 18 18 64

   * - Model
     - SARAH model
     - Description
   * - THDMI, THDMII, THDMX, THDMY
     - THDM-I\*, THDM-II\*, THDM-X\*, THDM-Y\*
     - Two-Higgs-doublet models of type I, II, X (lepton-specific) and Y
       (flipped), with all parameters at the electroweak scale.
   * - FlavorAligned2HDM
     - FlavorAligned2HDM\*
     - Two-Higgs-doublet model with aligned Yukawa couplings and a
       complex :math:`m_{12}^2`, whose imaginary part is an EWSB output.
   * - GrimusNeufeld
     - GrimusNeufeld\*
     - Inert-like two-Higgs-doublet model with one heavy neutrino that
       breaks the :math:`Z_2` symmetry (Grimus–Neufeld model), with
       radiative neutrino masses and lepton-flavour-violating
       observables.
   * - LRLR
     - LRmodels/LRLR
     - Left-right symmetric model with
       :math:`SU(2)_L\times SU(2)_R\times U(1)_L\times U(1)_R`
       (arXiv:1512.07541); a large set of input parameters and seven EWSB
       output parameters.
   * - BLSM
     - B-L-SM
     - SM extended by a gauged :math:`U(1)_{B-L}` with a heavy
       :math:`Z'` and kinetic mixing, see
       `extra U(1) gauge bosons <extra_u1_gauge_bosons.rst>`_.
   * - BLSMlightZp
     - B-L-SM-lightZp\*
     - The :math:`B-L` model for a :math:`Z'` lighter than the
       :math:`Z`: mass-ordered neutral gauge bosons and a numerical
       mixing matrix in the vertices (decays switched off).

.. note:: **Normalization of the quartic couplings.**  The SARAH models
   THDM-I, THDM-II, THDM-X, THDM-Y, FlavorAligned2HDM, HTHDM-II and
   HGTHDM-II (and so THDMI, THDMII, THDMX, THDMY, FlavorAligned2HDM and
   the ``*THDMIIMSSMBC`` models) write the potential as

   .. math::

      V \supset \lambda_1 |H_1|^4 + \lambda_2 |H_2|^4
        + \lambda_3 |H_1|^2 |H_2|^2 + \lambda_4 |H_2^\dagger H_1|^2
        + \Big[\frac{\lambda_5}{2} (H_2^\dagger H_1)^2
        + \lambda_6 |H_1|^2 (H_1^\dagger H_2)
        + \lambda_7 |H_2|^2 (H_1^\dagger H_2) + \text{h.c.}\Big],

   without the factor :math:`1/2` in front of :math:`\lambda_1` and
   :math:`\lambda_2` of the common convention (e.g. Gunion and Haber,
   hep-ph/0207010; Branco et al., arXiv:1106.0034).  So
   :math:`\lambda_{1,2}` from the literature must be divided by 2 in the
   SLHA input of these models, while :math:`\lambda_3, \dots, \lambda_7`
   are the same (a complex :math:`\lambda_5` is the conjugate of the one
   multiplying :math:`(H_1^\dagger H_2)^2`).  Otherwise the Higgs masses can be off by tens of percent.
   GrimusNeufeld uses the common convention, :math:`\lambda_{1,2}/2`.

Effective field theories matched to the MSSM
--------------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 18 18 64

   * - Model
     - SARAH model
     - Description
   * - HSSUSY
     - SM
     - The SM as an EFT below a high SUSY scale, matched to the MSSM at
       up to 3 loops (Himalaya); precise Higgs mass for heavy
       superpartners.
   * - SplitMSSM
     - SplitMSSM\*
     - Split supersymmetry: the SM plus gauginos and higgsinos below
       the SUSY scale, matched to the MSSM.
   * - SplitMSSMEFTHiggs
     - SplitMSSM\*
     - Split supersymmetry with the Higgs mass from FlexibleEFTHiggs.
   * - LeptoSplitMSSM
     - LeptoSplitMSSM\*
     - Split supersymmetry with light first- and second-generation
       sleptons (conventions of arXiv:1407.4081).
   * - THDMIIMSSMBC
     - THDM-II\*
     - Type-II two-Higgs-doublet model below the SUSY scale, with
       MSSM boundary conditions for its quartic couplings.
   * - HTHDMIIMSSMBC
     - HTHDM-II\*
     - As THDMIIMSSMBC, plus light higgsinos.
   * - HGTHDMIIMSSMBC
     - HGTHDM-II\*
     - As THDMIIMSSMBC, plus light higgsinos and gauginos.

MSSM with GUT-scale boundary conditions
---------------------------------------

The soft-breaking parameters are given at the scale where
:math:`g_1 = g_2`.

.. list-table::
   :header-rows: 1
   :widths: 18 18 64

   * - Model
     - SARAH model
     - Description
   * - CMSSM
     - MSSM
     - Constrained MSSM (:math:`m_0`, :math:`m_{1/2}`,
       :math:`\tan\beta`, :math:`\text{sign}\,\mu`, :math:`A_0`); the
       standard example, with 3-loop RGEs.
   * - CMSSMCKM
     - MSSM
     - CMSSM with quark flavour mixing from the CKM matrix and
       :math:`b\to s\gamma`; see `B physics <observables/b_physics.rst>`_.
   * - CMSSMNoFV
     - MSSMNoFV\*
     - CMSSM without flavour violation (separate fields for each
       generation), which makes the code smaller and faster.
   * - CMSSMNoFVHimalaya
     - MSSMNoFV\*
     - CMSSMNoFV with the 3-loop Higgs mass from Himalaya.
   * - CMSSMSemiAnalytic
     - MSSM
     - CMSSM with the semi-analytic solver: :math:`B\mu` and
       :math:`m_0^2` are EWSB outputs.
   * - CMSSMSemiAnalyticHimalaya
     - MSSM
     - CMSSMSemiAnalytic with the 3-loop Higgs mass from Himalaya.
   * - CMSSMEFTHiggs
     - MSSM
     - CMSSM with the Higgs mass from FlexibleEFTHiggs.
   * - CMSSMCPV
     - MSSM/CPV
     - CMSSM with CP-violating phases; real and imaginary parts of
       :math:`B\mu` are EWSB outputs; EDMs.
   * - CMSSMCPVSemiAnalytic
     - MSSM/CPV
     - CMSSMCPV with the semi-analytic solver.
   * - cCMSSM
     - MSSM
     - Test model with a complex :math:`\mu` phase; not meant for
       physics studies.
   * - VCMSSM
     - MSSM
     - Very constrained MSSM: :math:`\tan\beta` and :math:`\mu^2` are
       EWSB outputs.
   * - NUHMSSM
     - MSSM
     - MSSM with non-universal Higgs masses: :math:`\mu` and :math:`B`
       given, :math:`m_{H_d}^2` and :math:`m_{H_u}^2` from EWSB.
   * - NUHMSSMEFTHiggs
     - MSSM
     - NUHMSSM with the Higgs mass from FlexibleEFTHiggs.
   * - MSSMatMGUT
     - MSSM
     - General MSSM with all soft-breaking parameters given at the GUT
       scale.
   * - MSSMNoFVatMGUT
     - MSSMNoFV\*
     - MSSMatMGUT without flavour violation.
   * - MSSMNoFVatMGUTHimalaya
     - MSSMNoFV\*
     - MSSMNoFVatMGUT with the 3-loop Higgs mass from Himalaya.

MSSM with parameters at a user-defined or low scale
---------------------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 18 18 64

   * - Model
     - SARAH model
     - Description
   * - MSSM
     - MSSM
     - General MSSM with the soft-breaking parameters given at a scale
       ``Qin``; many observables (:math:`a_\mu`, EDMs, LFV).
   * - MSSMNoFV
     - MSSMNoFV\*
     - The general MSSM without flavour violation.
   * - MSSMNoFVHimalaya
     - MSSMNoFV\*
     - MSSMNoFV with the 3-loop Higgs mass from Himalaya.
   * - NUHMSSMNoFV
     - MSSMNoFV\*
     - MSSM without flavour violation, inputs at ``Qin`` (or the stop
       mass scale) with :math:`m_{H_d}^2`, :math:`m_{H_u}^2` from EWSB.
   * - NUHMSSMNoFVHimalaya
     - MSSMNoFV\*
     - Fixed-order MSSM Higgs mass up to 3 loops with Himalaya; see
       `its documentation <models/NUHMSSMNoFVHimalaya.rst>`_.
   * - complexMSSM
     - MSSM
     - MSSM with complex parameters (phase of :math:`\mu`, imaginary
       parts of the gaugino masses).
   * - MSSMCPV
     - MSSM/CPV
     - MSSM with CP violation at the electroweak scale; EDMs, LFV and
       :math:`a_\mu`; used by the rephasing test of the observables.
   * - MSSMMuBMu
     - MSSM
     - MSSM with :math:`\mu` and :math:`m_A` as inputs at the SUSY scale,
       :math:`m_{H_d}^2`, :math:`m_{H_u}^2` from EWSB.
   * - lowMSSM, lowNUHMSSM
     - MSSM
     - MSSM with all parameters at the SUSY scale and no high-scale
       constraint (``OnlyLowEnergyFlexibleSUSY``).
   * - lowNUHMSSMSemiAnalytic
     - MSSM
     - lowNUHMSSM with the semi-analytic solver.
   * - MSSMEFTHiggs
     - MSSM
     - MSSM with the Higgs mass from FlexibleEFTHiggs; see
       `its documentation <models/MSSMEFTHiggs.rst>`_.
   * - MSSMNoFVEFTHiggs
     - MSSMNoFV\*
     - MSSMEFTHiggs without flavour violation.
   * - NUHMSSMNoFVHimalayaEFTHiggs
     - MSSMNoFV\*
     - FlexibleEFTHiggs combined with the 3-loop Himalaya corrections,
       with the shooting solver.

MSSM with extra matter or R-parity violation
--------------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 18 18 64

   * - Model
     - SARAH model
     - Description
   * - MSSMRHN
     - MSSMRHN\*
     - MSSM with three right-handed neutrinos (type-I seesaw).
   * - MSSMD5O
     - MSSMD5O\*
     - MSSM with the dimension-5 Weinberg operator for neutrino masses.
   * - InertMSSM
     - InertMSSM\*
     - MSSM with two extra generations of (inert) Higgs doublets.
   * - TMSSM
     - TMSSM
     - MSSM extended by an SU(2) triplet. The EWSB conditions fix
       :math:`\mu_\text{eff} = \mu + \lambda v_T/2` up to its sign, so
       MINPAR 4 (``SignMu``) is the sign of :math:`\mu_\text{eff}`, not of
       :math:`\mu`; :math:`\mu` itself can have either sign.
   * - munuSSM
     - munuSSM
     - :math:`\mu\nu`\ SSM: R-parity violation with right-handed
       sneutrino and left-handed sneutrino VEVs.
   * - munuSSMSemiAnalytic
     - munuSSM
     - munuSSM with the semi-analytic solver.

NMSSM and singlet extensions of the MSSM
----------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 18 18 64

   * - Model
     - SARAH model
     - Description
   * - NMSSM
     - NMSSM
     - :math:`Z_3`-symmetric NMSSM with GUT-scale boundary conditions;
       :math:`\kappa`, :math:`v_S` and :math:`m_S^2` from EWSB.
   * - CNMSSM
     - NMSSM
     - Constrained NMSSM with the semi-analytic solver.
   * - NUTNMSSM
     - NMSSM
     - NMSSM with non-universal trilinear couplings
       :math:`A_\lambda`, :math:`A_\kappa` and soft Higgs masses from
       EWSB.
   * - NMSSMCPV
     - NMSSM/CPV
     - NMSSM with CP violation; imaginary parts of the trilinears are
       EWSB outputs.
   * - NMSSMEFTHiggs
     - NMSSM
     - NMSSM with the Higgs mass from FlexibleEFTHiggs.
   * - NUHNMSSMHimalaya
     - NMSSM
     - NMSSM with the 3-loop Higgs mass corrections (Himalaya), inputs
       at the SUSY scale.
   * - lowNMSSM
     - NMSSM
     - NMSSM with all parameters at the SUSY scale.
   * - lowNMSSMTanBetaAtMZ
     - NMSSM
     - lowNMSSM with :math:`\tan\beta` defined at :math:`M_Z`.
   * - SMSSM
     - SMSSM
     - General singlet extension of the MSSM (no :math:`Z_3` symmetry);
       the linear soft term :math:`L_1` is an EWSB output. The EWSB
       conditions fix :math:`\mu_\text{eff} = \mu + \lambda v_S/\sqrt{2}`
       up to its sign, so MINPAR 4 (``SignMu``) is the sign of
       :math:`\mu_\text{eff}`, not of :math:`\mu`; :math:`\mu` itself can
       have either sign.
   * - NUTSMSSM
     - SMSSM
     - SMSSM with non-universal parameters and soft Higgs masses from
       EWSB.

Extra U(1) and E6-inspired models
---------------------------------

See also `Neutral gauge bosons in models with an extra U(1)
<extra_u1_gauge_bosons.rst>`_.

.. list-table::
   :header-rows: 1
   :widths: 18 18 64

   * - Model
     - SARAH model
     - Description
   * - UMSSM
     - UMSSM
     - MSSM with an extra :math:`U(1)'` and a singlet; the
       :math:`U(1)'` charges are inputs.
   * - U1xMSSM3G
     - U1xMSSM3G
     - :math:`U(1)_X` extension of the MSSM with three generations of
       vector-like fermions and kinetic mixing (triangular basis imposed
       in the constraints).
   * - E6SSM
     - E6SSM\*
     - E6-inspired supersymmetric model with an extra :math:`U(1)_N`.
   * - CE6SSM
     - E6SSM\*
     - Constrained E6SSM with the semi-analytic solver: :math:`m_0^2`,
       :math:`m_{1/2}`, :math:`A_0` from EWSB.
   * - E6SSMEFTHiggs
     - E6SSM\*
     - E6SSM with the Higgs mass from FlexibleEFTHiggs.
   * - CSE6SSM
     - SE6SSM\*
     - Constrained secluded E6SSM (arXiv:1512.07040), semi-analytic
       solver.

R-symmetric models and Dirac gauginos
-------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 18 18 64

   * - Model
     - SARAH model
     - Description
   * - MRSSM
     - MRSSM
     - Minimal R-symmetric supersymmetric SM with Dirac gauginos;
       soft singlet and triplet masses from EWSB.
   * - MRSSM2
     - MRSSM
     - The MRSSM with the singlet and triplet VEVs :math:`v_S`,
       :math:`v_T` as EWSB outputs; many observables.
   * - MRSSM2CKM
     - MRSSM
     - MRSSM2 with CKM quark mixing and :math:`b\to s\gamma`.
   * - MRSSMEFTHiggs
     - MRSSM
     - MRSSM with the Higgs mass from FlexibleEFTHiggs.
   * - DiracGauginos
     - DiracGauginos
     - MSSM/NMSSM with Dirac gaugino masses, inputs at the SUSY scale.
