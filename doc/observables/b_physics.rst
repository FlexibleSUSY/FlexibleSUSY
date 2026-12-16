===========
b-physics
===========

+++++++++++++++++++++++
:math:`b \to s \gamma`
+++++++++++++++++++++++

To compute :math:`b \to s \gamma` add ``FlexibleSUSYObservable`bsgamma`` into ``ExtraSLHAOutputBlocks`` block in  ``FlexibleSUSY.m.in`` for a model of interest.
As an example, below is the corresponding part from ``MRSSM2CKM``

.. code-block:: mathematica

    ExtraSLHAOutputBlocks = {
        {FlexibleSUSYLowEnergy, {
                {21, FlexibleSUSYObservable`AMM[Fe[2]]},
                {23, FlexibleSUSYObservable`EDM[Fe[1]]},
                {24, FlexibleSUSYObservable`EDM[Fe[2]]},
                {25, FlexibleSUSYObservable`EDM[Fe[3]]},
                {26, FlexibleSUSYObservable`BrLToLGamma[Fe[2] -> {Fe[1], VP}]},
                {27, FlexibleSUSYObservable`bsgamma}
            }
        }
    };

+++++++++++++++++++++++++++++++++++++++++++++++
:math:`b \to s \ell \ell` Wilson coefficients
+++++++++++++++++++++++++++++++++++++++++++++++

The Wilson coefficients of :math:`d_i \ell \to d_j \ell` (e.g.
:math:`b \to s \mu\mu`) are calculated at one loop with
NPointFunctions [2402.14630]_ by adding
``FlexibleSUSYObservable`DLToDLCoefficients`` to the block ``FWCOEF`` of
``ExtraSLHAOutputBlocks``, as in ``CMSSMCKM`` and ``MRSSM2CKM``:

.. code-block:: mathematica

    ExtraSLHAOutputBlocks = {
        ...
        {FWCOEF, {
                {1, FlexibleSUSYObservable`DLToDLCoefficients[{Fd[3], Fe[2]} -> {Fd[2], Fe[2]}, {Vectors, Scalars, Boxes}, {0, 1}]},
                {2, FlexibleSUSYObservable`DLToDLCoefficients[{Fd[3], Fe[1]} -> {Fd[2], Fe[1]}, {Vectors, Scalars, Boxes}, {0, 1}]}
            }
        },
        {IMFWCOEF, { (* the same entries *) }}
    };

calculates :math:`b \to s \mu\mu` and :math:`b \to s ee`. Both are needed
for lepton-universality ratios such as :math:`R_K` and :math:`R_{K^*}`:
coefficients that are missing are taken as zero by flavio.

The first argument gives the incoming and outgoing down-type quark and the
lepton, the second the contributions to calculate and the third the loop
level: 0 (tree level), 1 (one loop) or ``{0, 1}``, the leading order of
each coefficient. With ``{0, 1}``, a four-fermion coefficient that has a
tree-level part (e.g. :math:`C_9, C_{10}` from leptoquark exchange in S3) is
taken at tree level, and one without (e.g. in the MSSM, where the tree-level
flavour-changing couplings vanish) at one loop. This is decided for each
chiral operator at each parameter point: a tree-level part counts if it is
larger than :math:`10^{-6}` times the largest one-loop coefficient (above the
rounding noise of vanishing couplings). The one-loop part of a coefficient
with a tree-level part isn't added: it would be an incomplete
next-to-leading order correction (UV divergent without the counterterms of
the tree-level couplings, and without the QCD and external-leg corrections).
:math:`C_7, C_8` are calculated at one loop, their leading order. At loop
level 1, a run-time warning is printed if a tree-level part is present, as it
isn't included. The FLHA comments call ``{0, 1}`` "LO". The contributions
are:

* ``Boxes``: box diagrams, including those with a W boson and a new
  particle (e.g. a charged Higgs boson) in the loop,
* ``Scalars``: penguins with a scalar (e.g. Higgs bosons) between the quark
  and the lepton line,
* ``Vectors``: penguins with a vector boson (Z) between the quark and the
  lepton line.

The photon penguin is always included at one loop (through the form factors
also used for :math:`b \to s \gamma`). In the penguins with a self-energy on
an external quark leg the quark masses are kept, and the Z propagator is
evaluated at :math:`q^2 = 0` as in the vertex penguins, so that the UV
divergences cancel and the Z penguins decouple.

The Wilson coefficients contain only the new physics contributions, as
flavio and the FLHA entries written here expect (flavio adds the Standard
Model part itself; it has no Standard Model contribution to
:math:`C_S, C_P`). Precisely:

* **Removed as Standard Model part:** diagrams in which all fields (in the
  loop and in the tree-level propagator) are Standard Model-like: quarks,
  leptons, neutrinos, gluon, photon, Z, W, the Goldstone bosons and the
  SM-like CP-even Higgs boson, which is taken as the SM Higgs boson (as in
  SARAH/FlavorKit). The SM-like Higgs boson is the one whose pole mass is
  closest to the SM Higgs mass of the input (``FlexibleSUSYInput[1]``,
  default 125.09 GeV; its DR-bar mass if the pole masses aren't
  calculated). These diagrams are removed with the couplings of the BSM
  model, so the deviations of the couplings of the SM-like Higgs boson from
  the Standard Model in them are not included. In the MSSM these are of order
  :math:`M_Z^2/M_A^2` times the Standard Model Higgs penguin, whose
  contribution to :math:`C_S` is about :math:`10^{-4}\,\text{GeV}^{-1}`.
  In models where the SM-like Higgs boson has flavour-changing couplings to
  quarks, the diagrams with these couplings and only Standard Model-like
  fields are missing as well. In the photon penguin and :math:`C_7, C_8`
  (form factors of :math:`b \to s \gamma`) only the quarks, leptons, gauge
  bosons and Goldstone bosons count as Standard Model fields.
* **Included:** all other one-loop diagrams with box, Z-, photon- and
  scalar-penguin topologies, including those with a W boson and a new
  particle in the loop (e.g. the W-charged Higgs boxes and penguins) and
  those with Standard Model particles in the loop and a new particle in the
  tree-level propagator (e.g. the heavy Higgs bosons H, A).
* **Missing:** box diagrams with two vector bosons in the loop (pure
  Standard Model W-W boxes in the MSSM, but e.g. W-W' or Z-Z' boxes in models
  with new vector bosons), and QCD or electroweak corrections beyond one loop
  (e.g. the :math:`\tan\beta`-enhanced corrections to the Higgs penguins).

The new physics contributions to the Wilson coefficients
:math:`C_7, C_8, C_9, C_{10}, C_S, C_P` and their primed counterparts are
written to the blocks ``FWCOEF`` (real parts) and ``IMFWCOEF`` (imaginary
parts) of the Flavour Les Houches Accord (FLHA) [1008.0762]_, e.g. for
:math:`b \to s \mu\mu`:

.. code-block::

    Block FWCOEF Q= 1.66022932E+03
         0305     4422   00   1     ...   # C7 1 loop
         0305     4322   00   1     ...   # C7' 1 loop
         0305     6421   00   1     ...   # C8 1 loop
         0305     6321   00   1     ...   # C8' 1 loop
     03051313     4133   00   1     ...   # C9 Vectors+Scalars+Boxes LO
     03051313     4233   00   1     ...   # C9' Vectors+Scalars+Boxes LO
     03051313     4137   00   1     ...   # C10 Vectors+Scalars+Boxes LO
     03051313     4237   00   1     ...   # C10' Vectors+Scalars+Boxes LO
     03051313     3230   00   1     ...   # CS Vectors+Scalars+Boxes LO
     03051313     3130   00   1     ...   # CS' Vectors+Scalars+Boxes LO
     03051313     3234   00   1     ...   # CP Vectors+Scalars+Boxes LO
     03051313     3134   00   1     ...   # CP' Vectors+Scalars+Boxes LO

The fermion code 0305 stands for :math:`\bar{s} \ldots b` and 1313 for
:math:`\bar{\mu} \ldots \mu`; the operator codes are those of the FLHA
(e.g. 4133 for :math:`(\bar{s} \gamma^\mu P_L b)(\bar{\mu}
\gamma_\mu \mu)`, 3230 for :math:`(\bar{s} P_R b)(\bar{\mu} \mu)`),
and ``00 1`` means leading order, new physics only. The coefficients are
normalized as in the flavio basis (see below), which is also the
normalization of the FLHA and of SuperIso:
:math:`\mathcal{L} = \frac{4 G_F}{\sqrt{2}} V_{tb} V_{ts}^* \sum_i C_i O_i`
with :math:`O_7 = \frac{e}{16\pi^2} m_b (\bar{s} \sigma^{\mu\nu} P_R b)
F_{\mu\nu}`, :math:`O_9 = \frac{e^2}{16\pi^2} (\bar{s} \gamma^\mu P_L
b)(\bar{\ell} \gamma_\mu \ell)`, :math:`O_S = \frac{e^2}{16\pi^2} m_b
(\bar{s} P_R b)(\bar{\ell} \ell)` etc. They are given at the scale Q of the
block in the quark phase convention of the CKM matrix of the input
(``VCKMIN``, PDG convention). The factor :math:`\frac{4 G_F}{\sqrt{2}}
|V_{tb} V_{ts}^*|` is taken at tree level in the model at the scale Q,
:math:`\frac{g_2^2}{2 m_W^2} |V_{tb} V_{ts}^*|` with the running couplings,
masses and CKM matrix of the model, so that the coefficients are ratios of the
new physics and the Standard Model amplitudes of the same model (in models
without a CKM matrix :math:`|V_{tb} V_{ts}^*|` of the input is used). The
running of the CKM matrix to Q and the difference between
:math:`g_2^2/(8 m_W^2)` and :math:`G_F/\sqrt{2}`, a few percent, therefore
cancel instead of appearing as new physics. SuperIso reads :math:`C_{7,8,9,10}^{(\prime)}`
from these blocks (its program ``flha.x``).

++++++++++++++++++++++++++++++++
:math:`b \to s \nu\bar{\nu}`
++++++++++++++++++++++++++++++++

With a neutrino as lepton, ``DLToDLCoefficients`` calculates the coefficients of
:math:`b \to s \nu\bar{\nu}` (:math:`B \to K^{(*)} \nu\bar{\nu}`), e.g.
for the three neutrino flavours

.. code-block:: mathematica

   {FWCOEF, {
      ...
      {3, FlexibleSUSYObservable`DLToDLCoefficients[{Fd[3], Fv[1]} -> {Fd[2], Fv[1]}, {Vectors, Scalars, Boxes}, {0, 1}]},
      {4, FlexibleSUSYObservable`DLToDLCoefficients[{Fd[3], Fv[2]} -> {Fd[2], Fv[2]}, {Vectors, Scalars, Boxes}, {0, 1}]},
      {5, FlexibleSUSYObservable`DLToDLCoefficients[{Fd[3], Fv[3]} -> {Fd[2], Fv[3]}, {Vectors, Scalars, Boxes}, {0, 1}]}}}

as in CMSSMCKM, MSSMCKM, MRSSM2CKM, MRSSM2 and S3. The coefficients are those of the flavio
basis,

.. math::

   O_L = \frac{e^2}{16\pi^2} (\bar{s} \gamma^\mu P_L b)(\bar{\nu} \gamma_\mu (1 - \gamma_5) \nu), \qquad
   O_R = \frac{e^2}{16\pi^2} (\bar{s} \gamma^\mu P_R b)(\bar{\nu} \gamma_\mu (1 - \gamma_5) \nu),

with the same normalization as above; only the left-handed neutrinos of the
model couple. They are returned in the last two entries of the observable
(the other semi-leptonic entries are zero) and written to ``WC_<model>.json``
(``CL_bsnumunumu``, ``CR_bsnumunumu``, ...). In the FLHA blocks they are
written with the operator codes 4141 and 4241, i.e. for the operators
:math:`(\bar{s} \gamma^\mu P_{L,R} b)(\bar{\nu} \gamma_\mu P_L \nu)`,
whose coefficients are :math:`2 C_L` and :math:`2 C_R`:

.. code-block::

     03051414     4141   00   1     ...   # 2 CL Vectors+Scalars+Boxes LO
     03051414     4241   00   1     ...   # 2 CR Vectors+Scalars+Boxes LO

The same diagrams are included as for charged leptons (see above), without
the photon penguin. The Z penguins contribute equally to :math:`C_L` and
:math:`C_{10}` (and to :math:`C_R` and :math:`C_{10}'`); :math:`C_L` and
:math:`C_{10}` differ by the boxes (charged sleptons instead of sneutrinos).
flavio predicts e.g. ``BR(B+->Knunu)`` and ``BR(B0->K*nunu)``, summed over
the neutrino flavours; flavour-changing coefficients
(:math:`\nu_i \neq \nu_j`) are not calculated.

The same observable with ``{Fd[2], Fv[i]} -> {Fd[1], Fv[i]}`` gives
:math:`s \to d \nu\bar{\nu}` (:math:`K^+ \to \pi^+ \nu\bar{\nu}`,
:math:`K_L \to \pi^0 \nu\bar{\nu}`), calculated by default for the three
neutrino flavours in CMSSMCKM, MSSMCKM, MRSSM2CKM, MRSSM2 and S3 (FLHA fermion code 0103 for
:math:`\bar{d} \ldots s`), with :math:`V_{tb} V_{ts}^*` replaced by
:math:`V_{ts} V_{td}^*` in the normalization. The operators of flavio's sector
``sdnunu`` are those of the opposite transition, :math:`(\bar{s}_L \gamma^\mu
d_L)(\bar{\nu} \gamma_\mu (1 - \gamma_5) \nu)` with :math:`V_{td} V_{ts}^*`,
their hermitian conjugates. ``WC_<model>.json`` therefore contains the complex
conjugates of the coefficients of :math:`s \to d \nu\bar{\nu}`
(``CL_sdnumunumu``, ...); this matters for
:math:`K_L \to \pi^0 \nu\bar{\nu}`, which is CP violating and depends on the
imaginary parts. flavio predicts ``BR(K+->pinunu)`` and ``BR(KL->pinunu)``
from them.

++++++++++++++++++++++++++++++++++++++++++++
Lepton flavour violation and other quarks
++++++++++++++++++++++++++++++++++++++++++++

The leptons of ``DLToDLCoefficients`` can have different flavours,
``DLToDLCoefficients[{Fd[3], Fe[1]} -> {Fd[2], Fe[2]}, ...]`` gives the coefficients
of the operators :math:`(\bar{s} \ldots b)(\bar{\mu} \ldots e)`
(``C9_bsemu`` etc. in ``WC_<model>.json``; flavio's names give the
unbarred lepton first; FLHA fermion code 03051311). With neutrinos, it gives
:math:`C_L, C_R` of :math:`(\bar{\nu}_j \ldots \nu_i)` (``CL_bsnuenumu``
for :math:`i = e, j = \mu`). At one loop in the MSSM they come from box
diagrams with mixing sleptons or sneutrinos; the photon penguin is flavour
diagonal. Their phases depend on the arbitrary phases of the lepton mass
eigenstates, which don't matter for branching ratios (there is no Standard
Model amplitude to interfere with).

``DLToDLCoefficients`` also writes the dipole coefficients :math:`C_7, C_7', C_8, C_8'`
of each quark transition to ``WC_<model>.json`` (``C7_bs``, ``C7_bd``,
``C7_sd``, ...), with :math:`V_{tb} V_{ts}^*`, :math:`V_{tb} V_{td}^*` and
:math:`V_{ts} V_{td}^*` in the normalization and :math:`m_b`, :math:`m_s` in
the operators. Only observables with all contributions
(``{Vectors, Scalars, Boxes}``) at tree level and one loop (``{0, 1}``)
write to ``WC_<model>.json``; others (e.g. ``{Boxes}`` or one loop only) would
give incomplete coefficients. They are written to the FLHA blocks only. If
the same coefficient is requested there several times with different
contributions or loop levels, only the first entry of the block is written
(the FLHA can't distinguish them), and the code generation prints a
warning. ``WC_<model>.json`` is written anew for each parameter point, so it
only contains coefficients of the last calculation.

``bsgamma`` normalizes :math:`C_7, C_8` with :math:`g_2^2/(8 m_W^2)` of the
model too, but with the CKM matrix of the input; its values are written to
``FlexibleSUSYLowEnergy`` but not to the json file, which gets
:math:`C_{7,8}^{(\prime)}` from ``DLToDLCoefficients``.

CMSSMCKM, MSSMCKM, MRSSM2CKM, MRSSM2 and S3 (the models with a CKM matrix)
calculate all of these: :math:`b \to s`,
:math:`b \to d` and :math:`s \to d` with all pairs of charged leptons
(without :math:`\tau` for :math:`s \to d`, which is kinematically
forbidden) and of neutrinos.

++++++++++++++++++++++++++++++++++++++++++++
Leptonic decays of pseudoscalar mesons
++++++++++++++++++++++++++++++++++++++++++++

``BrPToLNu[{Fu[iu], Fd[id]}, Fe[il], {Vectors, Scalars}]`` calculates
:math:`\text{BR}(P \to \ell \nu)` of the pseudoscalar meson
:math:`P = (\bar{u}_{iu} d_{id})` (:math:`\pi, K, D, D_s, B, B_c`), summed
over the neutrino flavours, e.g. ``BrPToLNu[{Fu[1], Fd[3]}, Fe[3], {Vectors,
Scalars}]`` for :math:`B \to \tau\nu`. Its first entry (written to
``FlexibleSUSYLowEnergy``) is the branching ratio, the second the ratio to
the Standard Model, followed by the new physics coefficients
:math:`C_{VL}, C_{VR}, C_{SL}, C_{SR}, C_T` of :math:`d \to u \ell \nu_j` for
the three neutrinos in the flavio basis,
:math:`\mathcal{L} = -\frac{4 G_F}{\sqrt{2}} V_{ud} \sum_i C_i O_i` with
:math:`O_{VL} = (\bar{u}_L \gamma^\mu d_L)(\bar{\ell}_L \gamma_\mu \nu_L)`,
:math:`O_{SR} = (\bar{u}_L d_R)(\bar{\ell}_R \nu_L)` etc. (written to the FLHA
blocks, e.g. ``02051516 3231`` for :math:`C_{SR}` of
:math:`(\bar{u} b)(\bar{\tau} \nu_\tau)`, and to ``WC_<model>.json``, e.g.
``CSR_butaunutau``, from which flavio also predicts e.g. :math:`R(D^{(*)})`).
The branching ratio is

.. math::

   \text{BR} = \frac{\tau_P G_F^2 |V_{ud}|^2 f_P^2 m_P m_\ell^2}{8\pi}
   \left(1 - \frac{m_\ell^2}{m_P^2}\right)^2 \sum_{\nu}
   \left|\delta_{\ell\nu} + C_{VL} - C_{VR} + \frac{m_P^2}{m_\ell (m_u + m_d)}
   (C_{SR} - C_{SL})\right|^2

with the decay constants, masses and lifetimes of the mesons hard-coded as
in flavio (FLAG 2019/2021 decay constants, HPQCD for :math:`f_{B_c}`, PDG
masses and lifetimes, see ``templates/observables/br_p_to_l_nu.cpp.in``).
The coefficients are calculated at tree level, the leading order (charged
Higgs bosons, leptoquarks, ...; one-loop corrections to a process with a
Standard Model tree-level amplitude would be incomplete). The scalar
coefficients are used at the scale of the model together with the quark
masses there, as :math:`(m_u + m_d) C_S` doesn't run at leading order in
QCD. The coefficients are normalized with the Standard Model amplitude (W
and Goldstone exchange) of the model, :math:`C_i = A_i/A_\text{SM}`, i.e.
:math:`\frac{4 G_F}{\sqrt{2}} V_{ud}` is replaced by its tree-level value
:math:`\frac{g_2^2}{2 m_W^2} V_{ud}` in the model at its scale, with the
phase convention where the Standard Model coefficient is real and positive.
The new physics and the Standard Model amplitudes thus come from the same
model at the same scale: the running of the CKM matrix (e.g. 2% for
:math:`V_{ub}` at 2 TeV) and the difference between :math:`g_2^2/(8 m_W^2)`
and :math:`G_F/\sqrt{2}` cancel in the coefficients. The Standard Model
branching ratio in the formula above uses :math:`G_F` and :math:`|V_{ud}|` of
the input. QED and
electroweak corrections to the Standard Model prediction (about 2% for
:math:`\pi \to \ell\nu`) are not included; they cancel in the ratio to the
Standard Model. All models with a CKM matrix calculate all 16 kinematically
allowed decays (``FlexibleSUSYLowEnergy`` 51-66).

++++++++++++++++++++
Interface to flavio
++++++++++++++++++++

By default, calculation of b-physics observables is enabled only for models with a non-trivial CKM matrix.
Currently, these are: CMSSMCKM, MSSMCKM, MRSSM2CKM, MRSSM2 and S3.
They calculate the coefficients of all transitions of down-type quarks (:math:`b \to s`, :math:`b \to d`, :math:`s \to d`) with all charged leptons (except :math:`s \to d \tau\tau`, which is kinematically forbidden) and all neutrinos.
After a normal ``FlexibleSUSY`` run you'll find in the run directory a file called ``WC_MODELNAME.json``.
It contains the new physics contributions to the Wilson coefficients in the
flavio basis of the weak effective theory in the WCxf format [1712.05298]_,
all from ``DLToDLCoefficients``: :math:`C_7, C_7', C_8, C_8'`,
:math:`C_9, C_9', C_{10}, C_{10}', C_S, C_S', C_P, C_P'`
for :math:`b \to s \ell\ell`, :math:`b \to d \ell\ell` and
:math:`s \to d \ell\ell` (e.g. ``C9_bsmumu``), and
:math:`C_L, C_R` for :math:`b \to s \nu\bar{\nu}` and
:math:`s \to d \nu\bar{\nu}` (e.g. ``CL_bsnumunumu``).
The file is written anew for each parameter point (the coefficients of all
``DLToDLCoefficients`` observables of the point are collected).
``run_<model>.x``, ``run_cmd_line_<model>.x`` and the Mathematica interface
write it to the current directory after the observables are calculated (if
there are no coefficients, e.g. because the spectrum calculation failed, an
existing file is removed).  In a C++ program that calls
``calculate_observables()``, the coefficients are in the member ``wet`` of the
returned ``<model>_observables`` (``wcxf::Coefficients``, ``src/wcxf.hpp``):
``wet.get_scale()``, ``wet.get_values()`` (name -> complex value) and
``wet.to_json()``; ``wcxf::write_json_flavio(file_name, observables.wet)``
writes the file.  The observable functions themselves don't write any file,
so a program can calculate several parameter points at the same time, e.g.
in threads.  Several ``run_<model>.x`` started in the same directory still
write the same file: run them in separate directories.
The one-loop four-fermion coefficients of ``DLToDLCoefficients`` and
``BrLToLP`` need all Passarino-Veltman coefficients
(:math:`C_i, C_{ij}, D_i, D_{ij}`), which only COLLIER and LoopTools
calculate. With another loop library (``FlexibleSUSY[31]`` = 0 or 3) they
aren't calculated: ``OBSINFO`` gives a warning, the entries are left out of
``FWCOEF`` and ``IMFWCOEF`` and of ``WC_<model>.json``, and
BR(:math:`\ell \to \ell' \pi^0`) is NaN in ``FlexibleSUSYLowEnergy``.
The dipole coefficients :math:`C_7, C_7', C_8, C_8'` are still calculated.
This is an input to the flavio_ package by D. Straub.
To use it, first, install ``flavio`` as expained here_.
In the ``utils`` directory of ``FlexibleSUSY`` there's a script
``calc_flavio_observables.py``, which calculates flavour observables with
flavio from this file.
Call it from the directory where the ``.json`` file is located (here for
CMSSMCKM with m0 = 500 GeV, m1/2 = 1 TeV, A0 = 0, tan(beta) = 40, mu > 0)

.. code-block:: bash

    python3 /path/to/calc_flavio_observables.py WC_CMSSMCKM.json

This will result in an output like

.. code-block:: bash

    BR(B->Xsgamma)           = 3.188819e-04   SM: 3.309692e-04   ratio: 0.963479
    BR(Bs->mumu)             = 4.714078e-09   SM: 3.628931e-09   ratio: 1.299026
    <Rmue>(B+->Kll):1.1:6    = 1.000760e+00   SM: 1.000416e+00   ratio: 1.000344
    <Rmue>(B0->K*ll):1.1:6   = 9.967367e-01   SM: 9.964532e-01   ratio: 1.000284

Other flavio observables can be given after the file name; arguments such as
a :math:`q^2` bin are appended with colons, e.g. ``'<Rmue>(B+->Kll):1.1:6'``.

**Global likelihood with smelli.**
With the option ``--smelli`` the script calculates the global likelihood of
the point with smelli_ [1810.07698]_, which combines several hundred flavour
measurements (and, for SMEFT input, electroweak precision data) with their
correlations. Install it with ``pip install smelli``. The coefficients are
given to smelli in the weak effective theory at the scale written in the
``.json`` file, from where they are run to the scales of the measurements
(the electroweak precision likelihood ``likelihood_lept.yaml`` doesn't depend
on them and is zero).

.. code-block:: bash

    python3 /path/to/calc_flavio_observables.py --smelli --pulls 3 WC_CMSSMCKM.json

prints, for each likelihood of smelli and in total, the difference of the
log-likelihood to the Standard Model and :math:`\Delta\chi^2 = -2\Delta\log L`
(negative values mean that the point fits the data better than the Standard
Model), and the three observables with the largest pulls from their measurements
(in standard deviations, column ``pull exp.``):

.. code-block:: text

    likelihood                        Delta log L  Delta chi^2
    fast_likelihood_quarks.yaml            0.7779      -1.5559
    fast_likelihood_leptons.yaml          -0.0063       0.0127
    likelihood_lept.yaml                   0.0000      -0.0000
    likelihood_rd_rds.yaml                -0.0791       0.1582
    likelihood_lfu_fccc.yaml               0.0068      -0.0135
    likelihood_lfu_fcnc.yaml               0.0022      -0.0044
    likelihood_bcpv.yaml                  -0.0003       0.0006
    likelihood_bqnunu.yaml                -0.0055       0.0110
    likelihood_lfv.yaml                    0.0000      -0.0000
    global                                 0.6957      -1.3914

                                            th. unc.    experiment     exp. unc.        theory  pull exp.   pull SM
    (<dBR/dq2>(B+->Kmumu), 4.0, 5.0)    2.451738e-09  2.210667e-08  1.777983e-09  3.514118e-08   4.303847 -0.556106
    (<BR>(D0->pienu), 2, 2.98)          1.455737e-05  3.275710e-04  1.972809e-05  2.255619e-04   4.160641 -0.077286
    (<dBR/dq2>(Bs->phimumu), 2.5, 4.0)  6.273832e-09  2.344502e-08  2.856436e-09  5.118212e-08   4.023667 -0.431173

(here for the CMSSMCKM point of ``models/CMSSMCKM/LesHouches.in.CMSSMCKM``).
The other columns are explained in the smelli documentation.
Setting up the likelihood takes about 15 s and the evaluation of a point about
30 s. smelli estimates the experimental covariances by Monte Carlo, so the
likelihood changes in the second decimal place from one run to the next.
For a scan, call smelli from Python and set up ``smelli.GlobalLikelihood(eft='WET', basis='flavio')``
only once; then each point needs only ``parameter_point(wilson.Wilson.load_wc(open(file)))``.
Observables given on the command line are calculated as well; without them,
``--smelli`` doesn't print the default flavio observables.

**Observables with EOS.**
The same file can be used with EOS_ [2111.15428]_, an independent code with
its own hadronic input (form factors, non-local contributions). The script
``utils/calc_eos_observables.py`` runs the coefficients to 4.2 GeV and
translates them to the EOS basis with wilson, adds them to the Standard Model
values of EOS and calculates BR(B -> X_s gamma), BR(B_s -> mu mu), R_K, R_K*,
the B -> K(*) mu mu branching ratios in the bin 1.1 < q^2 < 6 GeV^2, R(D)
and R(D*). Install EOS with ``pip install eoshep``; then

.. code-block:: bash

    python3 /path/to/calc_eos_observables.py WC_CMSSMCKM.json

prints (here for the CMSSMCKM point above)

.. code-block:: text

    B->X_sgamma::BR(E_min)@NLO   = 3.432761e-04   SM: 3.365325e-04   ratio: 1.020038
    B_q->ll::BR                  = 3.338947e-09   SM: 3.347845e-09   ratio: 0.997342
    B->Kll::R_K                  = 1.000766e+00   SM: 1.000765e+00   ratio: 1.000001
    B->K^*ll::R_K^*              = 9.963897e-01   SM: 9.963755e-01   ratio: 1.000014
    B->Kll::BR                   = 1.548439e-07   SM: 1.553312e-07   ratio: 0.996863
    B->K^*ll::BR                 = 1.882840e-07   SM: 1.885432e-07   ratio: 0.998625
    B->Dlnu::R_D                 = 2.950641e-01   SM: 2.956162e-01   ratio: 0.998132
    B->D^*lnu::R_D^*             = 2.539658e-01   SM: 2.540017e-01   ratio: 0.999859

The ratios to the Standard Model agree with those of flavio to about 1e-4
(1e-3 for B -> K* mu mu), while the predictions themselves differ by the
different hadronic input of the two codes. wilson doesn't translate the
coefficients of meson mixing and of b -> s nu nu to the EOS basis, so these
are only available with flavio. To calculate other EOS observables, add them
to the list ``OBSERVABLES`` in the script, with their kinematic variables and
options (see the EOS documentation).

.. [1008.0762] Flavour Les Houches Accord, `arxiv:1008.0762 <https://arxiv.org/abs/1008.0762>`_
.. [1712.05298] WCxf, `arxiv:1712.05298 <https://arxiv.org/abs/1712.05298>`_
.. [2111.15428] EOS, `arxiv:2111.15428 <https://arxiv.org/abs/2111.15428>`_
.. [1810.07698] smelli, `arxiv:1810.07698 <https://arxiv.org/abs/1810.07698>`_
.. [2402.14630] NPointFunctions, `CPC 302 (2024) 109244 <https://inspirehep.net/literature/2760779>`_ [`arxiv:2402.14630 <https://arxiv.org/abs/2402.14630>`_]

.. _flavio: https://flav-io.github.io/

.. _smelli: https://github.com/smelli/smelli

.. _EOS: https://eos.github.io/

.. _here: https://flav-io.github.io/docs/installation.html

++++++++++++++++++++++++++++++++++++++++++++
Meson mixing (:math:`\Delta F = 2`)
++++++++++++++++++++++++++++++++++++++++++++

``DeltaF2[Fd[3] -> Fd[2], {Vectors, Scalars, Boxes}, {0, 1}]`` calculates the
new physics Wilson coefficients of the :math:`\Delta F = 2` operators of
:math:`B_s` mixing (``Fd[3] -> Fd[1]`` for :math:`B_d`, ``Fd[2] -> Fd[1]`` for
:math:`K`, ``Fu[1] -> Fu[2]`` for :math:`D` mixing) in the flavio basis,
:math:`\mathcal{L} = \sum_i C_i O_i` (in :math:`\text{GeV}^{-2}`, without a
normalization factor) with

.. math::

   O_{VLL} &= (\bar{q}_j \gamma^\mu P_L q_i)(\bar{q}_j \gamma_\mu P_L q_i), &
   O_{VLR} &= (\bar{q}_j \gamma^\mu P_L q_i)(\bar{q}_j \gamma_\mu P_R q_i), \\
   O_{SLL} &= (\bar{q}_j P_L q_i)(\bar{q}_j P_L q_i), &
   O_{SLR} &= (\bar{q}_j P_L q_i)(\bar{q}_j P_R q_i), \\
   O_{TLL} &= (\bar{q}_j \sigma^{\mu\nu} P_L q_i)(\bar{q}_j \sigma_{\mu\nu} P_L q_i),

and :math:`O_{VRR}, O_{SRR}, O_{TRR}` with :math:`P_L \leftrightarrow P_R`
(colour-singlet currents), for :math:`q_i \to q_j`. The entries are
:math:`C_{VLL}, C_{VRR}, C_{VLR}, C_{SLL}, C_{SRR}, C_{SLR}, C_{TLL},
C_{TRR}`, written to the FLHA blocks (e.g. ``03050305 4141`` for
:math:`C_{VLL}` of :math:`(\bar{s} b)(\bar{s} b)`) and to ``WC_<model>.json``
(e.g. ``CVLL_bsbs``), from which flavio predicts :math:`\Delta M_s`,
:math:`\Delta M_d`, :math:`\epsilon_K`, :math:`S_{\psi\phi}`, ... (it adds the
Standard Model part itself).

The amplitude of :math:`q_i q_i \to q_j q_j` is calculated at zero external
momenta with NPointFunctions: at tree level the exchange of bosons with
flavour-changing neutral couplings, at one loop the box diagrams (in the
MSSM: chargino-squark, neutralino- and gluino-squark, charged Higgs-top and
W-charged Higgs boxes). FormCalc brings all Dirac chains, also those of the
crossed and Majorana-fermion boxes, into the order :math:`[\bar{3}\,
\Gamma\, 1][\bar{4}\, \Gamma'\, 2]` with Fierz identities, and the colour
factor of each diagram is split into the structures
:math:`\delta_{31}\delta_{42}` and :math:`\delta_{32}\delta_{41}`. The
coefficients follow from the first structure; the second one must agree
with them (a warning is printed otherwise), which checks the colour factors
and the Fierz rearrangement. With the loop level ``{0, 1}`` (leading order)
the tree level is used if it is present, otherwise the boxes. Diagrams with
only Standard Model fields (W, Goldstone bosons, up-type quarks, the SM-like
Higgs) are removed. Not included: double penguins (two-loop order, but
enhanced at large :math:`\tan\beta` in the MSSM), QCD corrections to the
matching, and boxes with the external quarks in the loop. The coefficients
are given at the scale of the model; flavio runs them down. The quark
phases are converted to the convention of the CKM matrix of the input. All
models with a CKM matrix calculate the four mixings (FWCOEF 66-69).
