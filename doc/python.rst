Python interface
================

The spectrum generators created with FlexibleSUSY can be run from
Python 3 (version 3.8 or higher) with the package ``flexiblesusy`` in
``python/``.  It returns masses, mixing matrices, running parameters,
observables, decays and the results of HiggsTools and Lilith as Python
objects.  It needs only the standard library; with numpy installed,
vectors and matrices are numpy arrays, otherwise nested lists.  The
spectrum plot needs matplotlib.

.. contents:: Table of Contents

Quick start
-----------

.. code-block:: shell

    ./createmodel --name=MSSM
    ./configure --with-models=MSSM --with-python=python3 \
       --with-loop-libraries=collier \
       --with-collier-incdir=/path/to/COLLIER/include \
       --with-collier-libdir=/path/to/COLLIER/lib
    make

    PYTHONPATH=$PWD/python python3

.. code-block:: python

    import dataclasses
    import flexiblesusy as fs

    fs.set_loop_library(fs.LoopLibrary.COLLIER)  # for all calculations
    mssm = fs.Model("MSSM")                # finds models/MSSM
    point = mssm.default_point()           # models/MSSM/LesHouches.in.MSSM
    point = mssm.updated(point, TanBeta=20,
                         settings=dataclasses.replace(point.settings,
                             calculate_sm_masses=True),
                         # decays on demand only (on by default)
                         decay_settings=fs.DecaySettings(calculate_decays=False))
    res = mssm.calculate(point)            # spectrum only

    res.ok, res.problems, res.warnings
    res.pole_masses["hh"]                  # [m_h1, m_h2], 0-based indices
    res.mixings["ZH"]
    res.parameters.scale, res.parameters["Yu"]

    if res.ok and res.pole_masses["hh"][0] > 110:
        amu = res.amm(1)                   # a_mu, calculated now
        obs = res.observables()            # all of the model file, e.g. obs["edm_Fe_0"]
        dec = res.decays()                 # calculated now, e.g. dec["hh", 0].width

The spectrum stays in memory, so the observables and the decays are
calculated only when they are asked for, without calculating the
spectrum again.

Setup
-----

Python module of a model
````````````````````````

The calculations run in a Python module of each model, ``models/<model>/flexiblesusy_<model><suffix>``, where the suffix
names the Python version (e.g. ``.cpython-314-x86_64-linux-gnu.so``).  It
is built when FlexibleSUSY is configured with

.. code-block:: shell

    ./configure --with-python=<interpreter> ...

``configure`` takes the compiler flags and the module suffix from the
given interpreter (e.g. ``python3`` or ``python3.14``) and checks that
the pybind11 headers are found for it and compile with it (pybind11 3.1
and later need Python 3.9 or higher, so use pybind11 3.0 or older with
Python 3.8).  A module can only be loaded by
the Python version it was built for.  ``fs.Model`` loads it at the
first calculation; without it, the metadata, parameter points and SLHA
input files can be used, and a calculation raises ``fs.BackendError``
with a hint how to build it.

The calculation runs in the Python process and the model stays in
memory, so observables, decays, HiggsTools and Lilith are calculated on
demand, without calculating the spectrum again.  The results are taken
from the C++ objects in double precision.

Each model also gets ``models/<model>/<model>_metadata.json``, written
by the code generation: the input parameters with their SLHA blocks,
the particles with their PDG codes and the output parameters.  The
package reads all model-specific information from this file.

Finding the models
``````````````````

``fs.Model(name)`` looks for ``models/<name>`` in the FlexibleSUSY
directory, which is, in this order: the argument ``root=``, the
environment variable ``FLEXIBLESUSY_DIR``, or the checkout that
contains the package.  The package can be installed into a virtual
environment with

.. code-block:: shell

    pip install -e <FlexibleSUSY>/python

An editable install keeps pointing at the checkout, so the models are
still found.  A model package exported with ``make install-src``
contains the Python package and the sources of the Python modules.

Models and parameter points
---------------------------

.. code-block:: python

    cmssm = fs.Model("CMSSM", root=None, lilith_database=None)

``Model.input_parameters`` lists the input parameters of the model with
their name, kind (``real``, ``complex``, ``integer``), shape and SLHA
location.

A parameter point (``fs.Point``) holds the input parameters, the
settings, the SM inputs, the extra physical inputs and the FlexibleDecay
settings.  Points are validated when they are created: unknown or
missing input parameters and values of the wrong shape or type raise
``fs.InputError`` (with suggestions for misspelled names).  Points are
immutable; ``updated()`` returns a changed copy.

.. code-block:: python

    # from scratch: all input parameters are required
    point = cmssm.point(
        inputs={"m0": 125, "m12": 500, "TanBeta": 10, "SignMu": 1, "Azero": 0},
        settings=fs.Settings(precision=1e-4, calculate_sm_masses=True),
        sm_inputs=fs.SMInputs(mt_pole=173.3),
        decay_settings=fs.DecaySettings(calculate_decays=True))

    # from the shipped SLHA input file, or from any SLHA input
    point = cmssm.default_point()
    point = cmssm.point_from_slha(text)

    # change input parameters and/or other fields
    point = cmssm.updated(point, m0=200, sm_inputs=fs.SMInputs(alpha_s_mz=0.1181))

Vector and matrix inputs are nested lists or numpy arrays (0-based),
complex inputs Python complex numbers.  Input parameters that are
missing from an SLHA input file get the FlexibleSUSY default, zero, as
with ``run_<model>.x``.  SLHA blocks of the file that the package doesn't
know are kept in ``Point.extra_blocks`` and passed on.

Settings and SM inputs
----------------------

``fs.Settings``, ``fs.DecaySettings``, ``fs.PhysicalInputs`` and
``fs.SMInputs`` correspond to the SLHA input blocks ``FlexibleSUSY``,
``FlexibleDecay``, ``FlexibleSUSYInput`` and ``SMINPUTS``.  Every field is
optional: a field left at ``None`` isn't passed on, so FlexibleSUSY uses
its own default.  The meaning of the entries is documented in
`slha_input.rst <slha_input.rst>`_ and, for ``FlexibleDecay``, in
`observables/FlexibleDecay.rst <observables/FlexibleDecay.rst>`_.
The loop library (``FlexibleSUSY[31]``) isn't a setting of a point; see
`Loop library`_.

The settings are dataclasses, so a single field is changed with
``dataclasses.replace(point.settings, ...)``; a new ``fs.Settings(...)``
resets all other fields to the FlexibleSUSY defaults.

``Settings`` (block ``FlexibleSUSY``)

====================================  =====
field                                 entry
====================================  =====
``precision``                         0
``max_iterations``                    1
``solver``                            2
``calculate_sm_masses``               3
``pole_mass_loop_order``              4
``ewsb_loop_order``                   5
``beta_loop_order``                   6
``threshold_corrections_loop_order``  7
``higgs_2loop_correction_at_as``      8
``higgs_2loop_correction_ab_as``      9
``higgs_2loop_correction_at_at``      10
``higgs_2loop_correction_atau_atau``  11
``force_output``                      12
``top_pole_qcd_corrections``          13
``beta_zero_threshold``               14
``force_positive_masses``             16
``pole_mass_scale``                   17
``eft_pole_mass_scale``               18
``eft_matching_scale``                19
``eft_matching_loop_order_up``        20
``eft_matching_loop_order_down``      21
``eft_higgs_index``                   22
``calculate_bsm_masses``              23
``threshold_corrections``             24
``higgs_3loop_ren_scheme_atb_as2``    25
``higgs_3loop_correction_at_as2``     26
``higgs_3loop_correction_ab_as2``     27
``higgs_3loop_correction_at2_as``     28
``higgs_3loop_correction_at3``        29
``higgs_4loop_correction_at_as3``     30
``calculate_amm``                     32
====================================  =====

``DecaySettings`` (block ``FlexibleDecay``)

====================================  =====
field                                 entry
====================================  =====
``calculate_decays``                  0
``min_br_to_print``                   1
``include_higher_order_corrections``  2
``alpha_thomson``                     3
``offshell_vv_decays``                4
``print_effc_block``                  5
``calculate_normalized_effc``         6
``call_higgstools``                   7
``call_lilith``                       8
``use_pole_higgs_mixings``            9
``three_body_threads``                10
====================================  =====

``PhysicalInputs`` (block ``FlexibleSUSYInput``)

==============  =====
field           entry
==============  =====
``alpha_em_0``  0
``mh_pole``     1
==============  =====

``SMInputs`` (block ``SMINPUTS``)

===================  =====
field                entry
===================  =====
``alpha_em_inv_mz``  1
``g_fermi``          2
``alpha_s_mz``       3
``mz_pole``          4
``mb_mb``            5
``mt_pole``          6
``mtau_pole``        7
``mnu3_pole``        8
``mw_pole``          9
``me_pole``          11
``mnu1_pole``        12
``mmu_pole``         13
``mnu2_pole``        14
``md_2gev``          21
``mu_2gev``          22
``ms_2gev``          23
``mc_mc``            24
===================  =====

Calculation and results
-----------------------

.. code-block:: python

    res = model.calculate(point, raise_on_problems=False)

``calculate`` calculates the spectrum, and the decays if they are
enabled in the point (``DecaySettings.calculate_decays``), as
``run_<model>.x`` does.  Observables are calculated only on request,
``res.observables()`` (``FlexibleSUSY[15]`` isn't a setting of a point).  The
decays are enabled by default (``FlexibleDecay[0] = 1``): to calculate
them only on demand, set
``DecaySettings(calculate_decays=False)``.  Problems
of the calculation (no convergence, tachyons, ...) don't raise an
exception: ``res.ok`` is ``False`` and ``res.problems`` lists them.  With
``raise_on_problems=True``, ``calculate`` raises ``fs.CalculationError``
instead.

``fs.Result`` contains

* ``ok``, ``problems``, ``warnings``: problems and warnings of the
  spectrum calculation (block ``SPINFO``).
* ``pole_masses``: pole masses by particle name, as arrays over the
  members of a multiplet, e.g. ``res.pole_masses["Chi"][0]``.  Members
  without PDG code (Goldstone bosons) are NaN.  SM masses are only
  included if ``Settings.calculate_sm_masses`` is set (except M_W).
* ``mixings``: pole mixing matrices by name, e.g. ``res.mixings["ZN"]``.
* ``parameters``: the running model parameters with their scale,
  ``res.parameters.scale`` and ``res.parameters["g1"]``.
* ``metadata``: the model's metadata, as ``Model.metadata``: the
  particles with their PDG codes and SM flags (``res.metadata.particles``),
  and the parameters with their SLHA locations, so that the result can be
  interpreted without the ``Model``.
* ``slha`` and ``blocks``: the SLHA output as text and parsed.  As in
  FlexibleSUSY's C++ reader, a repeated block is read as one block, and
  ``block[key]`` is the last value of a key (``block.get_all(key)``
  gives all of them).
* ``amm()``, ``edm()``, ``br_l_to_l_gamma()``, ``br_l_to_3l()``,
  ``l_to_l_conversion()``, ``observables()``, ``decays()``,
  ``higgstools()``, ``higgsbounds()``, ``higgssignals()``, ``lilith()``:
  calculated on the first call and cached
  (see below).
* ``to_dict()``: everything calculated so far as a JSON-serializable
  dictionary (complex numbers as ``[re, im]``).
* ``release()``: frees the model kept in memory.  Results stay
  available; nothing further can be calculated.
* ``is_copy``: true for a copy without the model, e.g. returned by
  ``calculate_many`` (see `Scans`_).

If there are problems and ``Settings.force_output`` isn't set, there is
no spectrum, as in the SLHA output: ``pole_masses``, ``mixings`` and
``parameters`` are empty.

Conventions
```````````

Masses, mixing matrices and running parameters are those of the SLHA
output of ``run_<model>.x``, with its selection and in its conventions:

* flavour matrices (Yukawa couplings, trilinear couplings, soft masses)
  and sfermion mixing matrices in the super-CKM/PMNS basis;
* masses of Majorana fermions can be negative, with real mixing
  matrices, unless ``Settings.force_positive_masses`` is set;
* gauge couplings as in the model (``g1`` with its GUT normalization,
  not the one of Block ``gauge``);
* 0-based indices.

The Mathematica interface (``FS<model>GetSpectrum``) returns the
internal conventions of FlexibleSUSY instead (interaction basis, complex
Majorana mixing matrices with positive masses), see issue #1064.

Matrices of a complex type are complex arrays, even if their imaginary
parts vanish.

Observables
```````````

``res.observables()`` returns ``fs.Observables``: the values by name as
in ``<model>_observables`` of the generated code, with 0-based indices
(e.g. ``obs["amm_Fe_1"]`` is a_mu), and ``obs.problems``.  Complex
observables are combined into complex numbers or arrays.  The
observables are those of the model file (``ExtraSLHAOutputBlocks``).

The anomalous magnetic moments and EDMs of leptons can be calculated one
at a time, for each generation, also those without an entry in the model
file (the model file needs ``AMM`` or ``EDM`` for the lepton field):

.. code-block:: python

    res.amm(1)                    # a_mu = (g-2)/2, as AMM[Fe[2]]
    res.amm(1, uncertainty=True)  # its uncertainty, as AMMUncertainty[Fe[2]]
    res.edm(0)                    # d_e in e cm, as EDM[Fe[1]]
    res.edm()                     # all generations, as an array

The index is 0-based, in the order of the pole masses (``amm(1)`` is a_mu
in the MSSM; in models with extra leptons, they come in the order of
their masses).  ``field="Fe"`` is needed only if the model file has a_l
or EDMs of several fields.  An invalid index or field raises
``fs.InputError``.  a_l is calculated at the mass of the lightest
charged BSM particle, as in the observables; the model is run there once
for all calls.

In models whose model file has ``aMuonGM2Calc`` or
``aMuonGM2CalcUncertainty`` (MSSM-like models without flavour violation,
such as ``CMSSMNoFV``, and 2HDMs such as ``THDMII``), a_mu can also be
calculated with GM2Calc: ``res.amm_gm2calc()``, and its uncertainty with
``res.amm_gm2calc(uncertainty=True)``.  It needs FlexibleSUSY configured
with GM2Calc (``--enable-gm2calc``); in other models it raises
``fs.InputError``.

The tree-level unitarity constraints for :math:`s \to \infty`, as
``run_<M>.x`` writes them to ``FlexibleSUSYUnitarity``, are calculated
with ``u = res.unitarity()`` (``res.unitarity(finite_s=True)`` is
reserved for the constraints at finite :math:`s`, which aren't
implemented yet and raise ``NotImplementedError``): ``u.allowed`` (all eigenvalues of the
scattering matrix :math:`a_0` have :math:`|\mathrm{Re}| < 1/2`),
``u.max_abs_re_eigenvalue``, ``u.scale`` (the renormalization scale) and
``u.scattering_matrix`` (:math:`a_0` itself).  Afterwards they are also in
``res.slha``.  Models generated with ``FSUnitarityConstraints = False``
raise ``fs.InputError``.

The lepton flavour violating observables are calculated in the same way:

.. code-block:: python

    res.br_l_to_l_gamma(1, 0)             # BR(mu -> e gamma), as BrLToLGamma
    res.br_l_to_l_gamma(2, 1)             # BR(tau -> mu gamma)
    res.br_l_to_3l(1, 0, 0)               # BR(mu -> e e e-bar), as BrLTo3L
    res.br_l_to_3l(2, 1, 0)               # BR(tau -> mu e e-bar)
    res.l_to_l_conversion(1, 0, "Al")     # mu -> e conversion in Al (Au, Ti), as LToLConversion
    res.br_l_to_3l(1, 0, 0, coefficients=True)   # {"BR": ..., "D_L": ..., "S_LL": ..., ...}

The decaying lepton must be heavier than those in the final state (a
smaller index).  The model file needs the observable for the lepton
field, but not for these indices.  The contributions and loop order of
``br_l_to_3l()`` and ``l_to_l_conversion()`` are those of the model file
(``contributions=`` and ``loops=`` choose one if it has several).  The
conversion is calculated with the nuclear data of muonic atoms, so only
for mu -> e.  With ``coefficients=True`` they return the coefficients
D_L, D_R, S_LL, ..., T_RR of the effective Lagrangian too (complex; for
the conversion, those with up quarks), as in the SLHA output.

Each of these values is calculated on the first call with the current
loop library and cached.  They are independent of ``res.observables()``,
which calculates all observables of the model file at once (on the first
call, with the current loop library, ``obs.loop_library``), as
``run_<model>.x`` does with ``FlexibleSUSY[15] = 1``; only these are
written to ``res.slha``.  A value needed by itself and in the SLHA output
is therefore calculated twice, and the two can differ slightly if the
loop library was changed in between.  ``obs.problems`` lists the
problems of the calculation (e.g. a failed RG running).

Decays
``````

``res.decays()`` returns ``fs.Decays``, with ``problems`` and
``warnings`` of FlexibleDecay (block ``DCINFO``).  A particle's decays are
found by name and 0-based index, or by PDG code:

.. code-block:: python

    dec = res.decays()
    h = dec["hh", 0]                  # or dec.by_pdg(25)
    h.width
    for c in h.channels:              # sorted by width
        c.pdg, c.final_state, c.width, c.br   # final_state e.g. ("barFd(3)", "Fd(3)")

The channels are those of the SLHA output: channels with a branching
ratio below ``DecaySettings.min_br_to_print`` (default 1e-5) are left
out; set it to 0 to get all.  Decays need SM and BSM pole masses
(``Settings.calculate_sm_masses``; set automatically when the decays are
enabled in the point).  If the spectrum was calculated without them,
``res.decays()`` calculates it again with them, with a
``RuntimeWarning``, and updates ``res`` (``pole_masses``, ``problems``,
...); the running parameters and BSM masses stay the same, and so do the
observables calculated before.  To avoid the extra calculation, set
``calculate_sm_masses=True`` in points whose decays may be needed.

The loop-induced decays (h → γγ, h → gg, h → Zγ) need Collier or
LoopTools as loop library.  With softsusy or fflite, the default, they
are skipped, as with ``run_<model>.x``: the other decays are calculated,
``dec.warnings`` says that the loop-induced ones are missing, and the
total widths lack them.  HiggsTools and Lilith, which need them, raise
``fs.BackendError`` then.  ``dec.loop_library`` is the library the decays
were calculated with.

Loop library
````````````

The loop library (the Passarino-Veltman functions; ``FlexibleSUSY[31]``
of the SLHA input) is a global choice, not a setting of a point:

.. code-block:: python

    fs.set_loop_library(fs.LoopLibrary.COLLIER)  # or 1, or "collier"
    fs.loop_library()                            # the current one
    fs.set_loop_library(None)                    # back to the default

    with fs.using_loop_library("softsusy"):      # only within the block
        res = mssm.calculate(point)

The default is the library of the environment variable
``FLEXIBLESUSY_LOOP_LIBRARY``, otherwise softsusy, as with
``run_<model>.x``.  Each calculation uses the library chosen at its
start, also the observables and decays of an earlier result.  A
spectrum can therefore be calculated with
softsusy, the fastest (MSSM: 16 ms, with Collier 26 ms, the same masses
to 9 digits), and only the decays of the interesting points with
Collier:

.. code-block:: python

    with fs.using_loop_library("softsusy"):
        res = mssm.calculate(point)              # spectrum only
    if res.ok and 124 < res.pole_masses["hh"][0] < 126:
        with fs.using_loop_library("collier"):
            dec = res.decays()                   # with h -> gamma gamma, g g

``res.loop_library``, ``obs.loop_library`` and ``dec.loop_library`` say
which library was used; ``FlexibleSUSY[31]`` in ``res.slha`` is that of
the spectrum.  A library
FlexibleSUSY wasn't configured with raises ``fs.BackendError``.
``point_from_slha`` ignores ``FlexibleSUSY[31]`` of the file, with a
warning if it differs from the current library.

HiggsTools and Lilith
`````````````````````

If FlexibleSUSY is configured with HiggsTools (``--enable-higgstools``)
or Lilith (``--with-lilith``), HiggsBounds and HiggsSignals are called
with the paths of their datasets, which are required; the Lilith
database can be given to the model once:

.. code-block:: python

    hb = res.higgsbounds(".../HBDataSet")   # [HiggsBoundsResult(pdg=25, obs_ratio=..., ...), ...]
    hs = res.higgssignals(".../HSDataSet")  # hs.chi2, hs.pval_1d, ...
    ht = res.higgstools(".../HBDataSet", ".../HSDataSet")   # both: ht.higgsbounds, ht.higgssignals

    mssm = fs.Model("MSSM", lilith_database=".../Lilith/data/latest.list")
    ll = mssm.calculate(point).lilith()     # ll.chi2, ll.ndof, ...; None without a Higgs
                                            # boson between 123 and 128 GeV
    ll = res.lilith(".../other.list")       # another database

All of them use the normalized effective couplings of the Higgs bosons,
so the decays are calculated first if needed.  The results are written
to the SLHA output (blocks ``HIGGSSIGNALS``, ``HIGGSBOUNDS``,
``LILITH``).

Spectrum plot
`````````````

``res.plot_spectrum()`` plots the pole mass spectrum with matplotlib
and returns the ``Axes``, which can be styled further or saved:

.. code-block:: python

    ax = res.plot_spectrum()                         # BSM fields and Higgs bosons
    ax.figure.savefig("spectrum.pdf")

    res.plot_spectrum(sm=True, log=True)             # with the SM fields, log scale
    res.plot_spectrum(fields=["Chi", "Cha", "Se"])   # these fields, in this order
    res.plot_spectrum(decays=True, min_br=0.1)       # with decay arrows
    res.plot_spectrum(decays=["Chi", "Cha"])         # arrows from these fields only

    fig, (a1, a2) = plt.subplots(1, 2)               # into existing Axes
    res.plot_spectrum(ax=a1); other.plot_spectrum(ax=a2)

Each field gets a column, ordered by its lightest member, with a line
for each mass; the labels count the members from 1 (``Chi(2)``, as in
the decay channels), levels that lie on top of each other share a label
(``Sd(2-4)``), and the others are moved apart.  Goldstone bosons,
massless particles and particles without a finite pole mass are left
out; masses are absolute values.  With ``decays``, an arrow goes from a
BSM particle to each plotted particle among its decay products whose
branching ratios add up to at least ``min_br`` (particle and
antiparticle together; the line width grows with the branching ratio).
This calculates the decays, so it fails in models generated without
them.  ``mass_range=(lo, hi)`` sets the limits of the mass axis.

``flexiblesusy.plot.spectrum_levels(res)`` and
``flexiblesusy.plot.decay_arrows(res, levels, min_br)`` give the plotted
levels and arrows as data, for plots of one's own.

Scans
-----

FlexibleSUSY, Collier and LoopTools keep global state, so calculations
must not run in parallel threads of one process; the Python module keeps
the interpreter lock during a calculation.  ``model.calculate_many``
calculates many points in parallel worker processes:

.. code-block:: python

    import dataclasses
    import flexiblesusy as fs

    def higgs(res):                  # runs in the worker
        if not res.ok:
            return None
        return res.pole_masses["hh"][0], res.decays()["hh", 0].width

    if __name__ == "__main__":
        mssm = fs.Model("MSSM")
        p = mssm.default_point()
        base = mssm.updated(p,       # SM masses: the decays need them
                            settings=dataclasses.replace(p.settings, calculate_sm_masses=True),
                            decay_settings=fs.DecaySettings(calculate_decays=False))
        points = [mssm.updated(base, TanBeta=tb) for tb in range(5, 51)]
        fs.set_loop_library("collier")                 # used by the workers too
        for point, value in zip(points, mssm.calculate_many(points, then=higgs, timeout=60)):
            if isinstance(value, Exception):
                print("failed:", value)
            else:
                print(point.inputs["TanBeta"], value)

.. code-block:: python

    results = model.calculate_many(points, processes=None, then=None, timeout=None,
                                   raise_on_problems=False, start_method=None)

* The result is a list in the order of the points.  Without ``then``,
  each entry is the ``Result`` of the point, as a copy
  (``res.is_copy``): it contains what was calculated in the worker (the
  spectrum, and the decays if enabled in the point), but nothing more can
  be calculated in it.
* ``then(res)`` runs in the worker after the spectrum: calculate the
  decays, observables, HiggsTools or Lilith there, and return what is
  needed (also ``res`` itself, or ``res.slha``).  It must be picklable:
  a function at the top level of a module, not a lambda or a function
  defined in a notebook cell.
* A point that fails doesn't stop the scan: its entry is the exception,
  ``fs.CalculationError`` (with ``raise_on_problems=True``), what
  ``then`` raised, or ``fs.BackendError`` if the worker crashed (e.g. an
  ``abort()`` in the C++ code) or the point took longer than ``timeout``
  seconds and was stopped.  The worker is then replaced.
* ``processes`` defaults to the number of CPUs.  Each worker loads the
  model's module once and uses the loop library that is current when
  ``calculate_many`` is called.
* The workers are started with ``start_method`` of ``multiprocessing``
  (``"forkserver"`` by default where available, else ``"spawn"``), so a
  script must call ``calculate_many`` under
  ``if __name__ == "__main__":``.

For long scans, ``model.calculate_iter`` takes the same arguments and
yields ``(index, value)`` as the points finish (in that order), so that
the values can be saved while the scan runs and a progress bar can show
how far it is; the points are read only when a worker is free, so they
can come from a generator, and leaving the loop early stops the workers:

.. code-block:: python

    import json

    with open("scan.jsonl", "w") as out:
        for index, value in mssm.calculate_iter(points, then=higgs):   # or tqdm(..., total=n)
            if not isinstance(value, Exception) and value is not None:
                out.write(json.dumps({"index": index, "mh": value[0]}) + "\n")

``calculate_many`` collects this stream in the order of the points.

A copy has no SLHA output (``res.slha``), as it is written by the model
in memory.  To get it from a scan, write it in the worker, alone or
together with the result:

.. code-block:: python

    def with_slha(res):              # runs in the worker
        res.decays()                 # whatever the output should contain
        return res, res.slha

    for index, (res, text) in mssm.calculate_iter(points, then=with_slha):
        with open(f"point_{index}.slha", "w") as f:
            f.write(text)

The same holds for results pickled in other ways (``pickle``,
``multiprocessing``): a copy keeps what was calculated, including the
single observables ``amm``, ``edm``, ``amm_gm2calc``,
``br_l_to_l_gamma`` and ``unitarity`` (not ``br_l_to_3l`` and
``l_to_l_conversion``, which need the model to find their entries), and
raises ``fs.BackendError`` for anything else.  A pickled MSSM result
with decays has about 35 kB; the scattering matrix of ``unitarity()``
adds 2 MB.

A scan needs no files and no processes per point.  Measured for the
default point of the MSSM (clang++, -O2): spectrum 16 ms with softsusy
as loop library (26 ms with Collier; the SM pole masses,
``calculate_sm_masses``, add little), and with Collier observables 3 ms
and decays 28 ms on demand; turning the C++ results into a ``Result``
takes 0.1 ms.  With
``calculate_many``, 160 spectra took 2.6 s in one process, 0.71 s with
4 and 0.46 s with 8 workers (16 cores; starting the workers takes
about 0.2 s).  ``res.release()`` frees the memory of results that are
kept in the main process.

Errors
------

All exceptions derive from ``fs.FlexibleSUSYError``:

* ``fs.InputError``: unknown or missing input parameter, wrong shape or
  type, a point of another model.
* ``fs.CalculationError``: problems of the calculation, only with
  ``raise_on_problems=True``; ``e.problems`` and ``e.result``.
* ``fs.BackendError``: the model or its Python module isn't built, the
  metadata is missing, or a calculation isn't available in the model
  (e.g. decays of a model generated without them).

Tests
-----

.. code-block:: shell

    make execute-shell-tests        # includes test/test_python_interface.sh
    cd python && python3 -m unittest discover -s tests

``tests/test_slha_consistency.py`` checks every model in ``models/``
whose Python module is built: the masses, mixing matrices, running
parameters and decays of the Python module must agree with the
SLHA output of ``run_<model>.x`` for the shipped input.  The other tests
of a model are skipped unless it is generated and built; the
HiggsTools and Lilith tests also need ``HIGGSBOUNDS_DATASET``,
``HIGGSSIGNALS_DATASET`` and ``LILITH_DATABASE`` in the environment.
