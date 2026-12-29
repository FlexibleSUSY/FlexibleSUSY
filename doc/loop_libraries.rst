==============
Loop libraries
==============

.. contents:: Table of Contents
   :depth: 2

All 1-loop calculations of FlexibleSUSY (self-energies and tadpoles,
threshold corrections, the calculation of the weak mixing angle,
observables and decays) are expressed through the Passarino-Veltman
functions A, B, C, D and their tensor coefficients. FlexibleSUSY
evaluates them through one interface with four implementations, the
*loop libraries*. A spectrum generator can be built with several of them,
and the library is chosen at run time.

The libraries
=============

.. list-table::
   :header-rows: 1

   * - index
     - name
     - A, B
     - C, D
     - complex masses
     - thread-safe
   * - 0
     - softsusy
     - A0, B0, B1, B00, B0' at any momentum
     - C0, C00, D0, D00 at zero external momenta
     - no
     - yes
   * - 1
     - COLLIER_
     - all coefficients
     - all coefficients
     - yes
     - no
   * - 2
     - LoopTools_
     - all coefficients
     - all coefficients
     - yes
     - no
   * - 3
     - fflite
     - all coefficients
     - --
     - yes
     - yes

Functions that a library doesn't provide return NaN.

At vanishing external momenta (e.g. the box diagrams of ``BrLTo3L`` and
``LToLConversion``) and real masses, FlexibleSUSY calculates the 3- and
4-point coefficients for COLLIER and LoopTools itself, in closed form.
The tensor reductions of the libraries are slow or fail there.

* **softsusy** (0): the functions translated from SOFTSUSY_, always
  available, and the fastest. They suffice for the spectrum: the
  self-energies and tadpoles need A and B, and the vertex and box
  corrections of the weak mixing angle calculation and the box diagrams
  of the lepton flavour violating observables need C and D only at zero
  external momenta. These are evaluated as divided differences of
  x^n log x over the squared masses, which is stable for (nearly)
  degenerate masses; C0 and D0 with two or more massless lines are
  infrared divergent and evaluated in dimensional regularization with the
  infrared scale equal to the renormalization scale, as in COLLIER.
* **COLLIER** (1): all tensor coefficients up to 4-point functions, at
  any momenta and with complex masses. FlexibleSUSY caches the
  coefficients calculated for a set of arguments, so that a function
  needed by many diagrams is calculated once.
* **LoopTools** (2): the same functions as COLLIER.
* **fflite** (3): a thread-safe variant of the FF routines on which
  LoopTools is based, shipped with FlexibleSUSY. It provides the 1- and
  2-point functions with complex masses.

Configuring
===========

The optional libraries are enabled with ``configure``, e.g.::

    ./configure --with-loop-libraries=collier,looptools \
       --with-collier-incdir=$COLLIER_DIR/include \
       --with-collier-libdir=$COLLIER_DIR/lib \
       --with-looptools-incdir=$LOOPTOOLS_DIR/include \
       --with-looptools-libdir=$LOOPTOOLS_DIR/lib64

The names are ``collier``, ``looptools`` and ``fflite``;
``--enable-looptools`` and ``--enable-fflite`` are equivalent to
adding ``looptools`` or ``fflite`` to the list. The include and library
directories are only needed if the compiler doesn't find the libraries
by itself.

* fflite can't be configured together with COLLIER or LoopTools.
* COLLIER and LoopTools keep the renormalization scale and their caches
  in global variables, so they can't be used from several threads at
  once. When one of them is configured, ``configure`` switches off
  multi-threading (``--enable-threads``), e.g. the parallel calculation
  of the pole masses; the three-body decays (``FlexibleDecay[10]``) are
  calculated in parallel in any case, as they don't use the loop
  libraries.

Choosing a library at run time
==============================

The library of a calculation is selected by

* the entry ``FlexibleSUSY[31]`` of the SLHA input (or of the
  ``Spectrum_generator_settings`` in C++): ``0`` (softsusy), ``1``
  (COLLIER), ``2`` (LoopTools) or ``3`` (fflite)::

      Block FlexibleSUSY
         31   1    # loop library (0 = softsusy, 1 = COLLIER, 2 = LoopTools, 3 = fflite)

* the environment variable ``FLEXIBLESUSY_LOOP_LIBRARY``, which is read
  only if ``FlexibleSUSY[31]`` is ``-1`` or missing. An explicit
  ``31 0``, as in the generated SLHA inputs, wins over the environment
  variable. Without both, softsusy is used::

      FLEXIBLESUSY_LOOP_LIBRARY=1 models/MSSM/run_MSSM.x --slha-input-file=...

* the setting ``loopLibrary`` of the `Mathematica interface`_, whose
  default is ``0`` (so the environment variable is only read with
  ``loopLibrary -> -1``)::

      handle = FSMSSMOpenHandle[fsSettings -> {loopLibrary -> 1}, ...];
      FSMSSMSet[handle, fsSettings -> {loopLibrary -> 0}];

* in C++, ``Loop_library::set(n)`` (``src/loop_libraries/loop_library.hpp``),
  which the spectrum generator calls with ``FlexibleSUSY[31]`` at the
  start of each run; ``Loop_library::get()`` returns the current
  library.

Each library is initialized when it is chosen for the first time and kept
until the end of the process, so switching back and forth costs nothing.
All later calculations use the new library, including observables and
decays calculated afterwards for a spectrum calculated before. Switch
between calculations, not during one. A number that FlexibleSUSY wasn't
configured with gives a warning, and the current library is kept.

The spectrum, the observables and the decays all use the same library.
Different libraries can therefore move the DR-bar parameters and pole
masses in the last digits.

Which library to use
====================

**Decays:** the loop-induced decays (h -> gamma gamma, h -> g g,
h -> Z gamma, ...) need 3-point functions at non-zero momenta and are
only calculated with COLLIER or LoopTools. With softsusy or fflite
FlexibleDecay calculates all other decays, skips the loop-induced ones
and says so in ``DCINFO``; the quantities built from them
(``EFFHIGGSCOUPLINGS``, the normalized effective couplings, HiggsTools,
Lilith) are then missing too. The shipped ``LesHouches.in.<M>`` files
use ``31 0``, so set ``31 1`` (or ``2``) to get these decays. See
`FlexibleDecay`_.

**Spectrum and observables:** at the shipped MSSM point
(``models/MSSM/LesHouches.in.MSSM``) all pole masses and observables
agree between the three libraries to the nine digits of the SLHA output,
and the widths of the decays that exist at tree level agree too; Gamma_h
is 8% smaller with softsusy, because the loop-induced decays are missing.
The run times (clang++ -O2, 2026-12) were:

=========== ======================= ========
 library     spectrum + observables  decays
=========== ======================= ========
 softsusy    29 ms                   20 ms
 COLLIER     40 ms                   33 ms
 LoopTools   67 ms                   55 ms
=========== ======================= ========

So a scan can calculate the spectrum and observables with softsusy and
use COLLIER only for the decays of the points of interest. See also
`Running faster`_.

Checking the cancellation of UV divergences
===========================================

With COLLIER and LoopTools the UV-divergent constant
Delta_UV = 2/(4-D) - gamma_E + log(4 pi) of the loop functions can be
changed at run time::

    Loop_library::get().set_delta_uv(1.0);  // returns false for softsusy and fflite

Physical results must not depend on it. The tests
``test_<M>_uv_finiteness`` (from ``test/test_uv_finiteness.cpp.in``,
built when COLLIER is configured) use this to check that all observables
of a model (a_l, EDMs, l -> l' gamma, l -> 3l', mu -> e conversion) are
UV finite, for the models in ``UV_FINITENESS_MODELS`` in
``test/module.mk``. To check a new model or observable, add the model
there with an input ``test/data/uv_finiteness/<M>.in.spc``.

Adding a library
================

A new library implements ``Loop_library_interface``
(``src/loop_libraries/loop_library_interface.hpp``): the single
coefficients A0, B0, ..., D33 and the functions ``A``, ``B``, ``C`` and
``D``, which fill all tensor coefficients of an N-point function at once,
with squared momenta, squared (complex) masses and the squared
renormalization scale as arguments, in the order of LoopTools. The steps
to register it and to teach ``configure`` about it are in
`Adding a loop library`_.

.. _SOFTSUSY: https://softsusy.hepforge.org
.. _COLLIER: https://collier.hepforge.org
.. _LoopTools: http://www.feynarts.de/looptools
.. _`Mathematica interface`: librarylink.rst
.. _`FlexibleDecay`: observables/FlexibleDecay.rst
.. _`Running faster`: performance.rst
.. _`Adding a loop library`: add_loop_library.rst
