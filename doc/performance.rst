Running faster: settings for parameter scans
============================================

.. contents:: Table of Contents

In a parameter scan the spectrum generator runs many times, so its run
time matters. This page collects what makes a run faster: the input
settings, the code generation options, the compiler and its flags, and
the way the spectrum generator is called.

Most of the time is spent in what the run calculates, so the input
settings usually have the largest effect, followed by the choice of
compiler. Compiler flags gain less.

Input settings
--------------

Switch off what the scan doesn't need.  The entries are described in
`SLHA input parameters`_ and, for the decays, in `FlexibleDecay`_.

``Block FlexibleSUSY``:

========================================== ===================================================
Entry                                      Setting for a scan
========================================== ===================================================
2 (BVP solver)                             1 or 2: one solver; with 0, a point for which the first solver
                                           fails is calculated again with the next one
3 (SM pole masses)                         0, unless needed
4, 5 (pole mass and EWSB loop order)       lower only if the precision loss is acceptable; keep them equal
6 (beta function loop order)               2: the 3-loop beta functions (where available, e.g. the soft
                                           parameters of the MSSM) are a large part of the RG running
7, 24 (threshold corrections)              lower orders make the low-scale matching cheaper
8-11, 26-30 (Higgs 2-, 3-, 4-loop parts)   switch off those not needed; the 3-loop parts are expensive
15 (observables)                           0, unless needed
32 (anomalous magnetic moments)            0 or 1, if the 2-loop parts aren't needed
31 (loop library)                          0 (softsusy) is fastest for the spectrum; the decays need
                                           1 (COLLIER) or 2 (LoopTools)
========================================== ===================================================

``Block FlexibleDecay``:

* ``0 0`` switches the decays off. They can be calculated afterwards
  for the points that pass the other constraints.
* ``2 0`` calculates the decays at leading order, without the
  higher-order SM corrections.
* ``4`` selects the off-shell decays into two vector bosons; 0 avoids
  the off-shell phase-space integrals.
* ``5``-``8`` (effective couplings, HiggsTools, Lilith): 0 unless
  needed.

Code generation options
-----------------------

Leaving parts out of the generated code saves both run time and
compile time. In the model file (``models/<M>/FlexibleSUSY.m``,
see `FlexibleSUSY model file`_):

* ``FSCalculateDecays = False;`` if the decays aren't needed,
* ``FSUnitarityConstraints = False;`` if the unitarity constraints
  aren't needed,
* only the needed entries in ``ExtraSLHAOutputBlocks`` (observables),
* only one solver in ``FSBVPSolvers``,
* no higher-order flags that the scan doesn't need (e.g.
  ``UseMSSM3LoopRGEs``, Himalaya, the 3-loop Higgs mass corrections).

Compiler and compiler flags
---------------------------

The default flags are ``-std=c++20 -O2 -fPIC``. Other flags are set
with ``configure``:

.. code-block:: shell

   ./configure --with-cxx=clang++ \
      --with-cxxflags="-std=c++20 -O3 -march=native -fPIC -flto=thin" \
      --with-shared-ldflags="-flto=thin -O3 -march=native" \
      ...

``--with-shared-ldflags`` sets the flags with which the executables
are linked (with ``--enable-static``: ``--with-static-ldflags``), so
link-time optimization (LTO) flags go there as well as into
``--with-cxxflags``.

Measurement
```````````

MRSSM2 with the shipped ``LesHouches.in.MRSSM2``, with the loop
library COLLIER (``FlexibleSUSY[31] = 1``), all observables
(``FlexibleSUSY[15] = 1``: a_mu, EDMs, l -> l' gamma, l -> 3l', mu-e
conversion) and the decays with the default settings; median wall
time of 40 runs of ``run_MRSSM2.x`` (``hyperfine``), clang++ 23,
g++ 16, glibc 2.44, AMD Ryzen 7 7700X (December 2026):

==================================================== ========= =================
Build                                                Run time  Relative to default
==================================================== ========= =================
clang++ ``-O2`` (default flags)                      241 ms    1.00
clang++ ``-O3 -march=native``                        234 ms    1.03
clang++ ``-O3 -march=native -flto=thin``             196 ms    1.23
clang++ ``-O2``, glibc malloc settings (see below)   198 ms    1.22
clang++ ThinLTO and glibc malloc settings            183 ms    1.32
g++ ``-O2``                                          336 ms    0.72
g++ ``-O3 -march=native``                            297 ms    0.81
g++ ``-O3 -march=native -flto=auto``                 299 ms    0.81
==================================================== ========= =================

Of the 241 ms of the default build, about 70 ms go to the spectrum,
95 ms to the observables and 80 ms to the decays. The g++ times were
measured in a separate set of runs (minimum of 25 runs), so compare them
with each other and with clang++ only to a few percent.

* **The compiler matters most:** the code compiled with clang++ ran 1.4
  times faster than with g++, mostly in the spectrum and the decays.
* ``-O3 -march=native`` gained 3% with clang++ and 12% with g++.
  ``-march=native`` ties the executable to the CPU it was compiled on,
  which matters on a cluster with different CPUs.
* **LTO** gained 23% with clang++ (ThinLTO, ``-flto=thin``) and nothing
  with g++. Most of the gain is in fewer heap allocations (see below);
  the calculation itself got 9% faster. With clang++, LTO with the
  system linker needs the LLVM gold plugin (``LLVMgold.so``, installed
  in ``bfd-plugins`` so that ``ar`` can index the bitcode objects), or
  ``lld`` and ``llvm-ar``. ThinLTO didn't make the compilation of MRSSM2
  slower.
* The results didn't change: the output of clang++ and g++ at ``-O2``
  is identical, and ``-march=native`` (FMA instructions) changes only
  the rounding, visible only in quantities that are zero up to rounding
  (here the flavour-violating entries of a point without flavour
  violation in the input).
* Don't use ``-ffast-math``: the code relies on ``std::isfinite`` and
  checks for NaN, which it breaks without a warning.

The external libraries (COLLIER, LoopTools, HiggsTools, ...) are compiled
separately and don't take these flags.

Heap allocations (glibc)
````````````````````````

With glibc, each run of the default build spent 44 of 242 ms in the
kernel, in 35000 page faults: the memory allocator returns the top of
the heap to the system as soon as more than 128 kB of it are free, and
has to request it again at the next allocation. Raising its thresholds
with glibc's tunables avoids this, without recompiling and without
changing any result:

.. code-block:: shell

   export GLIBC_TUNABLES=glibc.malloc.trim_threshold=268435456:glibc.malloc.top_pad=67108864:glibc.malloc.mmap_threshold=268435456

This reduced the page faults to about 1000 and the run time by 18%
(table above). It applies to every program started from this shell.
The effect was measured for ``run_<M>.x``, which runs one point per
process; a program that calculates many points in one process may
already reuse its heap.

Almost all of these page faults came from COLLIER's 4-point functions
at vanishing external momenta (box diagrams of mu -> 3e and mu-e
conversion), where COLLIER expands in the vanishing Gram determinant
and allocates and frees large arrays on each call. Since FlexibleSUSY
2.9.1 these functions are calculated in closed form instead: the same
MRSSM2 point then runs in 177 ms (11000 page faults) with the default
build, and the glibc tunables no longer gain anything there. They may
still help with other allocation-heavy external libraries.

Calling the spectrum generator
------------------------------

* **Parallel runs:** points are independent, so run one process per
  core. Multi-threading inside one point (``--enable-threads``) is
  switched off when COLLIER or LoopTools are used, as they aren't
  thread safe.
* **One process for many points:** a call of ``run_<M>.x`` per point
  also writes and parses SLHA files. Starting the executable itself
  takes only a few ms, but for fast setups the file handling can be
  noticeable. The `LibraryLink documentation`_ describes how to
  calculate many points from Mathematica with one handle; from C++ the
  model classes can be used directly.
* **Measure first:** the most expensive part depends on the model and
  the settings. ``hyperfine -N`` compares the run time of setups and
  builds, and ``valgrind --tool=callgrind`` or ``perf`` show where the
  time goes.

.. _`SLHA input parameters`: slha_input.rst
.. _`FlexibleDecay`: observables/FlexibleDecay.rst
.. _`FlexibleSUSY model file`: model_file.rst
.. _`LibraryLink documentation`: librarylink.rst
