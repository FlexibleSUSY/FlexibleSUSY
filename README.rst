.. sectnum::

============
FlexibleSUSY
============

|release| |commits-since| |static-analysis| |tests|

.. |release| image:: https://img.shields.io/github/v/release/FlexibleSUSY/FlexibleSUSY
.. |commits-since| image:: https://img.shields.io/github/commits-since/FlexibleSUSY/FlexibleSUSY/latest/development
   :alt: GitHub commits since latest release (by SemVer including pre-releases)
.. |static-analysis| image:: https://github.com/FlexibleSUSY/FlexibleSUSY/workflows/static%20analysis/badge.svg?branch=development
   :target: https://github.com/FlexibleSUSY/FlexibleSUSY/actions/workflows/static-analysis.yml
.. |tests| image:: https://github.com/FlexibleSUSY/FlexibleSUSY/actions/workflows/tests.yml/badge.svg?branch=development
   :target: https://github.com/FlexibleSUSY/FlexibleSUSY/actions/workflows/tests.yml

.. image:: doc/images/FS-logo.png
   :align: right

FlexibleSUSY provides Mathematica and C++ code to create spectrum
generators for supersymmetric and non-supersymmetric models.  It is
designed for generating fast and modular C++ code, allowing for easy
modification, extension and reuse.

* Homepage:                https://flexiblesusy.hepforge.org
* Mailing list:            flexiblesusy@projects.hepforge.org
* Source code repository:  https://github.com/FlexibleSUSY
* Bug reports:             https://github.com/FlexibleSUSY/FlexibleSUSY/issues
* References: [1406.2319]_, [1609.00371]_, [1710.03760]_, [2204.05285]_

  If you use **FlexibleSUSY** in your work please cite [1406.2319]_
  and [1710.03760]_.

  If you use the **FlexibleEFTHiggs** approach in your work please
  cite [1609.00371]_ and [1710.03760]_.

  If you use **FlexibleSUSY+Himalaya** or Himalaya_ in your work,
  please cite [1005.5709]_, [1708.05720]_, [1807.03509]_ and
  [1910.03595]_.

  If you use **FlexibleSUSY+GM2Calc** in your work, please cite
  [1510.08071]_ and (if appropriate) [2110.13238]_.

  If you use **FlexibleDecay** in your work, please cite [2106.05038]_ and
  [1211.2099]_. If you compute Higgs-physics constrainst using HiggsTools or
  Lilith please also cite [2603.12119]_ and (as appropriate) [2210.09332]_ or
  [1502.04138]_, [1908.03952]_, [2012.11408]_.

  If you use the W boson pole mass prediction in FlexibleSUSY 2.7.0
  (or later), please cite [2204.05285]_.

  If you use **NPointFunctions** in your work, please cite [2402.14630]_.

  If you use unitarity constraints please cite [XXXX.XXXXX]_ and necessarily
  [1805.07306_].

  FlexibleSUSY depends on SARAH_ and contains components from
  SOFTSUSY_. Therefore, please also cite the following publications
  along with FlexibleSUSY:

  - **SARAH** [0909.2863]_, [1002.0840]_, [1207.0906]_, [1309.7223]_
  - **SOFTSUSY** [hep-ph:0104145]_, [1311.7659]_

  The list of references in BibTeX format can be found in
  `<doc/references.bib>`_.

.. contents:: Table of Contents
   :depth: 2


Quick start
===========

To see which of the required and optional packages are installed, run

.. code-block:: shell

    bash .claude/skills/install/check_env.sh

With `Claude Code`_, you can ask it to install FlexibleSUSY instead
(see `Installing with Claude Code`_).

Install required libraries and packages (if not already done)

.. code-block:: shell

    sudo apt-get install g++ gfortran make cmake pipx libgsl-dev libeigen3-dev
    pipx install conan     # elsewhere also: pip install conan
    conan profile detect
    conan install . --build=missing -pr:h ./conan_profile
    ./install-sarah

If ``conan`` isn't found after ``pipx install``, run ``pipx
ensurepath`` and open a new shell.

The example below uses the 3-loop corrections from Himalaya_, which
Conan doesn't provide; install it as described in `Installation of
Himalaya (optional)`_, for example into ``~/Himalaya``.

Build a spectrum generator (here: HSSUSY [1710.03760]_
[1804.09410]_)

.. code-block:: shell

    ./createmodel --name=HSSUSY
    ./configure --with-models=HSSUSY \
       --with-himalaya-incdir=$HOME/Himalaya/include \
       --with-himalaya-libdir=$HOME/Himalaya/lib
    make -j4

Run the spectrum generator

.. code-block:: shell

    ./models/HSSUSY/run_HSSUSY.x --slha-input-file=model_files/HSSUSY/LesHouches.in.HSSUSY


Building FlexibleSUSY
=====================

Requirements
------------

* C++20 compiler (g++ >= 10.1.0, or clang++ >= 10.0.0 with libstdc++ >= 10;
  on macOS Apple clang with its libc++, tested with Xcode 16 on Apple
  Silicon; Intel's icpx is LLVM-based and counts as clang++, the classic
  icpc is not supported)
* Fortran compiler (gfortran, ifort, ifx or flang)
* `Mathematica/Wolfram Engine`_ (version 11.0 or higher)
* SARAH_ (version 4.11.0 or higher)
* Boost_ (version 1.62.0 or higher, except 1.64)
* `Eigen 3`_ (version 3.3 or higher)
* `GNU scientific library`_ (version 2.0 or higher)

Optional:

* FeynArts_ (version 3.10 or higher)
* FormCalc_ (version 9.8 or higher)
* GM2Calc_ (version 2.1.0 or higher)
* LoopTools_ (version 2.8 or higher)
* HiggsTools_ (version 1.1.4 or higher)
* Lilith_ (requires Python3 development files)
* pybind11_ (for the Python module of each model, see `Python interface`_;
  the C++ headers are needed, which some distributions ship separately,
  e.g. as ``pybind11-devel``; tested with 2.6.2 to 3.1.0; pybind11 3.1
  and later need Python 3.9 or higher)
* COLLIER_
* Himalaya_ (version 2.0.0 or higher)
* TSIL_

The script ``.claude/skills/install/check_env.sh`` reports which of
these are installed, with their versions, and whether the C++ compiler
supports the C++20 features FlexibleSUSY uses.  It only reads and
changes nothing.  With ``--no-math`` it doesn't start a Mathematica
kernel; otherwise it starts one to check the Mathematica version, the
licence limits, SARAH, FeynArts and FormCalc.  The script
``.claude/skills/install/latest_versions.sh`` prints the newest release
of each dependency with its download URL.

Installing with Claude Code
---------------------------

The repository contains a `Claude Code`_ skill, ``install``, which
guides the installation: it asks which models and features you need,
runs the check above, proposes the commands for the missing packages
(commands that change the system, such as ``sudo apt-get install``,
only after your confirmation), builds the optional libraries you want
in a directory you choose, configures and builds a first model and
checks its output.  Start ``claude`` in the FlexibleSUSY directory and
ask it to install FlexibleSUSY, or type ``/install``.  See `Working on
FlexibleSUSY with Claude Code`_.  Mathematica or the Wolfram Engine
must be installed and activated by you.

Installation of required/optional libraries
-------------------------------------------

The required libraries Boost_, `Eigen 3`_ and `GNU scientific library`_ and the
optionally required Python3 development files can usually be installed via the
package manager of the operating system.
On Debian/Ubuntu one may run for example

.. code-block:: shell

    sudo apt-get install libboost-all-dev libeigen3-dev libgsl-dev python3-dev

On macOS, the libraries and the Fortran compiler (from GCC) can be
installed with Homebrew_.  Homebrew's directories are not searched by
default, so they are passed to ``configure``:

.. code-block:: shell

    brew install gcc boost eigen gsl
    ./configure --with-cxx=clang++ --with-fc=gfortran \
       --with-boost-incdir="$(brew --prefix boost)/include" \
       --with-boost-libdir="$(brew --prefix boost)/lib" \
       --with-eigen-incdir="$(brew --prefix eigen)/include/eigen3" \
       --with-gsl-config="$(brew --prefix gsl)/bin/gsl-config"

The required and optional libraries Boost_, `Eigen 3`_, GM2Calc_ and
TSIL_ can be also installed using the Conan_ package manager (version
2).  If not already installed, Conan can be installed with pip

.. code-block:: shell

    pip install conan
    conan profile detect

To install these libraries, run in the FlexibleSUSY directory

.. code-block:: shell

    conan install . --build=missing -pr:h ./conan_profile

The profile ``conan_profile`` adds settings that some of the packages
need to build with current compilers.  The libraries are
installed as shared libraries, so before running FlexibleSUSY's tests
or programs, add them to the library path with

.. code-block:: shell

    source conanrun.sh

On macOS, ``DYLD_LIBRARY_PATH``, which ``conanrun.sh`` sets, is
removed from the environment of system programs such as ``make`` and
``/bin/sh``, so the tests run by ``make`` don't find the Boost
libraries.  Build with the path to them stored in the programs
instead:

.. code-block:: shell

    make CXX="clang++ -Wl,-rpath,$(PKG_CONFIG_PATH=. pkg-config --variable=libdir boost)"

The `GNU scientific library`_, LoopTools_, COLLIER_ and Himalaya_
must be installed in another way.

If the required libraries are installed via Conan or the operating
system's package manager, they will be found automatically by
FlexibleSUSY's ``configure`` script, see below.

Installation of SARAH
---------------------

FlexibleSUSY requires SARAH to be installed and to be loadable with
the ``Needs["SARAH`"]`` command from inside Mathematica.  We recommend
the following setup, after downloading ``SARAH-<version>.tar.gz`` from
https://sarah.hepforge.org/downloads/ into ``~/.Mathematica/Applications/``

.. code-block:: shell

    SARAH_VERSION=4.15.5
    cd ~/.Mathematica/Applications/
    tar -xf SARAH-${SARAH_VERSION}.tar.gz
    ln -s ${PWD}/SARAH-${SARAH_VERSION}/ SARAH

    cd ~/.Mathematica/Kernel/
    echo "AppendTo[\$Path, \"${HOME}/.Mathematica/Applications/SARAH/\"];" >> init.m

All the above steps can be executed at once with the ``install-sarah``
script

.. code-block:: shell

    ./install-sarah

These paths are for Mathematica up to version 14.0 on Linux.  In
general the directory is Mathematica's ``$UserBaseDirectory``, e.g.
``~/.Wolfram`` for Mathematica 14.1 or newer and ``~/.WolframEngine``
for the Wolfram Engine (on macOS ``~/Library/Mathematica``,
``~/Library/Wolfram`` and ``~/Library/WolframEngine``).  Print it with
``$UserBaseDirectory`` in a Mathematica session, and choose it in the
script with ``--flavour=Wolfram`` or ``--flavour=WolframEngine``.

See ``./install-sarah --help`` for more options.  hepforge.org may
answer downloads by programs such as ``wget`` and ``curl`` with a page
that checks for a web browser instead of the tarball; ``install-sarah``
then stops with "not a gzip-compressed tarball".  In this case download
the tarball in a web browser and pass it to the script:

.. code-block:: shell

    ./install-sarah --tarball=$HOME/Downloads/SARAH-4.15.5.tar.gz

Installation of FeynArts/FormCalc (optional)
--------------------------------------------

If you want FlexibleSUSY to use FeynArts_ or FormCalc_ you will need
to install these packages first.  Also — as with SARAH — they need to
be loadable with the ``Needs[]`` command from inside Mathematica.  We
recommend using the installation script ``FeynInstall`` provided on
the FeynArts web page. e.g.

.. code-block:: shell

    cd ~/.local
    wget http://www.feynarts.de/FeynInstall
    chmod 755 FeynInstall
    ./FeynInstall

which will install the latest versions of FeynArts, FormCalc and
LoopTools in the ``~/.local/`` directory as well as configure
Mathematica to find these packages.  Note that running the
``FeynInstall`` script might require user intervention.

Installation of Himalaya (optional)
-----------------------------------

Himalaya_ provides the 3-loop corrections to the Higgs mass in the
MSSM and to the quartic Higgs coupling in high-scale MSSM models.  It is
used by the models whose names contain ``Himalaya`` and, with its
default input (``EXTPAR 100 = 3``), by HSSUSY: built without
Himalaya, HSSUSY stops with "The 3-loop corrections to lambda require
Himalaya".  Himalaya needs CMake, Eigen 3 and a Fortran compiler, and
can be installed into ``~/Himalaya`` with (take the newest version
from the Himalaya_ page)

.. code-block:: shell

    HIMALAYA_VERSION=4.3.1
    cd /tmp
    wget -O - https://github.com/Himalaya-Library/Himalaya/archive/refs/tags/${HIMALAYA_VERSION}.tar.gz | tar -xzf -
    cmake -S Himalaya-${HIMALAYA_VERSION} -B Himalaya-build \
       -DCMAKE_INSTALL_PREFIX=$HOME/Himalaya -DCMAKE_INSTALL_LIBDIR=lib \
       -DCMAKE_INSTALL_RPATH=$HOME/Himalaya/lib \
       -DBUILD_EXAMPLES=OFF -DENABLE_MATHEMATICA=OFF
    cmake --build Himalaya-build -j4
    cmake --install Himalaya-build
    cd -

(``CMAKE_INSTALL_RPATH`` lets ``libHimalaya.so`` find ``libDSZ.so`` at
run time; without it, programs fail on Debian and Ubuntu with "error
while loading shared libraries: libDSZ.so".)  Then pass its
directories to FlexibleSUSY's ``configure``:

.. code-block:: shell

    ./configure --with-himalaya-incdir=$HOME/Himalaya/include \
       --with-himalaya-libdir=$HOME/Himalaya/lib ...

Building a FlexibleSUSY model
-----------------------------

0. Before you setup a FlexibleSUSY model, you have to provide a SARAH
   model file.  To make it available in FlexibleSUSY, you can put it
   either into FlexibleSUSY's SARAH model directory
   ``FlexibleSUSY/sarah/<model>/`` or directly into SARAH's own model
   directly ``SARAH/Models/<model>/``.  Here ``<model>`` is the name
   of your model (e.g. MSSM, NMSSM, etc.).  Note, that there are
   already plenty of pre-installed model files in FlexibleSUSY's and
   SARAH's model directories that can be used.

   With `Claude Code`_, the SARAH and FlexibleSUSY model files of a new
   model can be created interactively from a physics description, see
   `Creating a model with Claude Code`_.

1. Create a new or re-initialize an existing FlexibleSUSY model

   .. code-block:: shell

       ./createmodel --name=<model>

   See ``./createmodel --help`` for more details.  Afterwards there will
   be

   * a model directory ``models/<model>/``
   * a makefile module ``models/<model>/module.mk``
   * a Mathematica start script ``models/<model>/start.m``
   * and a FlexibleSUSY model file ``models/<model>/FlexibleSUSY.m``

   To modify the model details (input parameters, boundary conditions,
   etc.), edit the FlexibleSUSY model file
   ``models/<model>/FlexibleSUSY.m``.  For more details see the
   documentation of the `FlexibleSUSY model file`_ and
   `FlexibleEFTHiggs`_.

2. Create the Makefile and register your model(s)

   .. code-block:: shell

       ./configure --with-models=<model>

   Multiple models can be specified, separated by a comma.  See
   ``./configure --help`` for more options.

3. Compile FlexibleSUSY with your model::

       make

   Use ``make -j<N>`` to use ``<N>`` CPU cores.  Each build step is
   printed with a counter ``[<step>/<total>]`` (switched off with
   ``make PROGRESS=0``), and ``make VERBOSE=1`` prints the commands.
   When ``make`` is executed, Mathematica is called, which generates
   the C++ code for the specified models.  All C++ source files are
   written to the directory ``models/<model>/``.  When ``make`` has
   finished, the following spectrum generator(s) are available for
   each specified model:

   * ``models/<model>/run_<model>.x``: command line spectrum generator
   * ``models/<model>/run_<model>.m``: Mathematica interface
   * ``models/<model>/flexiblesusy_<model>*.so``: Python module, if
     configured with ``--with-python=<interpreter>`` (see `Python interface`_)

Example

.. code-block:: shell

    ./createmodel --name=HSSUSY
    ./configure --with-models=HSSUSY
    make -j4

    ./models/HSSUSY/run_HSSUSY.x --slha-input-file=model_files/HSSUSY/LesHouches.in.HSSUSY


Using FlexibleSUSY
==================

Available models
----------------

FlexibleSUSY ships with many pre-generated models.  The `list of
models`_ gives each of them with a one-sentence description and the
feature of FlexibleSUSY it illustrates.  The following table includes
the models with a detailed documentation.

======================== ====================================
 Model                    Description
======================== ====================================
 `HSSUSY`_                high-scale MSSM (pure EFT)
 `MSSMEFTHiggs`_          high-scale MSSM (FlexibleEFTHiggs)
 `NUHMSSMNoFVHimalaya`_   fixed-order MSSM
======================== ====================================

.. _`HSSUSY`: doc/models/HSSUSY.rst
.. _`MSSMEFTHiggs`: doc/models/MSSMEFTHiggs.rst
.. _`NUHMSSMNoFVHimalaya`: doc/models/NUHMSSMNoFVHimalaya.rst
.. _`list of models`: doc/models.rst


Command line
------------

For each model FlexibleSUSY creates an executable
``models/<model>/run_<model>.x`` that can be run from the command
line.  The executable accepts the input in the SLHA format, for
example in form of a file

.. code-block:: shell

    ./models/MSSM/run_MSSM.x \
       --slha-input-file=models/MSSM/LesHouches.in.MSSM \
       --slha-output-file=LesHouches.out.MSSM

or as a stream

.. code-block:: shell

    cat models/MSSM/LesHouches.in.MSSM \
       | ./models/MSSM/run_MSSM.x --slha-input-file=- --slha-output-file=LesHouches.out.MSSM

For a documentation of FlexibleSUSY-specific switches in the SLHA
input see the section on `SLHA input parameters`_.

By default the executable writes the output in SLHA format to stdout.
The output can also be appended to an SQLite database

.. code-block:: shell

    ./models/MSSM/run_MSSM.x \
       --slha-input-file=models/MSSM/LesHouches.in.MSSM \
       --slha-output-file=LesHouches.out.MSSM \
       --database-output-file=points.db

See ``models/<model>/run_<model>.x --help`` for further options.


Mass spectrum and renormalization group running
```````````````````````````````````````````````

The pole mass spectrum and the RG flow can be written to text files
for easy plotting.  In the MSSM for example these text files can be
generated via

.. code-block:: shell

    ./models/MSSM/run_MSSM.x \
       --slha-input-file=model_files/MSSM/LesHouches.in.MSSM \
       --rgflow-output-file=MSSM_rgflow.dat \
       --spectrum-output-file=MSSM_spectrum.dat

The generated files ``MSSM_rgflow.dat`` and ``MSSM_spectrum.dat`` can
be plotted for example with the gnuplot scripts in the model
directory

.. code-block:: shell

    gnuplot -persist -e "filename='MSSM_spectrum.dat'" \
       models/MSSM/MSSM_plot_spectrum.gnuplot

    gnuplot -persist -e "filename='MSSM_rgflow.dat'" \
       models/MSSM/MSSM_plot_rgflow.gnuplot

The gnuplot scripts are just for illustration and currently plot all
running parameters, regardless of their mass dimension, so the
resulting plot is not particularly informative.  However, one may
easily adapt the scripts to plot any chosen subset of the parameters.


Mathematica interface
---------------------

FlexibleSUSY can be called from within Mathematica using Wolfram's
LibraryLink.  By default, FlexibleSUSY creates a LibraryLink library
for each spectrum generator.  The generated library can be found in
``models/<model>/<model>_librarylink.so``, where ``<model>`` is the
model name.

Example

.. code-block:: mathematica

    Get["models/CMSSM/CMSSM_librarylink.m"];

    (* Create a handle to a model given the input parameters.
       See Options[FSCMSSMOpenHandle] for all default options. *)
    handle = FSCMSSMOpenHandle[
      fsSettings -> { precisionGoal -> 1.*^-4 },
      fsSMParameters -> { Mt -> 173.3 },
      fsModelParameters -> {
          m0 -> 125, m12 -> 500, TanBeta -> 10, SignMu -> 1, Azero -> 0 }
    ];

    (* calculate pole mass spectrum *)
    FSCMSSMCalculateSpectrum[handle];

    (* calculate observables *)
    FSCMSSMCalculateObservables[handle];

    (* close the model handle *)
    FSCMSSMCloseHandle[handle];

For each model, FlexibleSUSY creates an example Mathematica script
which illustrates the use of the Mathematica interface.  The generated
example can be found in ``models/<model>/run_<model>.m`` which can be
run for example as

.. code-block:: shell

    math -run "<< \"models/<model>/run_<model>.m\""

Before running it, the model parameters in the script should be set to
reasonable values.  More advanced examples can be found in the
FlexibleSUSY documentation.

Note: In order to compile the library, Mathematica must be installed.
To disable the LibraryLink interface, configure with
``--disable-librarylink``.

Further details and examples can be found in the `LibraryLink
documentation`_.

.. _`LibraryLink documentation`: doc/librarylink.rst

Python interface
----------------

The package ``flexiblesusy`` in ``python/`` runs the spectrum generators
from Python 3 (version 3.8 or higher; numpy is optional).  It calculates
with a Python module for each model, built when FlexibleSUSY is
configured with ``--with-python=<interpreter>`` (needs pybind11_ for that
interpreter).  The spectrum stays in memory, so that observables, decays,
HiggsTools and Lilith can be calculated later, on demand.

The model-specific information (input parameters, particles, SLHA blocks)
is read from ``models/<model>/<model>_metadata.json``, which the code
generation writes.

Example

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

    fs.set_loop_library(fs.LoopLibrary.COLLIER)   # for all calculations
    mssm = fs.Model("MSSM")                # finds models/MSSM
    point = mssm.default_point()           # models/MSSM/LesHouches.in.MSSM
    point = mssm.updated(point, TanBeta=20,
                         settings=dataclasses.replace(point.settings,
                                                      calculate_sm_masses=True),
                         # decays on demand only (on by default)
                         decay_settings=fs.DecaySettings(calculate_decays=False))
    res = mssm.calculate(point)            # spectrum only
    if res.ok and res.pole_masses["hh"][0] > 110:   # 0-based indices
        obs = res.observables()            # calculated now, e.g. obs["amm_Fe_1"]
        dec = res.decays()                 # calculated now, e.g. dec["hh", 0].width

All input parameters of a model are required; settings and SM inputs that
are not given keep the FlexibleSUSY defaults.  The package can also be
installed into a virtual environment with ``pip install -e python/``.
Further details can be found in the `Python interface documentation`_.

.. _`Python interface documentation`: doc/python.rst

Parameter scans
---------------

FlexibleSUSY contains two shell scripts aiming to help the user
performing parameter scans based on SLHA files.

Tabular output
``````````````

The script ``utils/scan-slha.sh`` performs a scan over an input
parameter.

Examples:

To perform a scan over :math:`\tan\beta(M_Z)` in the CMSSM (given in
the SLHA input file in the ``MINPAR[3]`` field) and print out the the
values of :math:`\tan\beta(M_Z)`, :math:`M_h` (``MASS[25]``) and
:math:`y_t(M_{\text{SUSY}})` (``YU[2,2]``) run

.. code-block:: shell

     utils/scan-slha.sh \
        --spectrum-generator=models/CMSSM/run_CMSSM.x \
        --slha-input-file=model_files/CMSSM/LesHouches.in.CMSSM \
        --scan-range=MINPAR[3]=1~30:10 \
        --output=MINPAR[3],MASS[25],YU[2:2]

Alternatively, the SLHA input can be piped into the script as

.. code-block:: shell

    cat model_files/CMSSM/LesHouches.in.CMSSM \
       | utils/scan-slha.sh \
         --spectrum-generator=models/CMSSM/run_CMSSM.x \
         --scan-range=MINPAR[3]=1~30:10 \
         --output=MINPAR[3],MASS[25],YU[2:2]

The spectrum generator executable is specified using the
``--spectrum-generator=`` option.  The parameter to be scanned over as
well as the scan range and the number of steps must be specified using
the ``--scan-range=`` option.  The syntax is

.. code-block:: shell

    --scan-range=<block>[<field>]=<start>~<stop>:<number_of_steps>

Here ``<block>`` is the SLHA block in which the input parameter is to
be found and ``<field>`` is the block entry corresponding to the
parameter.  ``<start>`` and ``<stop>`` define the scan range and
``<number_of_steps>`` define the number of steps.  By default the step
size is linear.  Alternatively, a logarithmic step size can be chosen
by passing ``--step-size=log`` to the script.  See also
``utils/scan-slha.sh --help``.  The parameters to print to the output
stream must be defined using the ``--output=`` option.  The syntax
is

.. code-block:: shell

    --output=<block>[<fields>]

where ``<block>`` is the SLHA block in which the output parameter is to
be read from and ``<field>`` is the block entry corresponding to the
parameter.  To read a matrix element from a block, use a colon ``:`` to
specify the matrix element indices.  Multiple output parameters can be
specified by a comma.

Database output
```````````````

As an alternative, all parameters calculated during a scan can be
written to a SQLite database using the ``scan-database.sh`` script.

Examples

.. code-block:: shell

    utils/scan-database.sh \
       --spectrum-generator=models/CMSSM/run_CMSSM.x \
       --slha-input-file=model_files/CMSSM/LesHouches.in.CMSSM \
       --scan-range=MINPAR[3]=1~30:10 \
       --database-output-file=scan.db

or

.. code-block:: shell

    cat model_files/CMSSM/LesHouches.in.CMSSM \
       | ./utils/scan-database.sh \
         --spectrum-generator=models/CMSSM/run_CMSSM.x \
         --scan-range=MINPAR[3]=1~30:10 \
         --database-output-file=scan.db

The name of the database file must be set using the
``--database-output-file=`` option.  Each parameter point is one row of
the table ``Point``.  Values that are not a number (NaN) are stored as
``NULL``.

Convert SPheno to FlexibleSUSY model file
-----------------------------------------

The script ``utils/convert_SPheno_to_FlexibleSUSY.m`` can help to
convert a SPheno model file (``SPheno.m``) to a FlexibleSUSY model
file (``FlexibleSUSY.m.in``).  The conversion is not perfect, because
it is usually not unique.  Therefore one should check the generated
``FlexibleSUSY.m.in`` file.

Example

.. code-block:: shell

    cat << EOF | math -noprompt > FlexibleSUSY.m.in
    sphenoFile = "~/.Mathematica/Applications/SARAH/Models/MSSM/SPheno.m";
    Get["utils/convert_SPheno_to_FlexibleSUSY.m"];
    EOF


Advanced FlexibleSUSY build options
===================================

Generating source code files only (no compilation)
----------------------------------------------------

If you want to only create the C++ source files for your model, but do
not want to compile the code, you can use the ``--disable-compile``
configure option

.. code-block:: shell

    ./configure --with-models=MSSM --disable-compile
    make

Here, configure will not check for installed compilers or libraries.
It will only search for Mathematica and SARAH.  The execution of
``make`` will stop as soon as all C++ source code files are generated.
See below for how to export the generated source code.


Compile only (don't generate source code)
-----------------------------------------

If you want to only compile already created the C++ source files for
your model, you can use the ``--disable-meta`` configure option

.. code-block:: shell

    ./configure --with-models=MSSM --disable-meta
    make

Here, configure will only check for installed compilers or libraries.
It will not check for Mathematica and SARAH.

This option is useful if you want to generate the source code on one
computer and then transfer the generated code to another computer to
compile it.  This option can also be used with the pre-generated
FlexibleSUSY models, which are provided at the FlexibleSUSY home page.

Warning: Please make sure all C++ source files of your model are
available in the model directory ``models/<model>/``.  Otherwise the
compilation will fail.

The C++ code of a model is regenerated whenever a file in ``meta/`` or
``templates/`` is newer than the model's code, even after a change that
doesn't concern the model.  To compile the existing code once, without
reconfiguring, pass ``ENABLE_META=no`` to make:

.. code-block:: shell

    make ENABLE_META=no

To skip the regeneration of a single model until the next change, mark
its code as up to date:

.. code-block:: shell

    touch models/<model>/00_DELETE_ME_TO_RERUN_METACODE

In both cases the compiled code doesn't contain the changes of
``meta/`` and ``templates/``.


Exporting the generated source code
-----------------------------------

The complete FlexibleSUSY source code, including the generated C++
code for the specified model(s) (but without the Mathematica meta
code), can be exported to a new directory.  The exported source code
is a complete standalone package, with it's own build system.  To
export the code, one has to set the target directory during
configuration via the ``--with-install-dir=`` option.  For example

.. code-block:: shell

    ./configure --with-models=<models> --with-install-dir=/path/to/export/directory

Afterwards

.. code-block:: shell

    make install-src

must be executed, which will copy the generated C++ source code for
all ``<models>`` to ``/path/to/export/directory``, together with the
non-model specific source code from ``config/``, ``doc/``, ``fflite/``,
``nlohmann/``, ``slhaea/`` and ``src/``, and the modules from
``model_specific/`` that the models use.  Afterwards, the standalone
package can be built like this

.. code-block:: shell

    cd /path/to/export/directory
    ./configure
    make

It is also possible to create a "model package", which includes only
the generated source code for a given model, but does not contain the
whole FlexibleSUSY build system.  This is useful when the source code
for a model should be generated on one computer and later transferred
to another one to be compiled.  To create such a "model package" run

.. code-block:: shell

    make pack-<model>-src

where ``<model>`` is the name of the model whose generated source code
shall be packed.  After ``make`` has finished, the package file
``<model>.tar.gz`` can be found in the working directory.


Dynamic libraries
-----------------

If you want to create dynamic model libraries (instead of static
libraries, which is the default) you need to pass the
``--enable-shared-libs`` option to the configure script.  The file
name extension for the shared libraries as well as the command to
build them can be overwritten using the ``--with-shared-lib-ext=``
``--with-shared-lib-cmd=``.  parameters.  For example, when Intel
compilers should be used, replace gcc by icx or icpx

.. code-block:: shell

    ./configure --with-models=CMSSM,NMSSM \
       --enable-shared-libs \
       --with-shared-lib-ext=".so" \
       --with-shared-lib-cmd="gcc -shared -o"

**Important remark:**

The libraries are linked to the executables with *absolute* paths.
This means that, if you for example move the FlexibleSUSY directory to
another location, the executables will no longer find the libraries.
To make the executables find the libraries again, you have to relink
them via

.. code-block:: shell

    make clean-executables
    make allexec


Statically linked executables
-----------------------------

External libraries can be linked statically to the spectrum generator
executables by passing ``--enable-static`` to configure.  This is
useful when the executable should be transferred to another computer,
where some libraries are not available.

Example

.. code-block:: shell

    ./configure --with-models=CMSSM --enable-static

If ``--enable-static`` is used, the following linker flags and
additional libraries will be used

.. code-block:: shell

    LDFLAGS = -static
    LDLIBS  = -lquadmath -ldl

These linker-specific flags and additional libraries can be
overwritten using ``--with-static-ldflags=`` and
``--with-static-ldlibs=``

Static linking needs the static versions (``lib<name>.a``) of all
libraries the executables use, including the C library, GSL and,
if enabled, SQLite.  Many distributions don't install them by
default or don't ship them at all, so ``configure`` links a test
program statically and stops with the names of the missing libraries
if that fails.  The Lilith interface can't be used with
``--enable-static``, because its embedded Python loads modules as
shared libraries.

Example

.. code-block:: shell

    ./configure --with-models=CMSSM \
       --enable-static \
       --with-static-ldflags="-static" \
       --with-static-ldlibs="-lquadmath -ldl"

In case of dynamic linking (``--disable-static``, which is the default),
the options ``--with-shared-ldflags=`` and ``--with-shared-ldlibs=`` must
be used to set ``LDFLAGS`` and ``LDLIBS``.


Support for alternative loop libraries
--------------------------------------

The `loop libraries documentation`_ describes the libraries, which
one to use and how to switch between them at run time.

FlexibleSUSY ships with its own implementation of the
Passarino-Veltman 1-loop functions, which have been translated from
SOFTSUSY_.  However, alternative implementations of the 1-loop
functions can be used:

* LoopTools_
* COLLIER_
* FFlite (a thread-safe variant of LoopTools_, shipped with FlexibleSUSY)

The loop function libraries can be enabled by passing
``--with-loop-libraries=`` to the ``configure`` script

.. code-block:: shell

    ./configure --with-loop-libraries=<libraries>

where ``<libraries>`` can be any (or a combination) of ``collier``,
``looptools`` or ``fflite``.

Example

.. code-block:: shell

    ./configure --with-loop-libraries=collier,looptools

When the SLHA input is used, the loop library to use can be selected
by setting the entry of ``FlexibleSUSY[31]`` to ``0`` (= SOFTSUSY),
``1`` ( = COLLIER), ``2`` (= LoopTools) or ``3`` (= FFlite).  See
`SLHA input parameters`_ for details.

Example::

    Block FlexibleSUSY
       31   0    # loop library (0 = SOFTSUSY, 1 = COLLIER, 2 = LoopTools, 3 = FFlite)

When the Mathematica interface is used, the loop library to use can be
selected by setting the value of ``loopLibrary`` appropriately

.. code-block:: mathematica

    FS@ModelName@OpenHandle[
        fsSettings -> {
            loopLibrary -> 0   (* 0 = SOFTSUSY, 1 = COLLIER, 2 = LoopTools, 3 = FFlite *)
        }
    ]

In the following it is described in more detail how to enable these
alternative loop function libraries in FlexibleSUSY.

LoopTools support
`````````````````

It is possible to use LoopTools_ for calculating the loop functions,
instead of using SOFTSUSY's loop functions.  To enable LoopTools,
configure FlexibleSUSY via

.. code-block:: shell

    ./configure --enable-looptools

or

.. code-block:: shell

    ./configure --with-loop-libraries=looptools

To use the LoopTools library and header files from a specific
directory, run ``configure`` via

.. code-block:: shell

    LOOPTOOLS_DIR=/path/to/looptools/build

    ./configure --enable-looptools \
       --with-looptools-incdir=$LOOPTOOLS_DIR \
       --with-looptools-libdir=$LOOPTOOLS_DIR

Note: LoopTools 2.8 or higher is required.
Also, if FlexibleSUSY is compiled with LibraryLink (default) then LoopTools has to be compiled with ``-fPIC`` option.
This is achieved by setting the ``FFLAGS`` variable during LoopTools configuration as

.. code-block:: shell

    FFLAGS="-O3 -fPIC" ./configure

COLLIER support
```````````````

It is possible to use COLLIER_ for calculating the loop functions,
instead of using SOFTSUSY's loop functions.  To enable COLLIER
configure FlexibleSUSY via

.. code-block:: shell

   ./configure --with-loop-libraries=collier

To use the COLLIER library and header files from a specific
directory configure via

.. code-block:: shell

    COLLIER_DIR=/path/to/COLLIER-x.y.z

    ./configure --with-loop-libraries=collier \
       --with-collier-incdir=$COLLIER_DIR/modules \
       --with-collier-libdir=$COLLIER_DIR

Note: versions since COLLIER-1.2.3 were tested so far.
Also, COLLIER static library should be configured with
``-Dstatic=ON -DCMAKE_POSITION_INDEPENDENT_CODE=ON`` flags.

TSIL support
````````````

Some models of FlexibleSUSY require TSIL_, for example `HSSUSY`_.  When
such models are activated (via ``./configure --with-models=<model>``),
FlexibleSUSY requires TSIL to be available.  If TSIL is installed in a
system directory or installed via Conan_, FlexibleSUSY will find the
TSIL automatically.  To use TSIL from a a non-standard directory,
configure FlexibleSUSY like this

.. code-block:: shell

    $TSIL_DIR=/path/to/tsil

    ./configure --enable-tsil \
       --with-tsil-incdir=$TSIL_DIR \
       --with-tsil-libdir=$TSIL_DIR

Note also that TSIL must be compiled with ``-fPIC``, and with GCC 15
or newer with ``-std=gnu17``, as TSIL 1.46 doesn't compile in C23, the
default of these compilers.  This can be achieved by setting in the
TSIL ``Makefile``

.. code-block:: shell

    TSIL_OPT = -O3 -funroll-loops -fPIC -std=gnu17

Linking with other external libraries
-------------------------------------

HiggsTools support
``````````````````

It is possible to check consistency of a BSM Higgs sector with experimental
data using HiggsTools_. To enable HiggsTools, configure FlexibleSUSY as

.. code-block:: shell

    HIGGSTOOLS_DIR=/path/to/higgstools
    ./configure --with-higgstools-incdir=$HIGGSTOOLS_DIR/include \
       --with-higgstools-libdir=$HIGGSTOOLS_DIR/lib64

Note that depending on the system, HiggsTools library is installed either in
`lib` or `lib64` directory. At runtime user has to provide directories
containing HiggsSignals and HiggsBounds datasets (which are downloaded
separatelly from HiggsTools) as

.. code-block:: shell

    models/<model>/run_<model>.x --higgsbounds-dataset=/path/to/HB/datasetdir \
       --higgssignals-dataset=/path/to/HS/datasetdir

Lilith support
``````````````

It is possible to check consistency of a BSM Higgs sector with experimental
data using Lilith_. To enable Lilith, configure FlexibleSUSY as

.. code-block:: shell

    ./configure --with-lilith=/path/to/Lilith

At runtime user can provide the Lilith database `.list` file

.. code-block:: shell

    models/<model>/run_<model>.x --lilith-db=/path/to/Lilith/database/file

If not provided, the default file will be used.

Lilith is called with ``FlexibleDecay[8] = 1`` and needs the
loop-induced Higgs decays, i.e. the loop library Collier or LoopTools.
FlexibleSUSY passes every neutral Higgs boson with a pole mass between
123 and 128 GeV and a non-zero width, with its effective couplings
(block ``EFFHIGGSCOUPLINGS``).  The precision in which Lilith treats a
state depends on its CP property, which is fixed by the model, not by
the parameter point:

* **CP-even states** are passed in the precision ``BEST-QCD``: Lilith
  uses its higher-order QCD predictions for production and decay, and
  only the real parts of the couplings to fermions [1502.04138]_.
* **CP-odd states**, and **all neutral Higgs bosons of CP-violating
  models** (where the CP-even and CP-odd fields mix, e.g. MSSMCPV,
  NMSSMCPV), are passed in the precision ``LO``, where Lilith uses the
  real and imaginary parts of the couplings to fermions.  This holds
  even at a point where the CP violation is negligible.

Both precisions give the same likelihood for SM couplings, but they
differ when the couplings deviate from the SM, e.g. by about 1 in
:math:`\chi^2` for a top Yukawa coupling 10% below its SM value.  The
:math:`\chi^2` of a CP-violating model is therefore not directly
comparable to that of the same point in a CP-conserving model.

Lilith 2 fails in the ``LO`` precision when the couplings to W and Z
bosons differ by less than :math:`10^{-6}` (Lilith-2 pull request #4),
which is the case for every CP-odd state, and for the Higgs bosons of
CP-violating models with only Higgs doublets and singlets.
FlexibleSUSY then passes the two couplings :math:`10^{-6}` below and
above their value, which changes :math:`\chi^2` by less than
:math:`10^{-4}`.

The block ``LILITH`` contains the number of degrees of freedom of the
data, :math:`\chi^2 = -2 \log L` of the point, :math:`\chi^2` of the
SM Higgs boson, and the p-values of their difference for 1 and 2
degrees of freedom.  The SM reference is always calculated for a Higgs
boson with SM couplings and the mass ``FlexibleSUSYInput`` 1 (default
125.09 GeV) in the precision ``BEST-QCD``; as all its reduced couplings
are 1, it would be the same in ``LO``.

Creating an addon
-----------------

A FlexibleSUSY addon is a program or library, which uses parts of the
FlexibleSUSY libraries or the generated models or is integrated into
FlexibleSUSY.  An addon can be created via

.. code-block:: shell

    ./createaddon --name=<addon>

where ``<addon>`` is the name of the addon.  The createaddon script
creates the directory ``addons/<addon>/`` and the corresponding makefile
module ``addons/<addon>/module.mk``.  If an addon has been created with
the above script, the user may edit the makefile module
(``addons/<addon>/module.mk``) to add source files in to the three
variables

.. code-block:: shell

    LIB@ADDON@_SRC  # list of source files to be included in library
    EXE@ADDON@_SRC  # list of source files with a main()
    LIB@ADDON@_HDR  # list of header files

Example

.. code-block:: shell

    LIB@ADDON@_SRC := $(DIR)/file1.cpp
    EXE@ADDON@_SRC := $(DIR)/run.cpp
    LIB@ADDON@_HDR := $(DIR)/file1.hpp

To configure and compile the addon run

.. code-block:: shell

    ./configure --with-addons=<addon>
    make

make compiles all source files and creates the addon library
``addons/<addon>/lib<addon>.a`` (including the object file ``file1.o`` in
the above example) and an executable (``addons/<addon>/run.x`` in the
above example).


Creating the source code documentation
--------------------------------------

FlexibleSUSY's source code documentation (including the generated
source code files) can be generated with Doxygen in HTML or man
format.  To generate the HTML documentation please run

.. code-block:: shell

    make doc-html

The generated HTML index file can then be found in
``doc/html/index.html`` and can be viewed with any HTML browser, e.g.

.. code-block:: shell

    firefox doc/html/index.html

To generate the man documentation please run

.. code-block:: shell

    make doc-man

The generated man pages can then be found in ``doc/man/man3/`` and can
be viewed as

.. code-block:: shell

    man doc/man/man3/model_file_options.3


Cleaning
--------

There are several make targets to remove generated files, compiled
object files, libraries or executables::

    make clean      # deletes all .d .o .a .x files

    make distclean  # does `clean` and `clean-generated`
                    # and deletes in addition:
                    # Makefile flexiblesusy-config config.*
                    # config/list_sarah_model_files.sh

    make clean-dep  # deletes all .d files

    make clean-executables # deletes all .x files

    make clean-generated   # deletes generated files

    make clean-lib  # deletes all libraries

    make clean-obj  # deletes all .o files

For each model ``<model>`` or addon there are specific clean targets
to remove model-specific files::

    make clean-<model>     # deletes .d .o .a .x files

    make distclean-<model> # same as `make clean-<model> clean-<model>-src`

    make clean-<model>-dep # deletes .d files

    make clean-<model>-lib # deletes model library

    make clean-<model>-obj # deletes .o files

    make clean-<model>-src # deletes generated files


Package content
===============

In the following all sub-directories within the FlexibleSUSY package
are listed:

* ``addons/`` contains addons for FlexibleSUSY

* ``config/`` contains helper scripts and makefile modules for the
  build system

* ``doc/`` contains the FlexibleSUSY documentation

* ``examples/`` contains examples how to build you own spectrum
  generator based on FlexibleSUSY

* ``fflite/`` contains an alternative implementation of the
  Passarino-Veltman loop functions, based on FF

* ``meta/`` contains the Mathematica meta code which generates the
  spectrum generators.  See the `meta code documentation`_ for more
  details.

* ``model_files/`` contains default model files for some frequently
  used models (SM, SplitMSSM, MSSM, NMSSM, SMSSM, UMSSM, etc.)

* ``model_specific/`` contains model-specific higher order corrections
  for the MSSM, NMSSM, SM and SplitMSSM from the literature

* ``models/`` This is the output directory where the generated C++
  code for the spectrum generators will be stored.

* ``nlohmann/`` contains the nlohmann_ JSON library

* ``Output/`` contains SARAHs model-specific output files

* ``python/`` contains the Python interface (package ``flexiblesusy``)

* ``sarah/`` contains SARAH model files shipped with FlexibleSUSY

* ``slhaea/`` contains the slhaea_ SLHA reader library

* ``src/`` contains model-independent FlexibleSUSY C++ source code

* ``templates/`` contains C++ template files for the spectrum generators

* ``test/`` contains the FlexibleSUSY test suite

* ``utils/`` contains some utility scripts to perform scans or extract
  data from SLHA files


Further reading
===============

* `FlexibleSUSY model file`_
* `FlexibleEFTHiggs`_
* `LibraryLink documentation`_
* `Python interface documentation`_
* `meta code documentation`_
* `SLHA input parameters`_
* `Observables`_
* `Neutral gauge bosons in models with an extra U(1)`_
* `Running faster: settings for parameter scans`_


References
==========

.. _slhaea: https://github.com/fthomas/slhaea
.. _GM2Calc: https://github.com/GM2Calc/GM2Calc
.. _SARAH: http://sarah.hepforge.org
.. _SOFTSUSY: http://softsusy.hepforge.org
.. _Boost: http://www.boost.org
.. _Conan: https://conan.io/
.. _Homebrew: https://brew.sh/
.. _Eigen 3: http://eigen.tuxfamily.org
.. _FeynArts: http://www.feynarts.de
.. _FormCalc: http://www.feynarts.de/formcalc
.. _GNU scientific library: http://www.gnu.org/software/gsl
.. _HiggsTools: https://gitlab.com/higgsbounds/higgstools
.. _Lilith: https://github.com/sabinekraml/Lilith-2
.. _pybind11: https://github.com/pybind/pybind11
.. _`Mathematica/Wolfram Engine`: https://www.wolfram.com
.. _LoopTools: http://www.feynarts.de/looptools
.. _COLLIER: https://collier.hepforge.org
.. _Himalaya: https://github.com/Himalaya-Library/Himalaya
.. _TSIL: https://www.niu.edu/spmartin/tsil
.. _nlohmann: https://github.com/nlohmann/json

.. _`FlexibleSUSY model file`: doc/model_file.rst
.. _`Creating a model with Claude Code`: doc/create_model_with_claude.rst
.. _`Claude Code`: https://docs.claude.com/en/docs/claude-code/overview
.. _`Working on FlexibleSUSY with Claude Code`: doc/claude_code.rst
.. _`FlexibleEFTHiggs`: doc/FlexibleEFTHiggs.rst
.. _`meta code documentation`: doc/meta_code.rst
.. _`SLHA input parameters`: doc/slha_input.rst
.. _`loop libraries documentation`: doc/loop_libraries.rst
.. _`Observables`: doc/observables.rst
.. _`Neutral gauge bosons in models with an extra U(1)`: doc/extra_u1_gauge_bosons.rst
.. _`Running faster: settings for parameter scans`: doc/performance.rst

.. [hep-ph:0104145] `CPC 143 (2002) 305-331 <https://inspirehep.net/record/555481>`_ [`arxiv:hep-ph/0104145 <http://arxiv.org/abs/hep-ph/0104145>`_]
.. [0909.2863] `CPC 181 (2010) 1077-1086 <https://inspirehep.net/record/831371>`_ [`arxiv:0909.2863 <http://arxiv.org/abs/0909.2863>`_]
.. [1002.0840] `CPC 182 (2011) 808-833 <https://inspirehep.net/record/845241>`_   [`arxiv:1002.0840 <http://arxiv.org/abs/1002.0840>`_]
.. [1005.5709] `JHEP 1008 (2010) 104 <https://inspirehep.net/record/856612>`_  [`arxiv:1005.5709 <https://arxiv.org/abs/1005.5709>`_]
.. [1207.0906] `CPC 184 (2013) 1792-1809 <https://inspirehep.net/record/1121136>`_ [`arxiv:1207.0906 <http://arxiv.org/abs/1207.0906>`_]
.. [1211.2099] `Eur. Phys. J. C73 (2013) no. 2, 2310 <https://inspirehep.net/literature/1201957>`_ [`arxiv:1211.2099 <https://arxiv.org/abs/1211.2099>`_]
.. [1309.7223] `CPC 185 (2014) 1773-1790 <https://inspirehep.net/record/1255845>`_ [`arxiv:1309.7223 <http://arxiv.org/abs/1309.7223>`_]
.. [1311.7659] `CPC 185 (2014) 2322 <https://inspirehep.net/record/1266808>`_  [`arxiv:1311.7659 <http://arxiv.org/abs/1311.7659>`_]
.. [1406.2319] `CPC 190 (2015) 139-172 <https://inspirehep.net/record/1299998>`_ [`arxiv:1406.2319 <https://arxiv.org/abs/1406.2319>`_]
.. [1510.08071] `Eur. Phys. J. C76 (2016) no. 2, 62 <https://inspirehep.net/literature/1401235>`_ [`arXiv:1510.08071 <https://arxiv.org/abs/1510.08071>`_]
.. [1609.00371] `JHEP 1701 (2017) 079 <https://inspirehep.net/record/1484857>`_ [`arxiv:1609.00371 <https://arxiv.org/abs/1609.00371>`_]
.. [1708.05720] `Eur. Phys. J. C77 (2017) no. 12, 814 <https://inspirehep.net/record/1617767>`_ [`arxiv:1708.05720 <https://arxiv.org/abs/1708.05720>`_]
.. [1710.03760] `CPC 230 (2018) 145-217 <https://inspirehep.net/record/1629978>`_ [`arXiv:1710.03760 <https://arxiv.org/abs/1710.03760>`_]
.. [1804.09410] `Eur. Phys. J. C78 (2018) no. 7, 573 <https://inspirehep.net/record/1670032>`_ [`arxiv:1804.09410 <https://arxiv.org/abs/1804.09410>`_]
.. [1805.07306] `Eur. Phys. J. C78 (2018) no. 8, 649 <https://inspirehep.net/literature/1673989>`_ [`arxiv:1805.07306 <https://arxiv.org/abs/1805.07306>`_]
.. [1807.03509] `Eur. Phys. J. C78 (2018) no. 10, 874 <https://inspirehep.net/record/1681658>`_ [`arxiv:1807.03509 <https://arxiv.org/abs/1807.03509>`_]
.. [1910.03595] `Eur. Phys. J. C80 (2020) no. 3, 186 <https://inspirehep.net/record/1758261>`_ [`arxiv:1910.03595 <https://arxiv.org/abs/1910.03595>`_]
.. [2106.05038] `CPC 283 (2023) 108584 <https://inspirehep.net/literature/1867840>`_ [`arxiv:2106.05038 <http://arxiv.org/abs/2106.05038>`_]
.. [2110.13238] `Eur. Phys. J. C82 (2022) no. 3, 229 <https://inspirehep.net/literature/1952331>`_ [`arxiv:2110.13238 <https://arxiv.org/abs/2110.13238>`_]
.. [2204.05285] `Phys. Rev. D 106 (2022) 9, 095023 <https://inspirehep.net/literature/2065408>`_ [`arxiv:2204.05285 <https://arxiv.org/abs/2204.05285>`_]
.. [2402.14630] `CPC 302 (2024) 109244 <https://inspirehep.net/literature/2760779>`_ [`arxiv:2402.14630 <https://arxiv.org/abs/2402.14630>`_]
.. [2210.09332] `CPC 291 (2023) 108803 <https://inspirehep.net/literature/2166780>`_ [`arxiv:2210.09332 <https://arxiv.org/abs/2210.09332>`_]
.. [1502.04138] `Eur. Phys. J. C75 (2015) no. 9, 440 <https://inspirehep.net/literature/1345039>`_ [`arxiv:1502.04138 <https://arxiv.org/abs/1502.04138>`_]
.. [1908.03952] `SciPost Phys. 7 (2019) 4, 052 <https://inspirehep.net/literature/1749361>`_ [`arxiv:1908.03952 <https://arxiv.org/abs/1908.03952>`_]
.. [2012.11408] `PoS TOOLS2020 (2021), 040 <https://inspirehep.net/literature/1837690>`_ [`arxiv:2012.11408 <https://arxiv.org/abs/2012.11408>`_]
.. [2603.12119] `JHEP 10 (2026) 277 <https://inspirehep.net/literature/3128784>`_ [`arXiv:2603.12119 <https://arxiv.org/abs/2603.12119>`_]
