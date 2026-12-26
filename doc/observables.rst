===========
Observables
===========

List of observables computed by ``FlexibleSUSY``

- `lepton physics <observables/lepton_physics.rst>`_:

  - leptons anomalous magnetic moments :math:`$a_l$`
  - leptons electric dipole moments :math:`$d_l$`

- `lepton flavour violation <observables/LFV.rst>`_:

  - LFV decays of leptons: :math:`$l \to l' \gamma$` and :math:`$l \to 3l'$`
  - :math:`$l \to l'$` conversion in nucleus

- `b-physics <observables/b_physics.rst>`_:

  - :math:`$b \to s \gamma$`

- `FlexibleDecay <observables/FlexibleDecay.rst>`_

  - SM decays of Higgs scalars with relevant higher order corrections
  - LO order (tree-level or loop-induced) decays of Higgs scalars into non-SM state
  - LO order (tree-level or loop-induced) decays of non-Higgs scalars

- `Unitarity constraints <observables/unitarity.rst>`_

Adding a new observable
=======================

New observables can be added with the NPointFunctions module
[`2402.14630 <https://arxiv.org/abs/2402.14630>`_].  The directory
``examples/new-observable/`` contains five examples.  The script
``make-observable`` copies the files of one of them into ``meta/`` and
``templates/`` and adds the observable to
``models/<model>/FlexibleSUSY.m``:

.. code-block:: shell

    ./createmodel --name=SM
    ./examples/new-observable/make-observable SM-example-1 SM
    ./configure --with-models=SM
    make

=================== ============================ ======================================
First argument      Directory                    Observable
=================== ============================ ======================================
``SM-example-1``    ``constant-observable``      a constant
``SM-example-2``    ``fermion-mass-observable``  a fermion mass
``SM-example-3``    ``lepton-se``                lepton self-energy (NPointFunctions)
``example-4``       ``post-processing``          Higgs decay to two gluons
``example-5``       ``btosmumu``                 Wilson coefficients of b -> s mu mu
``clean-all``                                    removes the examples again
=================== ============================ ======================================

The second argument is the model (default: ``SM``).  ``SM-example-3``,
``example-4`` and ``example-5`` need FeynArts and FormCalc.

.. note:: The script changes files of the FlexibleSUSY checkout
          (``meta/Observables/``, ``templates/observables/``,
          ``meta/NPointFunctions/Topologies.m``) and of the model.  Use
          it in a separate copy of FlexibleSUSY, or run it with
          ``clean-all`` afterwards.
