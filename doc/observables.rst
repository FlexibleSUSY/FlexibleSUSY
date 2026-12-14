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

- Unitarity constraints

Calculating observables from C++
================================

The observables of a model are those listed in the model file
(``ExtraSLHAOutputBlocks``).  ``run_<M>.x`` calculates all of them when
``FlexibleSUSY[15] = 1``.  A program can calculate only some of them with
``calculate_observables()``, which takes a selection with one bit per
entry of ``<M>_observables::get_names()``:

.. code-block:: c++

   const auto names = MSSM_observables::get_names();  // "amm_Fe_1", ...
   MSSM_observables::Selection selection;             // nothing selected
   selection.set(1);                                  // amm_Fe_1
   const auto obs = calculate_observables(model, qedqcd, ltolconversion_settings,
                                          physical_input, settings, selection);
   if (obs.calculated.test(1)) {
      const double amu = obs.get()(1);
   }

An observable with several entries (complex, as ``Re(...)`` and
``Im(...)``, or an array) is calculated whole if any of its entries is
selected.  Without a selection, all observables are calculated
(``<M>_observables::all()``).  ``calculated`` marks the entries that were
calculated: the others weren't selected, or their calculation failed,
which is flagged in ``problems``.  Each observable is calculated
separately, so a failure doesn't stop the others.
