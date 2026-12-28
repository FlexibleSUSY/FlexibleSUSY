===========
Unitarity constraints
===========

Calculation relies on expression provided by SARAH and requires SARAH >= 4.13.0.

``run_<model>.x`` calculates the constraints and writes them to the block
``FlexibleSUSYUnitarity`` if the calculation of the observables is
switched on (``FlexibleSUSY[15] = 1``).  In the Mathematica interface they
are calculated with ``FS<model>CalculateUnitarity[handle]``;
``FS<model>ToSLHA[handle]`` then writes the block, whether or not
``FS<model>CalculateObservables`` was called.  For a point with an invalid
spectrum (e.g. with tachyons) they are only calculated if the output is
forced (``FlexibleSUSY[12] = 1``, ``forceOutput -> 1``).
