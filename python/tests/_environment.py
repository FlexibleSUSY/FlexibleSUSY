# ====================================================================
# This file is part of FlexibleSUSY.
#
# FlexibleSUSY is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License,
# or (at your option) any later version.
#
# FlexibleSUSY is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# ====================================================================

"""Common setup of the test modules: they choose the loop library
themselves (fs.set_loop_library, or the input of run_<M>.x), so the
environment variable FLEXIBLESUSY_LOOP_LIBRARY, which changes the
package's default library, is removed while a test module runs.

Usage in a test module: ``from _environment import setUpModule``.
"""

import os
import unittest

_VARIABLE = "FLEXIBLESUSY_LOOP_LIBRARY"


def setUpModule():  # noqa: N802 (unittest's name)
    value = os.environ.pop(_VARIABLE, None)
    if value is not None:
        unittest.addModuleCleanup(os.environ.__setitem__, _VARIABLE, value)
