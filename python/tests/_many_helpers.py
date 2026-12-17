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
# along with FlexibleSUSY.  If not, see
# <http://www.gnu.org/licenses/>.
# ====================================================================

"""Functions for the calculate_many() tests: they run in worker processes,
so they must be importable there (not defined in a test)."""

import os
import time


def higgs_mass_and_width(res):
    """Calculates the decays in the worker; returns plain numbers."""
    if not res.ok:
        return None
    return res.pole_masses["hh"][0], res.decays()["hh", 0].width


def amm_in_worker(res):
    """Returns the result, with a_mu calculated in the worker."""
    res.amm(1)
    return res


def crash_at_large_tan_beta(res):
    if res.parameters["vu"] / res.parameters["vd"] > 30:
        os.abort()
    return res.pole_masses["hh"][0]


def slow_at_large_tan_beta(res):
    if res.parameters["vu"] / res.parameters["vd"] > 30:
        time.sleep(60)
    return res.pole_masses["hh"][0]


def raise_error(res):
    raise ValueError("an error in then")
