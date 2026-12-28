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

"""The loop library (Passarino-Veltman functions) of all calculations.

The loop library is a global setting of FlexibleSUSY, not one of a point:
set_loop_library() chooses it for all later calculations, also for the
observables and decays of a Result calculated earlier.  A spectrum can
thus be calculated with softsusy, the fastest, and its decays with
COLLIER, which the loop-induced decays need.  Without set_loop_library(),
the library is that of the environment variable FLEXIBLESUSY_LOOP_LIBRARY
or softsusy, as with run_<M>.x.
"""

from __future__ import annotations

import contextlib
import os
from typing import Iterator, Optional, Union

from .errors import InputError
from .settings import LoopLibrary

_library: Optional[LoopLibrary] = None


def _to_library(library: Union[LoopLibrary, int, str]) -> LoopLibrary:
    try:
        if isinstance(library, str):
            return LoopLibrary[library.upper()]
        return LoopLibrary(int(library))
    except (KeyError, ValueError, TypeError):
        names = ", ".join(lib.name for lib in LoopLibrary)
        raise InputError(f"invalid loop library {library!r}: use one of {names} "
                         "or 0-3 (FlexibleSUSY[31])") from None


def set_loop_library(library: Union[LoopLibrary, int, str, None]) -> None:
    """Choose the loop library of all later calculations.

    library is a LoopLibrary, its value (0-3, as FlexibleSUSY[31]) or its
    name ("collier"); None returns to the default (FLEXIBLESUSY_LOOP_LIBRARY,
    else softsusy).  Whether FlexibleSUSY was configured with the library is
    checked at the next calculation."""
    global _library
    _library = None if library is None else _to_library(library)


def loop_library() -> LoopLibrary:
    """The loop library of the next calculation."""
    if _library is not None:
        return _library
    env = os.environ.get("FLEXIBLESUSY_LOOP_LIBRARY", "")
    if env in ("", "-1"):
        return LoopLibrary.SOFTSUSY
    try:
        return LoopLibrary(int(env))
    except ValueError:
        raise InputError(f"invalid FLEXIBLESUSY_LOOP_LIBRARY={env!r}: use 0-3") from None


@contextlib.contextmanager
def using_loop_library(library: Union[LoopLibrary, int, str, None]) -> Iterator[LoopLibrary]:
    """Context manager: the loop library within a with block.

        with fs.using_loop_library("collier"):
            dec = res.decays()
    """
    global _library
    old = _library
    set_loop_library(library)
    try:
        yield loop_library()
    finally:
        _library = old
