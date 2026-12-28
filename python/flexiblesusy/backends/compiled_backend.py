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

"""Backend that calls the model's Python module models/<M>/flexiblesusy_<M>*.so.

The module is built by FlexibleSUSY when configured with
--with-python=<interpreter>.  The spectrum stays in memory (one session per
Result), so observables and decays are calculated on demand from it.
"""

from __future__ import annotations

import dataclasses
import importlib.machinery
import importlib.util
import sys
import warnings
from pathlib import Path
from typing import Optional

from .. import arrays
from .. import result as result_module
from .. import slha
from ..errors import BackendError, InputError
from ..loop_library import loop_library
from ..settings import LoopLibrary


def module_path(model) -> Optional[Path]:
    """Path of the model's Python module for this interpreter, or None."""
    for suffix in importlib.machinery.EXTENSION_SUFFIXES:
        path = model.directory / f"flexiblesusy_{model.name}{suffix}"
        if path.is_file():
            return path
    return None


def _load_module(model):
    path = module_path(model)
    if path is None:
        others = sorted(p.name for p in model.directory.glob(f"flexiblesusy_{model.name}.*"))
        hint = (f"; found {', '.join(others)}, built for another Python version"
                if others else
                f"; configure FlexibleSUSY with --with-python={Path(sys.executable).name} "
                f"and build it")
        raise BackendError(f"the Python module of {model.name} for this interpreter "
                           f"(Python {sys.version_info.major}.{sys.version_info.minor}) "
                           f"is not built{hint}")
    name = f"flexiblesusy_{model.name}"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    try:
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    except ImportError as e:
        raise BackendError(f"could not load {path}: {e}") from None
    sys.modules[name] = module
    return module


def _signal_result(r):
    return result_module.SignalResult(ndof=r.ndof, chi2=r.chi2, chi2_sm=r.chi2_sm,
                                      mh_ref=r.mh_ref, pval_1d=r.pval_1d, pval_2d=r.pval_2d)


class CompiledBackend:
    """Calculates with the model's Python module, keeping the model in memory."""

    def __init__(self, model):
        self.model = model
        self.module = _load_module(model)

    @staticmethod
    def dataset_path(dataset, what):
        """The path of a HiggsBounds or HiggsSignals dataset, which must be given."""
        if not dataset:
            raise InputError(f"{what} needs the path of its dataset")
        return str(dataset)

    def lilith_database(self, database=None):
        db = str(database) if database else self.model.lilith_database
        if not db:
            raise InputError("Lilith needs a database: pass it to Model(lilith_database=...) "
                             "or to Result.lilith()")
        return db

    def _decays_enabled(self, point):
        """Whether run_<M>.x would calculate the decays of this point."""
        return self.module.Session.has_decays() and point.decay_settings.decays_enabled()

    def _settings_for_session(self, point):
        """The settings run_<M>.x would use (cf. templates/run.cpp.in), so
        that the results are the same as its: decays need SM and BSM
        pole masses."""
        settings = point.settings
        changes = {}
        if self._decays_enabled(point):
            changes["calculate_sm_masses"] = True
            changes["calculate_bsm_masses"] = True
        return dataclasses.replace(settings, **changes) if changes else settings

    def _use_loop_library(self):
        """Sets the loop library of the next calculation (loop_library()) in
        the module, which has its own copy of FlexibleSUSY's library."""
        library = loop_library()
        if not self.module.Session.has_loop_library(int(library)):
            raise BackendError(f"FlexibleSUSY was configured without the loop library "
                               f"{library.name} (--with-loop-libraries)")
        self.module.Session.set_loop_library(int(library))
        return library

    @staticmethod
    def _library_of(value):
        return LoopLibrary(value) if value >= 0 else None

    def calculate(self, point):
        point = dataclasses.replace(point, settings=self._settings_for_session(point))
        # (also in FlexibleSUSY[31] of the input, which the spectrum sets)
        self._use_loop_library()
        text = slha.write(self.model.to_slha_blocks(point))
        session = self.module.Session()
        try:
            session.read_slha_input(text)
        except RuntimeError as e:
            raise InputError(f"invalid input: {e}") from None
        try:
            session.calculate_spectrum()
            spectrum = session.spectrum()
        except RuntimeError as e:
            raise BackendError(f"spectrum calculation failed: {e}") from None
        result = result_module.from_values(
            spectrum, session.problems(), session.warnings(), self.model.metadata,
            backend=self, state=session,
            loop_library=self._library_of(session.spectrum_loop_library()))
        # as with run_<M>.x: decays requested in the settings are
        # calculated right away (observables only on request)
        # (without Collier or LoopTools the loop-induced decays are skipped,
        # with a warning in Decays.warnings, as with run_<M>.x)
        if self._decays_enabled(point) and result.ok:
            result.decays()
        return result

    def _session(self, result):
        if result._state is None:
            raise BackendError("the model of this result was released (Result.release())")
        return result._state

    def calculate_observables(self, result):
        if result._observables is None:
            session = self._session(result)
            self._use_loop_library()
            try:
                session.calculate_observables()
            except RuntimeError as e:
                raise BackendError(f"calculation of observables failed: {e}") from None
            result._observables = result_module.Observables(
                session.observable_names(), session.observable_values(),
                session.observable_problems(),
                loop_library=self._library_of(session.observables_loop_library()))
        return result._observables

    def _lepton_field(self, fields, field, what):
        if field is None:
            if len(fields) == 1:
                return fields[0]
            if not fields:
                raise BackendError(f"the model {self.model.name} was generated without {what} "
                                   f"(no entry in its model file)")
            raise InputError(f"the model has {what} of the fields {', '.join(fields)}: "
                             f"choose one with field=")
        if field not in fields:
            raise InputError(f"the model has no {what} of {field!r} (fields: "
                             f"{', '.join(fields) or 'none'})")
        return field

    def _variant(self, variants, field, contributions, loops, what):
        """The variant "field,contributions,loops" of BrLTo3L or
        LToLConversion in the model file that matches the given ones."""
        if not variants:
            raise BackendError(f"the model {self.model.name} was generated without {what} "
                               f"(no entry in its model file)")
        matching = [v for v in variants
                    if (field is None or v.split(",")[0] == field)
                    and (contributions is None or v.split(",")[1] == contributions)
                    and (loops is None or v.split(",")[2] == str(loops))]
        if len(matching) == 1:
            return matching[0]
        listed = "; ".join(
            "field={!r}, contributions={!r}, loops={}".format(*v.split(",")) for v in variants)
        if not matching:
            raise InputError(f"the model has no {what} with these arguments; it has: {listed}")
        raise InputError(f"the model has several {what}: choose one with field=, "
                         f"contributions= or loops= ({listed})")

    @staticmethod
    def _check_generation(session, field, idx):
        n = session.number_of_generations(field)
        if not isinstance(idx, int) or isinstance(idx, bool) or not 0 <= idx < n:
            raise InputError(f"invalid generation index {idx!r} of {field} (0, ..., {n - 1})")

    def _check_lfv_generations(self, session, field, i, out):
        for idx in (i, *out):
            self._check_generation(session, field, idx)
        if any(j >= i for j in out):
            raise InputError(f"the decaying lepton {field}({i}) must be heavier than those "
                             f"in the final state (generation indices below {i})")

    def _single_observable(self, result, key, calculate):
        """The value of amm(), edm(), br_l_to_l_gamma(), ...: calculated
        on the first call with the current loop library, then cached."""
        if key not in result._single_observables:
            self._use_loop_library()
            try:
                result._single_observables[key] = calculate()
            except RuntimeError as e:
                raise BackendError(f"calculation of {key.split()[0]} failed: {e}") from None
        return result._single_observables[key]

    @staticmethod
    def _key(kind, variant, indices, extra=None):
        """Key of a value of amm(), edm(), ... in Result._single_observables."""
        return " ".join([kind, variant, *map(str, indices)] + ([extra] if extra else []))

    def calculate_amm(self, result, idx, field=None, uncertainty=False):
        session = self._session(result)
        field = self._lepton_field(session.amm_fields(), field, "a_l (AMM)")
        self._check_generation(session, field, idx)
        kind = "amm_uncertainty" if uncertainty else "amm"
        return self._single_observable(
            result, self._key(kind, field, [idx]),
            lambda: session.calculate_amm(field, idx, bool(uncertainty)))

    def calculate_edm(self, result, idx=None, field=None):
        session = self._session(result)
        field = self._lepton_field(session.edm_fields(), field, "EDMs")
        if idx is None:
            n = session.number_of_generations(field)
            return arrays.from_flat(
                (n,), [self.calculate_edm(result, i, field) for i in range(n)])
        self._check_generation(session, field, idx)
        return self._single_observable(result, self._key("edm", field, [idx]),
                                       lambda: session.calculate_edm(field, idx))

    def calculate_amm_gm2calc(self, result, uncertainty=False):
        session = self._session(result)
        if not session.has_amu_gm2calc():
            raise InputError("the model has no a_mu with GM2Calc "
                             "(aMuonGM2Calc in the model file)")
        return self._single_observable(
            result, self._key("amm_gm2calc_uncertainty" if uncertainty else "amm_gm2calc", "Fe", [1]),
            lambda: session.calculate_amu_gm2calc(uncertainty))

    def calculate_unitarity(self, result, finite_s=False):
        session = self._session(result)
        if not session.has_unitarity():
            raise InputError("the model was generated without unitarity constraints "
                             "(FSUnitarityConstraints = False)")
        if finite_s:
            raise NotImplementedError("unitarity constraints at finite s are not implemented yet")

        def calculate():
            u = session.calculate_unitarity(finite_s)
            n = len(u.scattering_matrix)
            matrix = arrays.from_flat((n, n), [x for row in u.scattering_matrix for x in row])
            return result_module.UnitarityResult(
                allowed=bool(u.allowed), scale=u.scale,
                max_abs_re_eigenvalue=u.max_abs_re_eigenvalue,
                scattering_matrix=matrix)
        return self._single_observable(
            result, "unitarity finite_s" if finite_s else "unitarity infinite_s", calculate)

    def calculate_br_l_to_l_gamma(self, result, i, j, field=None):
        session = self._session(result)
        field = self._lepton_field(session.br_l_to_l_gamma_fields(), field,
                                   "BR(l -> l' gamma) (BrLToLGamma)")
        self._check_lfv_generations(session, field, i, [j])
        return self._single_observable(
            result, self._key("br_l_to_l_gamma", field, [i, j]),
            lambda: session.calculate_br_l_to_l_gamma(field, i, j))

    def calculate_br_l_to_3l(self, result, i, j, k, field=None, contributions=None, loops=None):
        session = self._session(result)
        variant = self._variant(session.br_l_to_3l_variants(), field, contributions, loops,
                                "BR(l -> 3l') (BrLTo3L)")
        self._check_lfv_generations(session, variant.split(",")[0], i, [j, k])
        return self._single_observable(
            result, self._key("br_l_to_3l", variant, [i, j, k]),
            lambda: session.calculate_br_l_to_3l(variant, i, j, k))

    def calculate_l_to_l_conversion(self, result, i, j, nucleus, field=None, contributions=None,
                                    loops=None):
        session = self._session(result)
        variant = self._variant(session.l_to_l_conversion_variants(), field, contributions,
                                loops, "l -> l' conversion (LToLConversion)")
        field = variant.split(",")[0]
        self._check_generation(session, field, i)
        self._check_generation(session, field, j)
        if (i, j) != (1, 0):
            raise InputError("the conversion is calculated for mu -> e only (i = 1, j = 0): "
                             "the nuclear data are those of muonic atoms")
        if nucleus not in ("Al", "Au", "Ti"):
            raise InputError(f"unknown nucleus {nucleus!r} (Al, Au, Ti)")
        return self._single_observable(
            result, self._key("l_to_l_conversion", variant, [i, j], nucleus),
            lambda: session.calculate_l_to_l_conversion(variant, i, j, nucleus))

    def calculate_decays(self, result):
        session = self._session(result)
        self._use_loop_library()
        try:
            recalculated = session.calculate_decays()
            particle_decays = session.decays()
        except RuntimeError as e:
            raise BackendError(f"calculation of decays failed: {e}") from None
        if recalculated:
            warnings.warn(
                "the decays need SM and BSM pole masses, which this spectrum was calculated "
                "without (Settings.calculate_sm_masses/calculate_bsm_masses): the spectrum "
                "was calculated again with them, and the result updated", RuntimeWarning,
                stacklevel=3)
            self._update_spectrum(result, session)
        return result_module.decays_from_values(
            particle_decays, session.decay_problems(), session.decay_warnings(),
            loop_library=self._library_of(session.decays_loop_library()))

    def _update_spectrum(self, result, session):
        """Replaces the spectrum of result by that of the session."""
        new = result_module.from_values(
            session.spectrum(), session.problems(), session.warnings(), self.model.metadata,
            loop_library=self._library_of(session.spectrum_loop_library()))
        for name in ("problems", "warnings", "pole_masses", "mixings", "parameters",
                     "loop_library"):
            setattr(result, name, getattr(new, name))

    def slha_output(self, result):
        """SLHA output of everything calculated so far for this result."""
        return self._session(result).slha_output()

    def _higgstools_session(self, result):
        if not self.module.Session.has_higgstools():
            raise BackendError("FlexibleSUSY was configured without HiggsTools "
                               "(--enable-higgstools)")
        session = self._session(result)
        result.decays()      # HiggsTools needs the normalized effective couplings
        return session

    def call_higgsbounds(self, result, dataset):
        session = self._higgstools_session(result)
        try:
            limits = session.call_higgsbounds(dataset)
        except RuntimeError as e:
            raise BackendError(f"HiggsBounds failed: {e}") from None
        return [result_module.HiggsBoundsResult(pdg=b.pdg, obs_ratio=b.obs_ratio,
                                                exp_ratio=b.exp_ratio, analysis=b.analysis)
                for b in limits]

    def call_higgssignals(self, result, dataset):
        session = self._higgstools_session(result)
        try:
            return _signal_result(session.call_higgssignals(dataset))
        except RuntimeError as e:
            raise BackendError(f"HiggsSignals failed: {e}") from None

    def call_lilith(self, result, database):
        if not self.module.Session.has_lilith():
            raise BackendError("FlexibleSUSY was configured without Lilith (--with-lilith)")
        session = self._session(result)
        result.decays()      # Lilith needs the normalized effective couplings
        try:
            found, r = session.call_lilith(database)
        except RuntimeError as e:
            raise BackendError(f"Lilith failed: {e}") from None
        return _signal_result(r) if found else None
