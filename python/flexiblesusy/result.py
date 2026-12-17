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

"""Results of a calculation."""

from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass, field
from typing import Any, Dict, Iterator, List, Optional, Tuple, Union

from . import arrays, slha
from .model import Metadata, ParameterInfo
from .settings import LoopLibrary


@dataclass
class Channel:
    """A decay channel.  final_state holds FlexibleSUSY names such as "Fd(3)"
    (1-based, as in the SLHA output) when available."""

    pdg: Tuple[int, ...]
    width: float
    br: float
    final_state: Tuple[str, ...] = ()


@dataclass
class Decay:
    """Decays of one particle (mass eigenstate) with 0-based index."""

    particle: str
    index: int
    pdg: int
    width: float
    channels: List[Channel] = field(default_factory=list)


class Decays:
    """Decays by (particle name, 0-based index) or by PDG code.

    loop_library is the loop library they were calculated with."""

    def __init__(self, decays: List[Decay], problems: Optional[List[str]] = None,
                 warnings: Optional[List[str]] = None,
                 loop_library: Optional[LoopLibrary] = None):
        self._list = decays
        self.problems = list(problems or [])
        self.warnings = list(warnings or [])
        self.loop_library = loop_library
        self._by_name = {(d.particle, d.index): d for d in decays}
        self._by_pdg = {d.pdg: d for d in decays}

    def __getitem__(self, key: Tuple[str, int]) -> Decay:
        return self._by_name[key]

    def __contains__(self, key: Tuple[str, int]) -> bool:
        return key in self._by_name

    def by_pdg(self, pdg: int) -> Decay:
        return self._by_pdg[pdg]

    def __iter__(self) -> Iterator[Decay]:
        return iter(self._list)

    def __len__(self) -> int:
        return len(self._list)


@dataclass
class RunningParameters:
    """Running (DR-bar/MS-bar) model parameters at one scale."""

    scale: Optional[float]
    values: Dict[str, Any]

    def __getitem__(self, name: str) -> Any:
        return self.values[name]

    def __contains__(self, name: str) -> bool:
        return name in self.values


@dataclass
class SignalResult:
    """Result of HiggsSignals or Lilith: chi^2 of the model and of the SM
    (with Higgs mass mh_ref), and p-values for 1 and 2 degrees of freedom."""

    ndof: int
    chi2: float
    chi2_sm: float
    mh_ref: float
    pval_1d: float
    pval_2d: float


@dataclass
class HiggsBoundsResult:
    """HiggsBounds result for one particle: observed and expected ratio of
    the most sensitive analysis (> 1: excluded)."""

    pdg: int
    obs_ratio: float
    exp_ratio: float
    analysis: str


@dataclass
class UnitarityResult:
    """Tree-level unitarity constraints (for s -> infinity as the block
    FlexibleSUSYUnitarity): whether |Re(a0)| < 1/2 for all eigenvalues of
    the scattering matrix a0, the renormalization scale (GeV), max
    |Re(eigenvalues(a0))| and a0 itself (numpy array if numpy is
    installed, else nested lists)."""

    allowed: bool
    scale: float
    max_abs_re_eigenvalue: float
    scattering_matrix: Any


@dataclass
class HiggsToolsResult:
    higgssignals: Optional[SignalResult]
    higgsbounds: List[HiggsBoundsResult]


_COMPLEX_PART = re.compile(r"^(Re|Im)\((\w+)(?:\(([\d,]+)\))?\)$")


def observable_name(entry: str) -> str:
    """Name of the observable of an entry of <M>_observables::get_names():
    the entries Re(name(i)) and Im(name(i)) belong to the observable name."""
    m = _COMPLEX_PART.match(entry)
    return m.group(2) if m else entry


LFV_COEFFICIENTS = ("D_L", "D_R", "S_LL", "S_LR", "S_RL", "S_RR",
                    "V_LL", "V_LR", "V_RL", "V_RR", "T_LL", "T_RR")


def _lfv_result(values: List[complex], rate: str, coefficients: bool) -> Any:
    """The rate (element 0) of BrLTo3L or LToLConversion, or a dict with it
    and the coefficients (elements 1, ..., 12)."""
    if not coefficients:
        return complex(values[0]).real
    return {rate: complex(values[0]).real, **dict(zip(LFV_COEFFICIENTS, values[1:]))}


class Observables:
    """Observables by name, as in <M>_observables of the generated code.

    Complex observables, which the C++ code lists as Re(name(i)) and
    Im(name(i)), are combined into complex numbers or arrays.  problems
    lists the problems of their calculation.  loop_library is the loop
    library they were calculated with.
    """

    def __init__(self, names: List[str], values: List[float], problems: List[str],
                 loop_library: Optional[LoopLibrary] = None):
        self.problems = list(problems)
        self.loop_library = loop_library
        self.values: Dict[str, Any] = {}
        parts: Dict[str, Dict[Tuple[int, ...], complex]] = {}
        for name, value in zip(names, values):
            m = _COMPLEX_PART.match(name)
            if not m:
                self.values[name] = value
                continue
            base = m.group(2)
            idx = tuple(int(i) for i in m.group(3).split(",")) if m.group(3) else ()
            entry = parts.setdefault(base, {})
            z = entry.get(idx, 0j)
            entry[idx] = complex(value, z.imag) if m.group(1) == "Re" else complex(z.real, value)
        for base, entries in parts.items():
            if list(entries) == [()]:
                self.values[base] = entries[()]
            else:
                shape = tuple(max(i[k] for i in entries) + 1 for k in range(len(next(iter(entries)))))
                self.values[base] = arrays.from_entries(shape, entries, 0j)

    @property
    def ok(self) -> bool:
        return not self.problems

    def __getitem__(self, name: str) -> Any:
        return self.values[name]

    def __contains__(self, name: str) -> bool:
        return name in self.values

    def __iter__(self):
        return iter(self.values)

    def __len__(self) -> int:
        return len(self.values)


@dataclass
class Result:
    """Result of Model.calculate().

    Masses, mixing matrices and running parameters are those of the SLHA
    output (selection and conventions): masses of Majorana fermions can be
    negative (with real mixing matrices), flavour matrices are in the
    super-CKM/PMNS basis, and indices are 0-based.  The compiled backend
    takes them from the C++ objects in double precision; matrices of a
    complex type are complex even if their imaginary parts vanish.  The
    SLHA backend reads them from the SLHA output (9 significant digits).

    slha and blocks are the SLHA output.  The compiled backend writes it
    when they are accessed, so it contains everything calculated so far
    (decays, HiggsTools, Lilith); it is no longer available after release().

    observables() and decays() are calculated on demand by the compiled
    backend, from the spectrum kept in memory.  The SLHA backend returns
    decays only if they were calculated in the same run (DecaySettings
    calculate_decays) and has no observables.

    loop_library is the loop library of the spectrum.  Observables and
    decays calculated later use the one chosen at that time
    (set_loop_library()); theirs is in Observables.loop_library and
    Decays.loop_library.
    """

    model: str
    problems: List[str]
    warnings: List[str]
    pole_masses: Dict[str, Any]
    mixings: Dict[str, Any]
    parameters: RunningParameters
    loop_library: Optional[LoopLibrary] = None
    _slha: Optional[str] = field(default=None, repr=False)
    _blocks: Optional[slha.SLHA] = field(default=None, repr=False)
    _decays: Optional[Decays] = field(default=None, repr=False)
    # the observables of the model file, once calculated
    _observables: Optional[Observables] = field(default=None, repr=False)
    # values of amm(), edm(), br_l_to_l_gamma(), ... by key ("amm Fe 1")
    _single_observables: Dict[str, Any] = field(default_factory=dict, repr=False)
    _higgsbounds: Dict[str, List[HiggsBoundsResult]] = field(default_factory=dict, repr=False)
    _higgssignals: Dict[str, Optional[SignalResult]] = field(default_factory=dict, repr=False)
    _lilith: Dict[str, Optional[SignalResult]] = field(default_factory=dict, repr=False)
    _backend: Any = field(default=None, repr=False, compare=False)
    _state: Any = field(default=None, repr=False, compare=False)

    @property
    def ok(self) -> bool:
        """True if FlexibleSUSY reported no problems."""
        return not self.problems

    @property
    def slha(self) -> str:
        """SLHA output (see the class documentation)."""
        if self._slha is not None:
            return self._slha
        return self._backend.slha_output(self)

    @property
    def blocks(self) -> slha.SLHA:
        """SLHA output, parsed."""
        if self._blocks is not None:
            return self._blocks
        return slha.read(self.slha)

    def decays(self) -> Decays:
        """Decays, calculated on first call if the backend supports it."""
        if self._decays is None:
            self._decays = self._backend.calculate_decays(self)
        return self._decays

    def observables(self) -> Observables:
        """All observables of the model file (ExtraSLHAOutputBlocks), as
        run_<M>.x calculates them with FlexibleSUSY[15] = 1, on the first
        call with the current loop library (compiled backend).  They are
        written to the SLHA output (slha, blocks).  amm(), edm(), ... are
        independent of them: they calculate their values separately."""
        return self._backend.calculate_observables(self)

    def amm(self, idx: int, field: Optional[str] = None, uncertainty: bool = False) -> float:
        """a_l = (g-2)/2 of the lepton of generation idx (0-based, in the
        order of the pole masses: amm(1) is a_mu in the MSSM), or its
        uncertainty, as AMM in the model file.

        Works for every generation, also those without an entry in the
        model file; field is needed only if the model file has a_l of
        several fields.  Calculated on first call with the current loop
        library (compiled backend), at the mass of the lightest charged
        BSM particle, and cached.  Independent of observables(): the value
        isn't written to the SLHA output."""
        return self._backend.calculate_amm(self, idx, field, uncertainty)

    def edm(self, idx: Optional[int] = None, field: Optional[str] = None) -> Any:
        """EDM of the lepton of generation idx (0-based) in e cm, as EDM in
        the model file; idx = None: all generations, as an array.  Otherwise
        as amm()."""
        return self._backend.calculate_edm(self, idx, field)

    def amm_gm2calc(self, uncertainty: bool = False) -> float:
        """a_mu = (g-2)/2 of the muon calculated with GM2Calc, or its
        uncertainty, as aMuonGM2Calc and aMuonGM2CalcUncertainty in the
        model file (only in models that have one of them: MSSM-like models
        without flavour violation and 2HDMs).  Calculated from the model at
        the scale of the observables, on the first call, and cached; needs
        FlexibleSUSY configured with GM2Calc.  Otherwise as amm()."""
        return self._backend.calculate_amm_gm2calc(self, uncertainty)

    def br_l_to_l_gamma(self, i: int, j: int, field: Optional[str] = None) -> float:
        """BR(l_i -> l_j gamma), as BrLToLGamma in the model file; indices
        0-based as in amm() (br_l_to_l_gamma(1, 0) is BR(mu -> e gamma)),
        i > j.  Works for every pair of generations of a lepton field with
        BrLToLGamma in the model file; otherwise as amm()."""
        return self._backend.calculate_br_l_to_l_gamma(self, i, j, field)

    def br_l_to_3l(self, i: int, j: int, k: int, field: Optional[str] = None,
                   contributions: Optional[str] = None, loops: Optional[int] = None,
                   coefficients: bool = False) -> Any:
        """BR(l_i -> l_j l_k bar l_k), as BrLTo3L in the model file:
        br_l_to_3l(1, 0, 0) is BR(mu -> e e e-bar), br_l_to_3l(2, 1, 0)
        BR(tau -> mu e e-bar); i > j, k.

        The contributions ("All", "NoScalars", ...) and loop order (0, 1) are
        those of the model file; field, contributions and loops are needed
        only if it has several.  With coefficients=True: a dict with "BR"
        and the complex coefficients D_L, D_R, S_LL, S_LR, S_RL, S_RR, V_LL,
        V_LR, V_RL, V_RR, T_LL, T_RR (as in the SLHA output).  Otherwise as
        amm()."""
        values = self._backend.calculate_br_l_to_3l(self, i, j, k, field, contributions, loops)
        return _lfv_result(values, "BR", coefficients)

    def l_to_l_conversion(self, i: int, j: int, nucleus: str, field: Optional[str] = None,
                          contributions: Optional[str] = None, loops: Optional[int] = None,
                          coefficients: bool = False) -> Any:
        """mu -> e conversion rate in the nucleus ("Al", "Au" or "Ti")
        relative to the muon capture rate, as LToLConversion in the model
        file: l_to_l_conversion(1, 0, "Al").  The nuclear data are those of
        muonic atoms, so i = 1 and j = 0 only.  With coefficients=True: a
        dict with "CR" and the coefficients with up quarks (as
        br_l_to_3l()).  Otherwise as br_l_to_3l()."""
        values = self._backend.calculate_l_to_l_conversion(self, i, j, nucleus, field,
                                                           contributions, loops)
        return _lfv_result(values, "CR", coefficients)

    def higgstools(self, higgsbounds_dataset: Union[str, os.PathLike],
                   higgssignals_dataset: Union[str, os.PathLike]) -> HiggsToolsResult:
        """HiggsBounds and HiggsSignals results (needs FlexibleSUSY with
        HiggsTools): higgsbounds() and higgssignals() together, with the
        paths of their datasets.  The compiled backend calculates the decays
        first if needed."""
        hb = self.higgsbounds(higgsbounds_dataset)
        return HiggsToolsResult(higgssignals=self.higgssignals(higgssignals_dataset),
                                higgsbounds=hb)

    def higgsbounds(self, dataset: Union[str, os.PathLike]) -> List[HiggsBoundsResult]:
        """HiggsBounds alone (needs FlexibleSUSY with HiggsTools): the most
        sensitive limit for each neutral Higgs boson, with the HiggsBounds
        dataset at the given path.  Calculated on the first call (the
        compiled backend calculates the decays first if needed) and cached;
        then also in the SLHA output (Result.slha)."""
        hb = self._backend.dataset_path(dataset, "HiggsBounds")
        if hb not in self._higgsbounds:
            self._higgsbounds[hb] = self._backend.call_higgsbounds(self, hb)
        return self._higgsbounds[hb]

    def higgssignals(self, dataset: Union[str, os.PathLike]) -> Optional[SignalResult]:
        """HiggsSignals alone (needs FlexibleSUSY with HiggsTools): chi^2 and
        p-values relative to the SM, with the HiggsSignals dataset at the
        given path.  Calculated on the first call (the
        compiled backend calculates the decays first if needed) and cached;
        then also in the SLHA output (Result.slha).  None only with the SLHA
        backend, if the output has no HiggsSignals block."""
        hs = self._backend.dataset_path(dataset, "HiggsSignals")
        if hs not in self._higgssignals:
            self._higgssignals[hs] = self._backend.call_higgssignals(self, hs)
        return self._higgssignals[hs]

    def lilith(self, database: Optional[str] = None) -> Optional[SignalResult]:
        """Lilith result (needs FlexibleSUSY with Lilith); None if no Higgs
        boson has a mass between 123 and 128 GeV.  The database defaults to
        the one given to Model()."""
        db = self._backend.lilith_database(database)
        if db not in self._lilith:
            self._lilith[db] = self._backend.call_lilith(self, db)
        return self._lilith[db]

    def unitarity(self, finite_s: bool = False) -> UnitarityResult:
        """Tree-level unitarity constraints (only in models generated with
        FSUnitarityConstraints = True).  finite_s=False: for s -> infinity,
        as run_<M>.x writes them to FlexibleSUSYUnitarity, calculated from
        the model at the scale of the spectrum, then also in the SLHA output
        (Result.slha).  finite_s=True: at finite s (maximum over sqrt(s));
        not implemented yet, raises NotImplementedError.  Calculated on the
        first call and cached.  Only with the compiled backend, as the
        observables."""
        return self._backend.calculate_unitarity(self, finite_s)

    def plot_spectrum(self, ax: Any = None, sm: bool = False,
                      fields: Optional[List[str]] = None,
                      decays: Union[bool, List[str]] = False,
                      min_br: float = 0.1, log: bool = False,
                      mass_range: Optional[Tuple[float, float]] = None,
                      fontsize: float = 9) -> Any:
        """Plot the pole mass spectrum with matplotlib and return the Axes.

        One column per field (ordered by the lightest member, or as in
        `fields`), a line per mass, labelled field(i) with i counted from 1
        as in the decay channels; nearly degenerate levels share a label.
        sm=True also shows the SM fields (the Higgs bosons are always
        shown).  decays=True draws an arrow from each BSM particle to each
        plotted decay product whose branching ratios add up to at least
        min_br (line width grows with the BR); this calculates the decays.
        decays can also be a list of fields whose decays are drawn.
        log selects a logarithmic mass axis, mass_range its limits."""
        from .plot import plot_spectrum  # pylint: disable=import-outside-toplevel
        return plot_spectrum(self, ax=ax, sm=sm, fields=fields, decays=decays,
                             min_br=min_br, log=log, mass_range=mass_range,
                             fontsize=fontsize)

    def release(self) -> None:
        """Free the model kept in memory for on-demand calculations."""
        self._state = None

    def to_dict(self) -> Dict[str, Any]:
        """JSON-serializable dictionary (complex numbers as [re, im])."""
        return {
            "model": self.model,
            "ok": self.ok,
            "problems": self.problems,
            "warnings": self.warnings,
            "pole_masses": {k: arrays.to_list(v) for k, v in self.pole_masses.items()},
            "mixings": {k: arrays.to_list(v) for k, v in self.mixings.items()},
            "parameters": {"scale": self.parameters.scale,
                           **{k: arrays.to_list(v) for k, v in self.parameters.values.items()}},
            "decays": None if self._decays is None else {
                "problems": self._decays.problems,
                "warnings": self._decays.warnings,
                "particles": [{"particle": d.particle, "index": d.index, "pdg": d.pdg,
                               "width": d.width,
                               "channels": [{"pdg": list(c.pdg), "width": c.width, "br": c.br,
                                             "final_state": list(c.final_state)}
                                            for c in d.channels]}
                              for d in self._decays]},
            "observables": None if self._observables is None else {
                "problems": self._observables.problems,
                **{k: arrays.to_list(v) for k, v in self._observables.values.items()}},
        }


# ---------------------------------------------------------------------------
# building a result from SLHA output

def _info_block(data: slha.SLHA, name: str, key: int) -> List[str]:
    block = data.block(name)
    if block is None:
        return []
    return [str(v) for v in block.get_all(key)]


def _pole_masses(data: slha.SLHA, metadata: Metadata) -> Dict[str, Any]:
    mass = data.block("MASS")
    result = {}
    if mass is None:
        return result
    for p in metadata.particles:
        entries = {}
        for i, code in enumerate(p.pdg):
            value = mass.get(abs(code)) if code != 0 else None
            entries[(i,)] = float(value) if isinstance(value, float) else math.nan
        if any(not math.isnan(v) for v in entries.values()):
            result[p.name] = arrays.from_entries((p.multiplicity,), entries, math.nan)
    return result


def _read_parameter(data: slha.SLHA, info: ParameterInfo) -> Any:
    """Value of an output parameter, or None if it isn't in the output."""
    if info.slha is None:
        return None
    block = data.block(info.slha.block)
    im_block = data.block("IM" + info.slha.block)
    if block is None:
        return None

    def get(b, key):
        v = b.get(key) if b is not None else None
        return v if isinstance(v, float) else None

    if info.slha.index is not None:
        re_part = get(block, info.slha.index)
        if re_part is None:
            return None
        im_part = get(im_block, info.slha.index)
        value = re_part if im_part is None else complex(re_part, im_part)
        return value / info.slha_factor
    entries = {}
    for key, value in block:
        if not isinstance(value, float):
            continue
        idx = key if isinstance(key, tuple) else (key,)
        if len(idx) != len(info.shape):
            continue
        im_part = get(im_block, key)
        entries[tuple(i - 1 for i in idx)] = value if im_part is None else complex(value, im_part)
    if not entries:
        return None
    if not info.shape:
        return entries.get((0,))
    return arrays.from_entries(info.shape, entries)


_DECAY_COMMENT = re.compile(r"BR\((.+?)\s*->\s*(.+)\)\s*$")
_PARTICLE_COMMENT = re.compile(r"^(\w+)(?:\((\d+)\))?\s+decays$")


def decays_from_slha(data: slha.SLHA, metadata: Metadata,
                     loop_library: Optional[LoopLibrary] = None) -> Decays:
    # PDG code -> (particle, 0-based index), from the metadata
    by_pdg = {}
    for p in metadata.particles:
        for i, code in enumerate(p.pdg):
            if code != 0:
                by_pdg.setdefault(code, (p.name, i))
                by_pdg.setdefault(-code, (p.name, i))
    result = []
    for code, d in data.decays.items():
        m = _PARTICLE_COMMENT.match(d.comment)
        if m:
            particle = m.group(1)
            index = int(m.group(2)) - 1 if m.group(2) else 0
        elif code in by_pdg:
            particle, index = by_pdg[code]
        else:
            particle, index = str(code), 0
        channels = []
        for c in d.channels:
            final_state: Tuple[str, ...] = ()
            cm = _DECAY_COMMENT.search(c.comment)
            if cm:
                final_state = tuple(cm.group(2).split())
            channels.append(Channel(pdg=c.pdg, width=c.br * d.width, br=c.br,
                                    final_state=final_state))
        result.append(Decay(particle=particle, index=index, pdg=code, width=d.width,
                            channels=channels))
    return Decays(result, problems=_info_block(data, "DCINFO", 4),
                  warnings=_info_block(data, "DCINFO", 3), loop_library=loop_library)


# ---------------------------------------------------------------------------
# building a result from the values of the compiled backend

def _from_value(value: Any, shape: Tuple[int, ...]) -> Any:
    """Number or array from the elements (row-major) of a C++ value."""
    re_parts, im_parts = list(value.re), list(value.im)
    numbers = [complex(r, i) for r, i in zip(re_parts, im_parts)] if im_parts else re_parts
    if not shape:
        return numbers[0]
    if len(numbers) != math.prod(shape):
        raise ValueError(f"{len(numbers)} elements for shape {shape}")
    return arrays.from_flat(shape, numbers)


def from_values(spectrum: Any, problems: List[str], warnings: List[str], metadata: Metadata,
                backend=None, state=None, loop_library: Optional[LoopLibrary] = None) -> Result:
    """Result from the spectrum of the compiled backend (Session.spectrum())."""
    pole_masses: Dict[str, Any] = {}
    mixings: Dict[str, Any] = {}
    values: Dict[str, Any] = {}
    if spectrum.valid:
        particles = {p.name: p for p in metadata.particles}
        for name, value in spectrum.pole_masses:
            p = particles[name]
            if not any(p.pdg):
                continue
            masses = _from_value(value, (p.multiplicity,))
            # as in the SLHA output: no masses of states without PDG code
            # (Goldstone bosons)
            for i, code in enumerate(p.pdg):
                if code == 0:
                    masses[i] = math.nan
            pole_masses[name] = masses
        infos = {i.name: i for i in metadata.mixing_matrices}
        for name, value in spectrum.mixings:
            mixings[name] = _from_value(value, tuple(infos[name].shape))
        infos = {i.name: i for i in metadata.model_parameters}
        for name, value in spectrum.parameters:
            values[name] = _from_value(value, tuple(infos[name].shape))
    return Result(
        model=metadata.model,
        problems=list(problems),
        warnings=list(warnings),
        pole_masses=pole_masses,
        mixings=mixings,
        parameters=RunningParameters(scale=spectrum.scale if spectrum.valid else None,
                                     values=values),
        loop_library=loop_library,
        _backend=backend,
        _state=state,
    )


_PARTICLE_NAME = re.compile(r"^(\w+)(?:\((\d+)\))?$")


def decays_from_values(particle_decays: Any, problems: List[str], warnings: List[str],
                       loop_library: Optional[LoopLibrary] = None) -> Decays:
    """Decays from the compiled backend (Session.decays())."""
    result = []
    for d in particle_decays:
        m = _PARTICLE_NAME.match(d.name)
        particle, index = (m.group(1), int(m.group(2)) - 1 if m.group(2) else 0) if m else (d.name, 0)
        channels = [Channel(pdg=tuple(c.pdg), width=c.br * d.width, br=c.br,
                            final_state=tuple(c.names))
                    for c in d.channels]
        result.append(Decay(particle=particle, index=index, pdg=d.pdg, width=d.width,
                            channels=channels))
    return Decays(result, problems=problems, warnings=warnings, loop_library=loop_library)


_MH_REF = re.compile(r"mh\s*=\s*([0-9.eE+-]+)")


def signal_result_from_slha(data: slha.SLHA, block_name: str) -> Optional[SignalResult]:
    """Block HIGGSSIGNALS or LILITH of FlexibleSUSY's SLHA output."""
    block = data.block(block_name)
    if block is None or 2 not in block:
        return None
    mh_ref = math.nan
    for (key, _), comment in zip(block.entries, block.comments):
        m = _MH_REF.search(comment)
        if key == 3 and m:
            mh_ref = float(m.group(1))
    return SignalResult(ndof=int(block.get(1, 0)), chi2=float(block[2]),
                        chi2_sm=float(block.get(3, math.nan)), mh_ref=mh_ref,
                        pval_1d=float(block.get(4, math.nan)),
                        pval_2d=float(block.get(5, math.nan)))


def higgsbounds_from_slha(data: slha.SLHA) -> List[HiggsBoundsResult]:
    """Block HIGGSBOUNDS: entries (pdg, 1) observed ratio with the analysis as
    comment, (pdg, 2) expected ratio."""
    block = data.block("HIGGSBOUNDS")
    if block is None:
        return []
    obs, exp, analysis = {}, {}, {}
    for (key, value), comment in zip(block.entries, block.comments):
        if isinstance(key, tuple) and len(key) == 2 and isinstance(value, float):
            pdg, kind = key
            if kind == 1:
                obs[pdg], analysis[pdg] = value, comment
            elif kind == 2:
                exp[pdg] = value
    return [HiggsBoundsResult(pdg=pdg, obs_ratio=obs[pdg], exp_ratio=exp.get(pdg, math.nan),
                              analysis=analysis[pdg]) for pdg in obs]


def from_slha(text: str, metadata: Metadata, backend=None, state=None,
              loop_library: Optional[LoopLibrary] = None) -> Result:
    data = slha.read(text)
    mixings = {}
    for info in metadata.mixing_matrices:
        value = _read_parameter(data, info)
        if value is not None:
            mixings[info.name] = value
    values = {}
    scale = None
    for info in metadata.model_parameters:
        value = _read_parameter(data, info)
        if value is not None:
            values[info.name] = value
            block = data.block(info.slha.block) if info.slha else None
            if scale is None and block is not None and block.scale is not None:
                scale = block.scale
    return Result(
        model=metadata.model,
        problems=_info_block(data, "SPINFO", 4),
        warnings=_info_block(data, "SPINFO", 3),
        pole_masses=_pole_masses(data, metadata),
        mixings=mixings,
        parameters=RunningParameters(scale=scale, values=values),
        loop_library=loop_library,
        _slha=text,
        _blocks=data,
        _decays=decays_from_slha(data, metadata, loop_library) if data.decays else None,
        _backend=backend,
        _state=state,
    )
