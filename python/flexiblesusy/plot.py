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

"""Mass spectrum plot of a Result, optionally with decay arrows.

matplotlib is needed only here and is imported when a plot is made, so
the rest of the package works without it.
"""

import math
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .errors import InputError

# colours: BSM levels, SM levels, decay arrows; text keeps the default ink
_BSM_COLOR = "#257de0"
_SM_COLOR = "#666666"
_ARROW_COLOR = "#666666"


@dataclass
class Level:
    """One mass level of the plot: member `index` (0-based) of `field`."""
    field: str
    index: int
    pdg: int
    mass: float
    sm: bool


def spectrum_levels(result, sm: bool = False,
                    fields: Optional[Sequence[str]] = None) -> List[Level]:
    """The levels shown by plot_spectrum(), without plotting.

    Goldstone bosons (PDG code 0), massless particles and particles
    without a finite pole mass are left out.  The masses are absolute
    values (Majorana fermions can have negative mass parameters).  With
    sm=False only BSM fields and the fields of the Higgs bosons are
    included; `fields` selects fields by name instead.
    """
    particles = result.metadata.particles
    known = {p.name for p in particles}
    if fields is not None:
        unknown = [f for f in fields if f not in known]
        if unknown:
            raise InputError(f"unknown fields: {', '.join(unknown)}")
    levels = []
    for p in particles:
        if fields is not None:
            if p.name not in fields:
                continue
        elif p.sm and not sm and 25 not in p.pdg:
            continue
        masses = result.pole_masses.get(p.name)
        if masses is None:
            continue
        masses = list(masses) if hasattr(masses, "__len__") else [masses]
        for i, (pdg, mass) in enumerate(zip(p.pdg, masses)):
            mass = abs(float(mass))
            if pdg == 0 or not math.isfinite(mass) or mass == 0:
                continue
            levels.append(Level(field=p.name, index=i, pdg=abs(pdg), mass=mass, sm=p.sm))
    return levels


def decay_arrows(result, levels: Sequence[Level], min_br: float,
                 parents: Optional[Sequence[str]] = None) -> List[Tuple[Level, Level, float]]:
    """(parent, daughter, BR) for every pair of plotted levels: the BR is
    the sum of the branching ratios of the parent's channels that contain
    the daughter (particle or antiparticle).  Pairs below min_br are left
    out, and so are parents not in `parents` (if given)."""
    by_pdg = {lv.pdg: lv for lv in levels}
    arrows = []
    for parent in levels:
        if parent.sm or (parents is not None and parent.field not in parents):
            continue
        # FlexibleDecay writes the decays of a charged particle under the
        # PDG code of the field's own state, which can be the antiparticle
        # of the plotted level (Cha, Hpm of the MSSM: -1000024, -37); the
        # daughters are compared by |PDG|, so either one gives the arrows.
        decays = result.decays()
        try:
            decay = decays.by_pdg(parent.pdg)
        except KeyError:
            try:
                decay = decays.by_pdg(-parent.pdg)
            except KeyError:
                continue
        brs: Dict[int, float] = {}
        for ch in decay.channels:
            for pdg in {abs(p) for p in ch.pdg}:
                if pdg in by_pdg and pdg != parent.pdg:
                    brs[pdg] = brs.get(pdg, 0.0) + ch.br
        for pdg, br in brs.items():
            if br >= min_br:
                arrows.append((parent, by_pdg[pdg], br))
    return arrows


def _label_groups(ys: Sequence[float], min_gap: float) -> List[List[int]]:
    """Groups of consecutive levels (sorted ys) closer than min_gap."""
    groups: List[List[int]] = []
    for i, y in enumerate(ys):
        if groups and y - ys[groups[-1][-1]] < min_gap:
            groups[-1].append(i)
        else:
            groups.append([i])
    return groups


def _index_label(indices: Sequence[int]) -> str:
    """1, 2, 3, 5 -> "1-3,5" (runs of three or more as ranges)."""
    runs: List[List[int]] = []
    for i in indices:
        if runs and i == runs[-1][-1] + 1:
            runs[-1].append(i)
        else:
            runs.append([i])
    return ",".join(f"{r[0]}-{r[-1]}" if len(r) > 2 else ",".join(map(str, r)) for r in runs)


def _spread(ys: Sequence[float], gap: float) -> List[float]:
    """Positions near the sorted ys with at least `gap` between neighbours:
    overlapping labels form clusters, each centred on its levels."""
    clusters: List[List[int]] = []   # indices of the labels of each cluster
    start: List[float] = []          # position of the first label of each cluster
    for i in range(len(ys)):
        clusters.append([i])
        start.append(ys[i])
        while len(clusters) > 1 and start[-2] + gap * len(clusters[-2]) > start[-1]:
            members = clusters[-2] + clusters.pop()
            start.pop()
            clusters[-1] = members
            start[-1] = sum(ys[j] - gap * k for k, j in enumerate(members)) / len(members)
    pos: List[float] = []
    for members, y0 in zip(clusters, start):
        pos.extend(y0 + gap * k for k in range(len(members)))
    return pos


def plot_spectrum(result, ax=None, sm: bool = False,
                  fields: Optional[Sequence[str]] = None,
                  decays: Union[bool, Sequence[str]] = False, min_br: float = 0.1,
                  log: bool = False,
                  mass_range: Optional[Tuple[float, float]] = None,
                  fontsize: float = 9) -> Any:
    """Plot the pole mass spectrum of `result`; see Result.plot_spectrum()."""
    try:
        import matplotlib.pyplot as plt  # pylint: disable=import-outside-toplevel
    except ImportError as exc:
        raise ImportError("plot_spectrum() needs matplotlib") from exc

    levels = spectrum_levels(result, sm=sm, fields=fields)
    if not levels:
        raise InputError("no particles with a finite, nonzero pole mass to plot")

    # one column per field, ordered by the lightest member (or as given)
    columns: Dict[str, List[Level]] = {}
    for lv in levels:
        columns.setdefault(lv.field, []).append(lv)
    if fields is not None:
        names = [f for f in fields if f in columns]
    else:
        names = sorted(columns, key=lambda n: min(lv.mass for lv in columns[n]))
    step = 1.4   # distance of the columns, room for the labels
    x_of = {n: step * i for i, n in enumerate(names)}
    parents = None if decays is True or not decays else list(decays)
    if parents is not None:
        unknown = [f for f in parents if f not in columns]
        if unknown:
            raise InputError(f"decays: fields not plotted: {', '.join(unknown)}")

    if ax is None:
        _, ax = plt.subplots(figsize=(max(4.0, 1.2 * len(names) + 1.0), 5.5))

    half = 0.3   # half width of a level line
    for name in names:
        for lv in columns[name]:
            ax.plot([x_of[name] - half, x_of[name] + half], [lv.mass, lv.mass],
                    color=_SM_COLOR if lv.sm else _BSM_COLOR, lw=2, solid_capstyle="round")

    masses = [lv.mass for lv in levels]
    if mass_range is not None:
        lo, hi = mass_range
    elif log:
        lo, hi = min(masses) / 1.5, max(masses) * 1.5
    else:
        lo, hi = 0.0, max(masses) * 1.08
    if log:
        ax.set_yscale("log")
    ax.set_ylim(lo, hi)
    ax.set_xlim(-0.6, step * (len(names) - 1) + 1.1)

    if decays:
        for parent, daughter, br in decay_arrows(result, levels, min_br, parents):
            x0, x1 = x_of[parent.field], x_of[daughter.field]
            same = x0 == x1
            ax.annotate("", xy=(x1 + (0.1 if same else 0), daughter.mass),
                        xytext=(x0 + (0.1 if same else 0), parent.mass),
                        arrowprops={"arrowstyle": "-|>", "color": _ARROW_COLOR,
                                    "alpha": 0.55, "lw": 0.4 + 1.6 * br,
                                    "shrinkA": 2, "shrinkB": 2,
                                    "connectionstyle": f"arc3,rad={-0.4 if same else 0.0}"})

    # labels right of the lines: levels that overlap on the plot share a
    # label, the others are spread so that they don't overlap
    ax.figure.canvas.draw()
    to_px = ax.transData.transform
    to_data = ax.transData.inverted().transform
    line_px = 1.2 * fontsize * ax.figure.dpi / 72.0
    for name in names:
        col = sorted(columns[name], key=lambda lv: lv.mass)
        x = x_of[name] + half
        ys_px = [to_px((x, lv.mass))[1] for lv in col]
        groups = _label_groups(ys_px, 2.5)
        centres = [sum(ys_px[i] for i in g) / len(g) for g in groups]
        for group, y_px, pos_px in zip(groups, centres, _spread(centres, line_px)):
            idx = _index_label(sorted(col[i].index + 1 for i in group))
            label = name if len(columns[name]) == 1 else f"{name}({idx})"
            y_text = to_data((0, pos_px))[1]
            y_line = to_data((0, y_px))[1]
            if abs(pos_px - y_px) > 1:
                ax.plot([x + 0.02, x + 0.12], [y_line, y_text], color=_SM_COLOR, lw=0.5)
            ax.text(x + 0.14, y_text, label, va="center", ha="left", fontsize=fontsize)

    ax.set_xticks([x_of[n] for n in names])
    ax.set_xticklabels(names)
    ax.set_ylabel("pole mass / GeV")
    ax.set_title(f"{result.model} spectrum" + (f", decays with BR ≥ {min_br:g}" if decays else ""),
                 fontsize=fontsize + 1)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(axis="y", color="#e0e0e0", lw=0.5)
    ax.set_axisbelow(True)
    return ax
