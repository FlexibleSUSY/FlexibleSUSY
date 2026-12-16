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

"""The results of the compiled backend agree with the SLHA output of
run_<M>.x, for every model in models/ whose Python module is built.

The Result is written back to SLHA entries with the metadata only (blocks,
indices, GUT normalization, PDG codes, IM blocks), independently of the
SLHA readers of the package, and compared with the output of run_<M>.x for
the same input (models/<M>/LesHouches.in.<M>):

- every value of the Result is in the output and equal to its 9 digits;
- the MASS block and the blocks of the mixing matrices contain nothing
  else;
- the decays: widths, channels and branching ratios;
- the whole SLHA output of the compiled module (Result.slha, after the
  observables and decays are calculated) block by block with the output
  of run_<M>.x, numerically: this covers the blocks without Python values
  (ExtraSLHAOutputBlocks, e.g. FlexibleSUSYLowEnergy, EFFHIGGSCOUPLINGS),
  OBSINFO and DCINFO, but only shows that the C++ code in the module
  agrees with run_<M>.x.

The entries of ExtraSLHAOutputBlocks have no Python values yet; they are
compared only through the whole output.
"""

import collections
import dataclasses
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import flexiblesusy as fs  # noqa: E402
from flexiblesusy import slha  # noqa: E402
from flexiblesusy.backends import compiled_backend  # noqa: E402
from _environment import setUpModule  # noqa: E402,F401

ROOT = Path(__file__).resolve().parents[2]

# 9 significant digits in the SLHA output; the absolute part allows for
# elements that are rounding noise, relative to the largest element of
# the same matrix
REL = 1e-8
ABS = 1e-12

# blocks of the output not compared as a whole: besides the echo of the
# input, the settings (written by the module also when they aren't in the
# input)
NOT_COMPARED = {"FLEXIBLESUSY", "FLEXIBLESUSYINPUT", "FLEXIBLEDECAY",
                "LTOLCONVERSION"}


def built_models():
    """Models in models/ with metadata, run_<M>.x, an SLHA input and a
    Python module for this interpreter."""
    models = []
    models_dir = ROOT / "models"
    if not models_dir.is_dir():
        return models
    for d in sorted(models_dir.iterdir()):
        name = d.name
        if not ((d / f"{name}_metadata.json").is_file() and (d / f"run_{name}.x").is_file()
                and (d / f"LesHouches.in.{name}").is_file()):
            continue
        try:
            model = fs.Model(name, root=ROOT, backend="slha")
        except fs.FlexibleSUSYError:
            continue
        if compiled_backend.module_path(model) is not None:
            models.append(name)
    return models


def _elements(value, shape):
    """(0-based index, element) of a number or (nested) array."""
    if not shape:
        return [((), value)]
    result = []
    for i in range(shape[0]):
        result += [((i,) + idx, v) for idx, v in _elements(value[i], shape[1:])]
    return result


def _slha_key(idx):
    key = tuple(i + 1 for i in idx)
    return key[0] if len(key) == 1 else key


class Expected:
    """SLHA entries expected from a Result, with the tolerance of each."""

    def __init__(self):
        self.entries = {}  # (block, key) -> (value, absolute tolerance)

    def add(self, block, key, value, scale):
        self.entries[(block.upper(), key)] = (value, REL * abs(value) + ABS * scale)

    def add_parameter(self, info, value):
        """A mixing matrix or model parameter at its SLHA location; the
        imaginary parts go to the IM block."""
        loc = info.slha
        if loc is None:
            return
        elements = _elements(value, info.shape)
        scale = max((abs(v) for _, v in elements), default=0.0)
        for idx, v in elements:
            v = complex(v) * info.slha_factor
            key = loc.index if loc.index is not None else _slha_key(idx)
            self.add(loc.block, key, v.real, scale)
            if info.kind == "complex":
                self.add("IM" + loc.block, key, v.imag, scale)


def expected_entries(res, metadata):
    exp = Expected()
    for p in metadata.particles:
        masses = res.pole_masses.get(p.name)
        if masses is None:
            continue
        for code, m in zip(p.pdg, masses):
            if code != 0:
                exp.add("MASS", abs(code), float(m), 0.0)
    for info in metadata.mixing_matrices:
        if info.name in res.mixings:
            exp.add_parameter(info, res.mixings[info.name])
    for info in metadata.model_parameters:
        if info.name in res.parameters.values:
            exp.add_parameter(info, res.parameters[info.name])
    return exp


def _parse_raw(text):
    """Blocks and decays of SLHA text in order: (header, entries), each a
    list of tokens; comments dropped."""
    result = []
    for raw in text.splitlines():
        tokens = raw.split("#", 1)[0].split()
        if not tokens:
            continue
        if tokens[0].upper() in ("BLOCK", "DECAY"):
            result.append(([t.upper() for t in tokens[:2]] + tokens[2:], []))
        elif result:
            result[-1][1].append(tokens)
    return result


def _same_tokens(a, b):
    if len(a) != len(b):
        return False
    for x, y in zip(a, b):
        try:
            fx, fy = float(x), float(y)
        except ValueError:
            if x != y:
                return False
            continue
        if math.isnan(fx) and math.isnan(fy):
            continue
        # relative only: both are written by the same C++ code, and the
        # output has small values (a_e ~ 1e-14, EDMs ~ 1e-30)
        if abs(fx - fy) > REL * abs(fy):
            return False
    return True


def compare_whole_output(ref_text, text, skip):
    """Differences of two SLHA outputs, block by block in their order,
    leaving out the blocks named in skip (upper case)."""
    def kept(t):
        return [b for b in _parse_raw(t) if b[0][0] == "DECAY" or b[0][1] not in skip]
    ref, mine = kept(ref_text), kept(text)
    errors = []
    names = collections.Counter(" ".join(h[:2]) for h, _ in ref)
    my_names = collections.Counter(" ".join(h[:2]) for h, _ in mine)
    if names != my_names:
        errors.append(f"only in run_x: {sorted((names - my_names).elements())}, "
                      f"only in the module: {sorted((my_names - names).elements())}")
        return errors
    for (h1, e1), (h2, e2) in zip(ref, mine):
        name = " ".join(h1[:2])
        if h1[:2] != h2[:2]:
            errors.append(f"{name} where the module has {' '.join(h2[:2])}")
            return errors
        if not _same_tokens(h1[2:], h2[2:]):
            errors.append(f"{name}: {h1[2:]} != {h2[2:]}")
        if len(e1) != len(e2):
            errors.append(f"{name}: {len(e1)} entries, the module {len(e2)}")
            continue
        for x, y in zip(e1, e2):
            if not _same_tokens(x, y):
                errors.append(f"{name}: {' '.join(x)} != {' '.join(y)}")
    return errors


class ConsistencyTests(unittest.TestCase):

    def run_executable(self, name, input_text):
        """The SLHA output of run_<M>.x, as text."""
        with tempfile.TemporaryDirectory() as tmp:
            input_file = Path(tmp) / "in.slha"
            output_file = Path(tmp) / "out.slha"
            input_file.write_text(input_text)
            subprocess.run([str(ROOT / "models" / name / f"run_{name}.x"),
                            f"--slha-input-file={input_file}",
                            f"--slha-output-file={output_file}"],
                           cwd=str(ROOT), capture_output=True, check=False)
            return output_file.read_text()

    def check_model(self, name):
        """List of differences between the Result and the output."""
        model = fs.Model(name, root=ROOT, backend="compiled")
        backend = model.backend
        point = model.default_point()
        # the input as the module reads it (calculate() adjusts settings;
        # both use the current loop library, in FlexibleSUSY[31])
        session_point = dataclasses.replace(point,
                                            settings=backend._settings_for_session(point))
        blocks = model.to_slha_blocks(session_point)
        blocks["FlexibleSUSY"][15] = 1.0     # run_<M>.x calculates the observables
        output_text = self.run_executable(name, slha.write(blocks))
        output = slha.read(output_text)
        res = model.calculate(point)

        errors = []
        spinfo = output.block("SPINFO")
        if res.ok != (spinfo is None or 4 not in spinfo):
            errors.append(f"ok = {res.ok}, but SPINFO is {spinfo}")

        exp = expected_entries(res, model.metadata)
        for (block, key), (value, tol) in exp.entries.items():
            data = output.block(block)
            if data is None and block.startswith("IM"):
                # imaginary parts are written only if they don't vanish
                if abs(value) > tol:
                    errors.append(f"{block} {key}: {value}, but no block {block}")
                continue
            if data is None or key not in data:
                errors.append(f"{block} {key}: {value} not in the output")
                continue
            ref = data[key]
            if abs(value - ref) > tol + REL * abs(ref):
                errors.append(f"{block} {key}: {value} != {ref}")

        # blocks that only hold values of the Result
        owned = {"MASS"} | {i.slha.block.upper() for i in model.metadata.mixing_matrices
                            if i.slha is not None}
        owned |= {"IM" + b for b in owned}
        for block in sorted(owned):
            data = output.block(block)
            for key in (data.keys() if data is not None else []):
                if (block, key) not in exp.entries:
                    errors.append(f"{block} {key}: {data[key]} in the output, not in the Result")

        # (not for models generated without decays, FSCalculateDecays = False)
        with_decays = (point.decay_settings.calculate_decays and res.ok
                       and backend.module.Session.has_decays())
        if with_decays:
            errors += self.check_decays(res, output)

        if res.ok:
            res.observables()
            if with_decays:
                res.decays()
            if backend.module.Session.has_unitarity():
                errors += self.check_unitarity(res, output)
            skip = NOT_COMPARED | {b.upper() for b in blocks}
            errors += compare_whole_output(output_text, res.slha, skip)
        return errors

    @staticmethod
    def check_unitarity(res, output):
        u = res.unitarity()
        block = output.block("FLEXIBLESUSYUNITARITY")
        if block is None:
            return [f"unitarity {u}, but no block FlexibleSUSYUnitarity"]
        errors = []
        if u.allowed != (block[0] != 0):
            errors.append(f"unitarity allowed = {u.allowed} != {block[0]}")
        if abs(u.max_abs_re_eigenvalue - block[1]) > REL * abs(block[1]):
            errors.append(f"unitarity max |Re a0| = {u.max_abs_re_eigenvalue} != {block[1]}")
        if abs(u.scale - block.scale) > REL * block.scale:
            errors.append(f"unitarity scale {u.scale} != {block.scale}")
        return errors

    @staticmethod
    def check_decays(res, output):
        errors = []
        mine = {d.pdg: d for d in res.decays()}
        for code in sorted(set(mine) ^ set(output.decays)):
            errors.append(f"DECAY {code}: only in the {'Result' if code in mine else 'output'}")
        for code in sorted(set(mine) & set(output.decays)):
            d, ref = mine[code], output.decays[code]
            if abs(d.width - ref.width) > REL * abs(ref.width):
                errors.append(f"DECAY {code}: width {d.width} != {ref.width}")
            channels = {tuple(sorted(c.pdg)): c.br for c in d.channels}
            refs = {tuple(sorted(c.pdg)): c.br for c in ref.channels}
            for fs_ in sorted(set(channels) ^ set(refs)):
                where = "Result" if fs_ in channels else "output"
                errors.append(f"DECAY {code} -> {fs_}: only in the {where}")
            for fs_ in sorted(set(channels) & set(refs)):
                if abs(channels[fs_] - refs[fs_]) > REL * refs[fs_]:
                    errors.append(f"DECAY {code} -> {fs_}: BR {channels[fs_]} != {refs[fs_]}")
        return errors

    def test_all_built_models(self):
        models = built_models()
        if not models:
            self.skipTest("no model with a Python module built")
        for name in models:
            with self.subTest(model=name):
                errors = self.check_model(name)
                if errors:
                    self.fail(f"{name}: {len(errors)} differences:\n  "
                              + "\n  ".join(errors[:40]))


if __name__ == "__main__":
    unittest.main()
