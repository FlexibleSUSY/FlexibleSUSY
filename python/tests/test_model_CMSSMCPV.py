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

"""Tests with the generated CMSSMCPV (CP-violating Higgs sector, complex inputs);
skipped if models/CMSSMCPV isn't built."""

import dataclasses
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
MODEL_DIR = ROOT / "models" / "CMSSMCPV"
HAVE_MODEL = (MODEL_DIR / "run_CMSSMCPV.x").is_file() and (MODEL_DIR / "CMSSMCPV_metadata.json").is_file()


def run_directly(model, point) -> slha.SLHA:
    """Output of run_CMSSMCPV.x for a point."""
    with tempfile.TemporaryDirectory() as tmp:
        input_file, output_file = Path(tmp) / "in.slha", Path(tmp) / "out.slha"
        input_file.write_text(slha.write(model.to_slha_blocks(point)))
        subprocess.run([str(MODEL_DIR / "run_CMSSMCPV.x"), f"--slha-input-file={input_file}",
                        f"--slha-output-file={output_file}"], cwd=str(ROOT), capture_output=True)
        return slha.read(output_file.read_text())


def have_module():
    return HAVE_MODEL and compiled_backend.module_path(fs.Model("CMSSMCPV", root=ROOT)) is not None


@unittest.skipUnless(have_module(), "CMSSMCPV and its Python module not built for this interpreter")
class CMSSMCPVTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        fs.set_loop_library(fs.LoopLibrary.COLLIER)
        cls.model = fs.Model("CMSSMCPV", root=ROOT)
        cls.point = cls.model.updated(
            cls.model.default_point(),
            decay_settings=fs.DecaySettings(calculate_decays=True, print_effc_block=True))

    @classmethod
    def tearDownClass(cls):
        fs.set_loop_library(None)

    def test_inputs(self):
        names = [p.name for p in self.model.input_parameters]
        # inputs of their own in IMMINPAR, not imaginary parts of others
        for name in ("Imm12", "SinPhiMu", "ImAzero"):
            self.assertIn(name, names)
        # PhaseMu isn't in the shipped input file: zero, as with run_CMSSMCPV.x
        self.assertEqual(self.point.inputs["PhaseMu"], 0j)

    def test_same_as_executable_and_no_effc_block(self):
        res = self.model.calculate(self.point)
        ref = run_directly(self.model, self.point)
        self.assertTrue(res.ok, res.problems)
        self.assertEqual(res.blocks.block("MASS").entries, ref.block("MASS").entries)
        # hh(1) is the neutral Goldstone boson (index 0); the output has
        # 9 significant digits
        h = res.decays()["hh", 1]
        width = ref.decays[h.pdg].width
        self.assertAlmostEqual(h.width, width, delta=1e-8 * width)
        # as run_CMSSMCPV.x: no EFFHIGGSCOUPLINGS for a CP-violating Higgs sector
        self.assertNotIn("EFFHIGGSCOUPLINGS", ref)
        output = slha.read(self.model.backend._session(res).slha_output())
        self.assertNotIn("EFFHIGGSCOUPLINGS", output)

    def test_amm_and_edm_without_entry(self):
        # the model file has AMM[Fe[2]] and EDM[Fe[1..3]], not AMM[Fe[1]]
        res = self.model.calculate(self.point)
        obs = self.model.calculate(self.point).observables()
        self.assertNotIn("amm_Fe_0", obs)
        a_e = res.amm(0)
        self.assertTrue(0 < abs(a_e) < 1e-10, a_e)
        a_mu = res.amm(1)
        self.assertAlmostEqual(a_mu, obs["amm_Fe_1"], delta=1e-12 * abs(obs["amm_Fe_1"]))
        # a_l scales roughly with the lepton mass squared
        self.assertAlmostEqual(a_mu / a_e, (105.66 / 0.511)**2, delta=0.2 * (105.66 / 0.511)**2)
        edm = res.edm()
        for i in range(3):
            self.assertAlmostEqual(edm[i], obs[f"edm_Fe_{i}"],
                                   delta=1e-12 * abs(obs[f"edm_Fe_{i}"]))
        self.assertNotEqual(edm[0], 0.0)                               # CP phases


if __name__ == "__main__":
    unittest.main()
