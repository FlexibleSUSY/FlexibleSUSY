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

"""Tests of Result.amm_gm2calc() with the generated CMSSMNoFV (MSSM input
of GM2Calc) and THDMII (2HDM input); each skipped if the model or its
Python module isn't built, and all if FlexibleSUSY is configured without
GM2Calc."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import flexiblesusy as fs  # noqa: E402
from flexiblesusy.backends import compiled_backend  # noqa: E402
from _environment import setUpModule  # noqa: E402,F401

ROOT = Path(__file__).resolve().parents[2]


def have_gm2calc():
    config = ROOT / "config" / "config.h"
    return config.is_file() and "#define ENABLE_GM2CALC 1" in config.read_text()


def have_module(name):
    model_dir = ROOT / "models" / name
    return ((model_dir / f"run_{name}.x").is_file()
            and (model_dir / f"{name}_metadata.json").is_file()
            and compiled_backend.module_path(fs.Model(name, root=ROOT, backend="slha")) is not None)


class GM2CalcTestBase:
    """Checks for one model with aMuonGM2Calc and aMuonGM2CalcUncertainty."""
    MODEL = ""

    @classmethod
    def setUpClass(cls):
        cls.model = fs.Model(cls.MODEL, root=ROOT, backend="compiled")
        cls.point = cls.model.default_point()

    def test_amm_gm2calc(self):
        everything = self.model.calculate(self.point).observables()
        ref = everything["a_muon_gm2calc"]
        ref_unc = everything["a_muon_gm2calc_uncertainty"]
        self.assertNotEqual(ref, 0.0)
        self.assertGreater(ref_unc, 0.0)

        res = self.model.calculate(self.point)
        amu = res.amm_gm2calc()
        # the same calculation as the observable, from the same model
        self.assertEqual(amu, ref)
        self.assertEqual(res.amm_gm2calc(uncertainty=True), ref_unc)
        self.assertEqual(res.amm_gm2calc(), amu)                       # cached
        # not written to the SLHA output
        self.assertNotIn("FlexibleSUSYLowEnergy", res.blocks)


@unittest.skipUnless(have_gm2calc() and have_module("CMSSMNoFV"),
                     "GM2Calc, CMSSMNoFV or its Python module not available")
class CMSSMNoFVTest(GM2CalcTestBase, unittest.TestCase):
    MODEL = "CMSSMNoFV"

    def test_compared_with_amm(self):
        # GM2Calc's 2-loop a_mu and FlexibleSUSY's 1-loop one agree roughly
        # (the muon is a field of its own, Fm, in the NoFV models)
        res = self.model.calculate(self.point)
        amu = res.amm_gm2calc()
        self.assertLess(abs(amu - res.amm(0, field="Fm")), 0.2 * abs(amu))


@unittest.skipUnless(have_gm2calc() and have_module("THDMII"),
                     "GM2Calc, THDMII or its Python module not available")
class THDMIITest(GM2CalcTestBase, unittest.TestCase):
    MODEL = "THDMII"

    def test_without_unitarity(self):
        # generated here with FSUnitarityConstraints = False
        res = self.model.calculate(self.model.default_point())
        if self.model.backend.module.Session.has_unitarity():
            self.skipTest("THDMII generated with unitarity constraints")
        with self.assertRaisesRegex(fs.InputError, "without unitarity constraints"):
            res.unitarity()


@unittest.skipUnless(have_module("MSSM"), "MSSM or its Python module not built")
class WithoutGM2CalcTest(unittest.TestCase):
    def test_model_without_gm2calc(self):
        model = fs.Model("MSSM", root=ROOT, backend="compiled")
        res = model.calculate(model.default_point())
        with self.assertRaisesRegex(fs.InputError, "no a_mu with GM2Calc"):
            res.amm_gm2calc()


if __name__ == "__main__":
    unittest.main()
