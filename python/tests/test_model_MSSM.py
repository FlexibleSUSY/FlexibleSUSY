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

"""Tests with the generated MSSM; skipped if models/MSSM isn't built.

The tests run with the SLHA backend and, if the Python module of the MSSM
is built for this interpreter, with the compiled backend.
"""

import dataclasses
import math
import os
import subprocess
import sys
import tempfile
import time
import unittest

import numpy as np
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import flexiblesusy as fs  # noqa: E402
from flexiblesusy import slha  # noqa: E402
from flexiblesusy.backends import compiled_backend  # noqa: E402
from _environment import setUpModule  # noqa: E402,F401

ROOT = Path(__file__).resolve().parents[2]
MODEL_DIR = ROOT / "models" / "MSSM"
EXE = MODEL_DIR / "run_MSSM.x"
METADATA = MODEL_DIR / "MSSM_metadata.json"
HAVE_MSSM = EXE.is_file() and METADATA.is_file()


def have_module():
    return HAVE_MSSM and compiled_backend.module_path(fs.Model("MSSM", root=ROOT,
                                                              backend="slha")) is not None


def run_directly(input_file: Path) -> slha.SLHA:
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "out.slha"
        subprocess.run([str(EXE), f"--slha-input-file={input_file}",
                        f"--slha-output-file={out}"], cwd=str(ROOT), capture_output=True)
        return slha.read(out.read_text())


def with_decays(model, point):
    return model.updated(
        point, decay_settings=fs.DecaySettings(calculate_decays=True, min_br_to_print=0))


class MSSMBackendTests:
    """Tests run with each backend (BACKEND set by the subclasses)."""

    BACKEND = ""

    @classmethod
    def setUpClass(cls):
        # decays with the loop-induced ones need Collier
        fs.set_loop_library(fs.LoopLibrary.COLLIER)
        cls.model = fs.Model("MSSM", root=ROOT, backend=cls.BACKEND)
        cls.point = cls.model.default_point()

    @classmethod
    def tearDownClass(cls):
        fs.set_loop_library(None)

    def test_backend(self):
        self.assertEqual(self.model.backend.name, self.BACKEND)

    def test_metadata(self):
        names = [p.name for p in self.model.input_parameters]
        self.assertIn("TanBeta", names)
        self.assertIn("mq2Input", names)
        particles = {p.name: p for p in self.model.metadata.particles}
        self.assertEqual(particles["hh"].multiplicity, 2)
        self.assertEqual(particles["hh"].pdg, (25, 35))

    def test_same_as_executable(self):
        """The spectrum equals the one of run_MSSM.x for the same input."""
        with tempfile.TemporaryDirectory() as tmp:
            input_file = Path(tmp) / "in.slha"
            input_file.write_text(slha.write(self.model.to_slha_blocks(self.point)))
            direct = run_directly(input_file)
        res = self.model.calculate(self.point)
        self.assertTrue(res.ok, res.problems)
        mass = direct.block("MASS")
        self.assertEqual(sorted(mass.keys()), sorted(res.blocks.block("MASS").keys()))
        for key, value in mass:
            self.assertEqual(res.blocks.block("MASS")[key], value, key)
        # 9 significant digits in the SLHA output
        self.assertAlmostEqual(res.pole_masses["hh"][0], mass[25], delta=1e-8 * mass[25])
        zh = direct.block("SCALARMIX")[(1, 2)]
        self.assertAlmostEqual(res.mixings["ZH"][0][1], zh, delta=1e-8 * abs(zh))

    def test_gauge_couplings_not_gut_normalized(self):
        res = self.model.calculate(self.point)
        gY = res.blocks.block("GAUGE")[1]
        self.assertAlmostEqual(res.parameters["g1"], gY * math.sqrt(5.0 / 3.0))
        self.assertGreater(res.parameters.scale, 0)

    def test_problems(self):
        # one iteration with a very tight precision goal: no convergence
        point = self.model.updated(self.point,
                                   settings=fs.Settings(max_iterations=1, precision=1e-15))
        res = self.model.calculate(point)
        self.assertFalse(res.ok)
        self.assertTrue(any("convergence" in p for p in res.problems), res.problems)
        with self.assertRaises(fs.CalculationError):
            self.model.calculate(point, raise_on_problems=True)

    def test_decays_requested(self):
        res = self.model.calculate(with_decays(self.model, self.point))
        self.assertTrue(res.ok, res.problems)
        h = res.decays()["hh", 0]
        self.assertGreater(h.width, 0)
        self.assertAlmostEqual(sum(c.br for c in h.channels), 1.0, places=6)
        bb = [c for c in h.channels if sorted(c.pdg) == [-5, 5]]
        self.assertEqual(len(bb), 1)

    def test_spectrum_levels_and_decay_arrows(self):
        from flexiblesusy.plot import decay_arrows, spectrum_levels
        res = self.model.calculate(with_decays(self.model, self.point))
        levels = spectrum_levels(res)
        fields = {l.field for l in levels}
        self.assertIn("hh", fields)                       # Higgs bosons always shown
        self.assertNotIn("Fe", fields)
        self.assertNotIn(0, [l.pdg for l in levels])      # no Goldstone bosons
        self.assertTrue(all(l.mass > 0 for l in levels))  # |m| of the neutralinos
        self.assertEqual(len([l for l in levels if l.field == "Ah"]), 1)
        self.assertIn("Fe", {l.field for l in spectrum_levels(res, sm=True)})
        self.assertEqual({l.field for l in spectrum_levels(res, fields=["Chi", "Cha"])},
                         {"Chi", "Cha"})
        with self.assertRaises(fs.InputError):
            spectrum_levels(res, fields=["Xyz"])
        # the BR of an arrow is the sum over the channels with the daughter
        arrows = decay_arrows(res, levels, 0.0, parents=["Chi"])
        self.assertTrue(arrows)
        self.assertEqual({p.field for p, _, _ in arrows}, {"Chi"})
        parent, daughter, br = max(arrows, key=lambda a: a[2])
        channels = res.decays().by_pdg(parent.pdg).channels
        expected = sum(c.br for c in channels if daughter.pdg in {abs(q) for q in c.pdg})
        self.assertAlmostEqual(br, expected, places=12)
        self.assertTrue(all(b >= 0.3 for _, _, b in decay_arrows(res, levels, 0.3)))

    def test_plot_spectrum(self):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
        except ImportError:
            self.skipTest("matplotlib not installed")
        res = self.model.calculate(with_decays(self.model, self.point))
        ax = res.plot_spectrum(decays=["Chi", "Cha"])
        labels = [t.get_text() for t in ax.texts]
        self.assertIn("hh(1)", labels)
        self.assertIn("Glu", labels)                      # one member: no index
        self.assertTrue([t for t in ax.texts if getattr(t, "arrow_patch", None)])  # decay arrows
        plt.close(ax.figure)
        _, ax = plt.subplots()
        self.assertIs(res.plot_spectrum(ax=ax, sm=True, log=True), ax)
        self.assertEqual(ax.get_yscale(), "log")
        with self.assertRaises(fs.InputError):
            res.plot_spectrum(ax=ax, decays=["Fe"])       # not plotted
        plt.close(ax.figure)


@unittest.skipUnless(HAVE_MSSM, "MSSM not generated and built")
class MSSMSLHABackendTest(MSSMBackendTests, unittest.TestCase):
    BACKEND = "slha"

    def test_roundtrip_of_shipped_input(self):
        """Reading, validating and writing the shipped input changes nothing."""
        direct = run_directly(MODEL_DIR / "LesHouches.in.MSSM")
        res = self.model.calculate(self.model.default_point())
        self.assertEqual(res.blocks.block("MASS").entries, direct.block("MASS").entries)


@unittest.skipUnless(have_module(), "Python module of the MSSM not built for this interpreter")
class MSSMCompiledBackendTest(MSSMBackendTests, unittest.TestCase):
    BACKEND = "compiled"

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.slha_model = fs.Model("MSSM", root=ROOT, backend="slha")

    def test_auto_selects_compiled(self):
        self.assertEqual(fs.Model("MSSM", root=ROOT).backend.name, "compiled")

    def test_same_as_slha_backend(self):
        res = self.model.calculate(self.point)
        ref = self.slha_model.calculate(self.point)
        self.assertEqual(res.blocks.block("MASS").entries, ref.blocks.block("MASS").entries)
        self.assertEqual(res.problems, ref.problems)

    def test_slha_is_current_output(self):
        point = self.model.updated(
            self.point, settings=dataclasses.replace(self.point.settings, calculate_sm_masses=True),
            decay_settings=fs.DecaySettings(calculate_decays=False))
        res = self.model.calculate(point)
        # the output has empty decay blocks before the decays are calculated
        self.assertFalse(any(d.channels for d in res.blocks.decays.values()))
        res.decays()
        self.assertTrue(res.blocks.decays[25].channels)
        res.release()
        with self.assertRaisesRegex(fs.BackendError, "released"):
            res.slha

    def test_observables_on_demand(self):
        res = self.model.calculate(self.point)
        self.assertIsNone(res._observables)
        masses = dict(res.blocks.block("MASS").entries)

        start = time.perf_counter()
        obs = res.observables()
        on_demand = time.perf_counter() - start
        start = time.perf_counter()
        self.model.calculate(self.point)
        spectrum = time.perf_counter() - start
        # the spectrum isn't recalculated: much faster than a spectrum
        self.assertLess(on_demand, 0.5 * spectrum, (on_demand, spectrum))

        self.assertTrue(obs.ok, obs.problems)
        self.assertIn("amm_Fe_1", obs)
        self.assertNotEqual(obs["amm_Fe_1"], 0.0)
        # cached: the same values, not calculated again
        again = res.observables()
        self.assertEqual(list(again), list(obs))
        self.assertEqual(again["amm_Fe_1"], obs["amm_Fe_1"])
        self.assertEqual(dict(res.blocks.block("MASS").entries), masses)

    def test_observables_same_as_run_x(self):
        # FlexibleSUSYLowEnergy 21 is AMM[Fe[2]] in the MSSM's model file
        obs = self.model.calculate(self.point).observables()
        blocks = self.model.to_slha_blocks(self.point)
        blocks["FlexibleSUSY"][15] = 1.0
        with tempfile.TemporaryDirectory() as tmp:
            input_file = Path(tmp) / "in.slha"
            input_file.write_text(slha.write(blocks))
            out = run_directly(input_file)
        ref = out.block("FlexibleSUSYLowEnergy").get(21)
        self.assertAlmostEqual(obs["amm_Fe_1"], ref, delta=1e-8 * abs(ref))

    def test_amm_and_edm(self):
        everything = self.model.calculate(self.point).observables()
        res = self.model.calculate(self.point)
        amu = res.amm(1)
        # as AMM[Fe[2]] in the observables (the same calculation)
        self.assertAlmostEqual(amu, everything["amm_Fe_1"],
                               delta=1e-12 * abs(everything["amm_Fe_1"]))
        self.assertEqual(res.amm(1), amu)                              # cached
        # independent of the observables: not in the SLHA output
        self.assertNotIn("FlexibleSUSYLowEnergy", res.blocks)
        obs = res.observables()
        self.assertClose(obs["amm_Fe_1"], amu)
        self.assertEqual(set(obs.values), set(everything.values))
        low = res.blocks.block("FlexibleSUSYLowEnergy")
        self.assertAlmostEqual(low.get(21), amu, delta=1e-8 * abs(amu))  # 9 digits

        self.assertClose(res.amm(0), obs["amm_Fe_0"])
        self.assertClose(res.amm(2), obs["amm_Fe_2"])
        edm = res.edm()
        for i in range(3):
            self.assertLessEqual(abs(edm[i] - obs[f"edm_Fe_{i}"]), 1e-12 * abs(obs[f"edm_Fe_{i}"]))
        self.assertEqual(res.edm(1), edm[1])
        # the uncertainty (no entry in the MSSM's model file)
        self.assertGreater(res.amm(1, uncertainty=True), 0)
        self.assertEqual(res.amm(1, field="Fe"), amu)

        with self.assertRaisesRegex(fs.InputError, "invalid generation index 3 of Fe"):
            res.amm(3)
        with self.assertRaisesRegex(fs.InputError, "invalid generation index -1"):
            res.edm(-1)
        with self.assertRaisesRegex(fs.InputError, "no a_l \\(AMM\\) of 'Fv'"):
            res.amm(0, field="Fv")

    def assertClose(self, a, b, rel=1e-12):
        self.assertLessEqual(abs(a - b), rel * abs(b), (a, b))

    def test_lfv(self):
        # the MSSM's model file has BR(mu -> e gamma), BR(mu -> 3e) and
        # mu -> e conversion in Al (entries 26, 31, 41); slepton flavour
        # mixing for non-zero values
        ml2 = np.array(self.point.inputs["ml2Input"])
        ml2[0, 1] = ml2[1, 0] = 300.0
        ml2[1, 2] = ml2[2, 1] = 500.0
        ml2[0, 2] = ml2[2, 0] = 200.0
        point = self.model.updated(self.point, ml2Input=ml2)
        everything = self.model.calculate(point).observables()
        res = self.model.calculate(point)

        br = res.br_l_to_l_gamma(1, 0)
        self.assertClose(br, everything["Fe1_to_Fe0_VP"])
        self.assertEqual(res.br_l_to_l_gamma(1, 0), br)                 # cached
        tau = res.br_l_to_l_gamma(2, 1)                                # no entry
        self.assertGreater(tau, 0)

        mu3e = res.br_l_to_3l(1, 0, 0, coefficients=True)
        ref = everything["Fe2to11bar1_All_1loop"]
        self.assertEqual(list(mu3e), ["BR", *fs.result.LFV_COEFFICIENTS])
        self.assertClose(mu3e["BR"], ref[0].real)
        for m, name in enumerate(fs.result.LFV_COEFFICIENTS, 1):
            self.assertClose(mu3e[name], ref[m])
        self.assertEqual(res.br_l_to_3l(1, 0, 0), mu3e["BR"])
        self.assertGreater(res.br_l_to_3l(2, 1, 0), 0)                # tau -> mu e e-bar

        cr = res.l_to_l_conversion(1, 0, "Al")
        self.assertClose(cr, everything["Fe2Fe1inAl_All_1loop"][0].real)
        # photon dipole dominance: BR(mu -> 3e)/BR(mu -> e gamma) ~ 0.006,
        # CR(mu -> e, Al)/BR(mu -> e gamma) ~ 0.0026
        self.assertTrue(1e-12 < br < 1e-8, br)
        self.assertTrue(0.003 < mu3e["BR"] / br < 0.015, mu3e["BR"] / br)
        self.assertTrue(0.0015 < cr / br < 0.005, cr / br)
        self.assertIn("V_LL", res.l_to_l_conversion(1, 0, "Au", coefficients=True))

        # not in the SLHA output; observables() calculates them again
        self.assertNotIn("FlexibleSUSYLowEnergy", res.blocks)
        res.observables()
        low = res.blocks.block("FlexibleSUSYLowEnergy")
        for entry, value in ((26, br), (31, mu3e["BR"]), (41, cr)):
            self.assertLessEqual(abs(low.get(entry) - value), 1e-8 * abs(value), entry)

        with self.assertRaisesRegex(fs.InputError, "must be heavier"):
            res.br_l_to_l_gamma(0, 1)
        with self.assertRaisesRegex(fs.InputError, "must be heavier"):
            res.br_l_to_3l(1, 1, 0)
        with self.assertRaisesRegex(fs.InputError, "no BR\\(l -> 3l'\\).*field='Fe', contributions='All', loops=1"):
            res.br_l_to_3l(1, 0, 0, loops=0)
        with self.assertRaisesRegex(fs.InputError, "mu -> e only"):
            res.l_to_l_conversion(2, 1, "Al")
        with self.assertRaisesRegex(fs.InputError, "unknown nucleus 'Pb'"):
            res.l_to_l_conversion(1, 0, "Pb")

    def test_amm_loop_library(self):
        res = self.model.calculate(self.point)
        with fs.using_loop_library("softsusy"):
            amu = res.amm(1)
        self.assertEqual(res.amm(1), amu)               # cached, not again with Collier
        obs = res.observables()                         # with Collier (set by the class)
        self.assertEqual(obs.loop_library, fs.LoopLibrary.COLLIER)
        # a separate calculation; the same value, as the FFV dipoles are
        # analytic (no loop library)
        self.assertClose(obs["amm_Fe_1"], amu)

    def test_unitarity(self):
        res = self.model.calculate(self.point)
        self.assertNotIn("FlexibleSUSYUnitarity", res.slha)
        u = res.unitarity()
        self.assertIsInstance(u, fs.UnitarityResult)
        self.assertIs(res.unitarity(), u)                # cached
        self.assertTrue(u.allowed)
        self.assertGreater(u.scale, 0)
        a0 = np.asarray(u.scattering_matrix)
        self.assertEqual(a0.shape[0], a0.shape[1])
        self.assertGreater(a0.shape[0], 1)
        self.assertClose(u.max_abs_re_eigenvalue, max(abs(np.linalg.eigvals(a0).real)))
        self.assertEqual(u.allowed, u.max_abs_re_eigenvalue < 0.5)
        # then also in the SLHA output, as run_MSSM.x writes it
        block = fs.slha.read(res.slha).block("FLEXIBLESUSYUNITARITY")
        self.assertEqual(block[0], 1.0)
        self.assertClose(block[1], u.max_abs_re_eigenvalue, rel=1e-8)
        self.assertIs(res.unitarity(finite_s=False), u)
        with self.assertRaises(NotImplementedError):
            res.unitarity(finite_s=True)

    def test_decays_on_demand(self):
        # same channels printed as with with_decays(), but not calculated right
        # away; decays need SM pole masses in the spectrum
        point = self.model.updated(
            self.point,
            settings=dataclasses.replace(self.point.settings, calculate_sm_masses=True),
            decay_settings=fs.DecaySettings(calculate_decays=False, min_br_to_print=0))
        res = self.model.calculate(point)
        self.assertIsNone(res._decays)
        decays = res.decays()
        ref = self.slha_model.calculate(with_decays(self.slha_model, self.point)).decays()
        self.assertEqual(len(decays), len(ref))
        for d in ref:
            mine = decays.by_pdg(d.pdg)
            # the SLHA output has 9 significant digits
            self.assertAlmostEqual(mine.width, d.width, delta=1e-8 * d.width, msg=d.particle)
            self.assertEqual([(c.pdg, c.final_state) for c in mine.channels],
                             [(c.pdg, c.final_state) for c in d.channels])
            for c, c_ref in zip(mine.channels, d.channels):
                self.assertAlmostEqual(c.br, c_ref.br, delta=1e-8 * c_ref.br, msg=(d.particle, c.pdg))

    def test_decays_recalculate_spectrum_without_sm_masses(self):
        point = self.model.updated(
            self.point,
            settings=dataclasses.replace(self.point.settings, calculate_sm_masses=False),
            decay_settings=fs.DecaySettings(calculate_decays=False))
        # spectrum without SM pole masses, with softsusy; observables
        with fs.using_loop_library("softsusy"):
            res = self.model.calculate(point)
            amu = res.amm(1)
            obs = res.observables()
        self.assertTrue(res.ok, res.problems)
        self.assertNotIn("Fu", res.pole_masses)                      # no SM pole masses
        chi = np.array(res.pole_masses["Chi"])
        yu = np.array(res.parameters["Yu"])

        # the decays (with Collier, set by the class) calculate the
        # spectrum again with SM masses, with a warning
        with self.assertWarnsRegex(RuntimeWarning, "calculated again"):
            dec = res.decays()
        self.assertEqual(dec.loop_library, fs.LoopLibrary.COLLIER)
        self.assertEqual(res.loop_library, fs.LoopLibrary.SOFTSUSY)
        self.assertGreater(res.pole_masses["Fu"][2], 170)
        # the same running parameters and BSM masses
        np.testing.assert_array_equal(np.array(res.parameters["Yu"]), yu)
        np.testing.assert_allclose(np.array(res.pole_masses["Chi"]), chi, rtol=1e-14)
        # the values and observables are kept (also in the SLHA output)
        self.assertEqual(res.amm(1), amu)
        self.assertIs(res.observables(), obs)
        low = res.blocks.block("FlexibleSUSYLowEnergy")
        ref = obs["amm_Fe_1"]
        self.assertAlmostEqual(low.get(21), ref, delta=1e-8 * abs(ref))
        # the loop-induced decays are there (Collier)
        final = {tuple(sorted(c.pdg)) for c in dec.by_pdg(25).channels}
        self.assertIn((22, 22), final)

        # the same decays as with SM masses from the start (spectrum with softsusy)
        with fs.using_loop_library("softsusy"):
            ref_res = self.model.calculate(self.model.updated(
                point, settings=dataclasses.replace(point.settings, calculate_sm_masses=True)))
        ref = ref_res.decays()
        for key in (("hh", 0), ("Ah", 1), ("Hpm", 1)):
            self.assertAlmostEqual(dec[key].width, ref[key].width, delta=1e-12 * ref[key].width)

    def test_decays_without_loop_library(self):
        # as run_MSSM.x since #937: without Collier or LoopTools only the
        # loop-induced decays are skipped (and HiggsTools and Lilith, which
        # need them)
        p = self.model.updated(self.point, decay_settings=fs.DecaySettings(calculate_decays=True))
        with fs.using_loop_library(fs.LoopLibrary.SOFTSUSY):
            r = self.model.calculate(p)
        self.assertTrue(r.ok, r.problems)
        self.assertIsNotNone(r._decays)
        self.assertEqual(r.loop_library, fs.LoopLibrary.SOFTSUSY)
        self.assertEqual(r.decays().loop_library, fs.LoopLibrary.SOFTSUSY)
        final = {tuple(sorted(c.pdg)) for c in r.decays().by_pdg(25).channels}
        self.assertIn((-5, 5), final)
        self.assertIn((-24, 24), final)
        self.assertFalse(final & {(21, 21), (22, 22), (22, 23)}, final)
        self.assertTrue(any("loop-induced" in w for w in r.decays().warnings))
        self.assertIn("loop-induced", r.slha)
        if self.model.backend.module.Session.has_higgstools():
            # the decays were calculated with softsusy, whatever the
            # current library is
            d = tempfile.mkdtemp()
            with self.assertRaisesRegex(fs.BackendError, "loop-induced"):
                r.higgstools(d, d)

    def test_spectrum_and_decays_with_other_libraries(self):
        # spectrum with softsusy, its decays later with Collier (they need
        # the SM pole masses, which the spectrum calculates only on request)
        p = self.model.updated(
            self.point, settings=dataclasses.replace(self.point.settings, calculate_sm_masses=True),
            decay_settings=fs.DecaySettings(calculate_decays=False))
        with fs.using_loop_library(fs.LoopLibrary.SOFTSUSY):
            r = self.model.calculate(p)
        self.assertEqual(r.loop_library, fs.LoopLibrary.SOFTSUSY)
        self.assertEqual(self.model.backend.module.Session.loop_library(), 0)
        dec = r.decays()       # the class sets Collier
        self.assertEqual(dec.loop_library, fs.LoopLibrary.COLLIER)
        self.assertEqual(self.model.backend.module.Session.loop_library(), 1)
        self.assertFalse(any("loop-induced" in w for w in dec.warnings))
        # the same as with Collier throughout, up to the spectrum's
        # dependence on the library
        ref = self.model.calculate(p).decays()
        for key in (("hh", 0), ("Ah", 1), ("Hpm", 1)):
            self.assertAlmostEqual(dec[key].width, ref[key].width, delta=1e-6 * ref[key].width)
        final = {tuple(sorted(c.pdg)) for c in dec.by_pdg(25).channels}
        self.assertIn((22, 22), final)
        self.assertIn((21, 21), final)
        # FlexibleSUSY[31] in the SLHA output: the library of the spectrum
        self.assertEqual(r.blocks.block("FlexibleSUSY").get(31), 0.0)

    def test_unconfigured_loop_library(self):
        if self.model.backend.module.Session.has_loop_library(3):
            self.skipTest("FlexibleSUSY was configured with fflite")
        with fs.using_loop_library(fs.LoopLibrary.FFLITE):
            with self.assertRaisesRegex(fs.BackendError, "without the loop library FFLITE"):
                self.model.calculate(self.point)
        self.assertEqual(self.model.backend.module.Session.loop_library(), 1)

    def test_release(self):
        res = self.model.calculate(self.point)
        res.release()
        with self.assertRaisesRegex(fs.BackendError, "released"):
            res.observables()


HB = os.environ.get("HIGGSBOUNDS_DATASET")
HS = os.environ.get("HIGGSSIGNALS_DATASET")
LILITH = os.environ.get("LILITH_DATABASE")


def point_125(model):
    """MSSM point with mh = 124.8 GeV (Lilith needs a Higgs between 123 and 128 GeV)."""
    import numpy as np
    p = model.default_point()
    ms = 3000
    m2 = ms**2 * np.eye(3)
    return model.updated(
        p, TanBeta=20, mHd2IN=ms**2, mHu2IN=ms**2, mq2Input=m2, mu2Input=m2, md2Input=m2,
        ml2Input=m2, me2Input=m2, Auij=np.zeros((3, 3)),
        MassBInput=1000, MassWBInput=1000, MassGInput=3000,
        settings=dataclasses.replace(p.settings, calculate_sm_masses=True),
        decay_settings=fs.DecaySettings(calculate_decays=True, call_higgstools=True,
                                        call_lilith=True))


@unittest.skipUnless(HB and HS and LILITH, "set HIGGSBOUNDS_DATASET, HIGGSSIGNALS_DATASET "
                     "and LILITH_DATABASE to test HiggsTools and Lilith")
@unittest.skipUnless(have_module(), "Python module of the MSSM not built for this interpreter")
class MSSMHiggsToolsLilithTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        fs.set_loop_library(fs.LoopLibrary.COLLIER)
        cls.addClassCleanup(fs.set_loop_library, None)
        paths = dict(higgsbounds_dataset=HB, higgssignals_dataset=HS, lilith_database=LILITH)
        cls.model = fs.Model("MSSM", root=ROOT, backend="compiled", **paths)
        cls.slha_model = fs.Model("MSSM", root=ROOT, backend="slha", **paths)
        if not cls.model.backend.module.Session.has_higgstools():
            raise unittest.SkipTest("FlexibleSUSY configured without HiggsTools")
        cls.point = point_125(cls.model)

    def test_same_as_slha_backend(self):
        # on demand: spectrum first, without decays or HiggsTools
        point = self.model.updated(self.point, decay_settings=fs.DecaySettings())
        res = self.model.calculate(point)
        ht = res.higgstools(HB, HS)
        ref = self.slha_model.calculate(self.point)
        ref_ht = ref.higgstools(HB, HS)
        self.assertAlmostEqual(ht.higgssignals.chi2, ref_ht.higgssignals.chi2, places=4)
        self.assertEqual(ht.higgssignals.ndof, ref_ht.higgssignals.ndof)
        self.assertEqual([b.pdg for b in ht.higgsbounds], [b.pdg for b in ref_ht.higgsbounds])
        self.assertAlmostEqual(ht.higgsbounds[0].obs_ratio, ref_ht.higgsbounds[0].obs_ratio,
                               places=6)
        ll = res.lilith()
        ref_ll = ref.lilith()
        self.assertIsNotNone(ll)
        self.assertEqual(ll.ndof, ref_ll.ndof)
        self.assertAlmostEqual(ll.chi2, ref_ll.chi2, places=4)

    def test_higgsbounds_and_higgssignals_separately(self):
        point = self.model.updated(self.point, decay_settings=fs.DecaySettings())
        res = self.model.calculate(point)
        hb = res.higgsbounds(HB)
        self.assertIs(res.higgsbounds(HB), hb)                 # cached
        self.assertTrue(hb)
        blocks = fs.slha.read(res.slha)
        self.assertIn("HIGGSBOUNDS", blocks)
        self.assertNotIn("HIGGSSIGNALS", blocks)
        hs = res.higgssignals(HS)
        self.assertIs(res.higgssignals(HS), hs)
        blocks = fs.slha.read(res.slha)                      # both blocks now
        self.assertIn("HIGGSBOUNDS", blocks)
        self.assertIn("HIGGSSIGNALS", blocks)
        # the same as both together, which reuses them
        ht = res.higgstools(HB, HS)
        self.assertIs(ht.higgsbounds, hb)
        self.assertIs(ht.higgssignals, hs)
        ref = self.model.calculate(point).higgstools(HB, HS)
        self.assertEqual(hb, ref.higgsbounds)
        self.assertEqual(hs, ref.higgssignals)
        # the datasets are required, also if Model() has them
        for call in (res.higgsbounds, res.higgssignals):
            with self.assertRaisesRegex(fs.InputError, "needs the path of its dataset"):
                call("")
        with self.assertRaises(TypeError):
            res.higgsbounds()
        # with the SLHA backend, from the output of run_MSSM.x
        ref = self.slha_model.calculate(self.point)
        self.assertEqual([b.pdg for b in ref.higgsbounds(HB)], [b.pdg for b in hb])
        self.assertAlmostEqual(ref.higgssignals(HS).chi2, hs.chi2, places=4)

    def test_slha_output_has_all_results(self):
        # calling Lilith after HiggsTools must keep the HiggsTools blocks
        res = self.model.calculate(self.model.updated(self.point, decay_settings=fs.DecaySettings()))
        res.higgstools(HB, HS)
        res.lilith()
        blocks = fs.slha.read(res._state.slha_output())
        for name in ("HIGGSSIGNALS", "HIGGSBOUNDS", "LILITH"):
            self.assertTrue(name in blocks, f"no block {name}")

    def test_lilith_leaves_the_interpreter_alone(self):
        import __main__
        flags = sys.getdlopenflags()
        names = set(vars(__main__))
        res = self.model.calculate(self.model.updated(self.point, decay_settings=fs.DecaySettings()))
        self.assertIsNotNone(res.lilith())
        self.assertEqual(sys.getdlopenflags(), flags)
        self.assertEqual(set(vars(__main__)), names)

    def test_lilith_without_higgs_near_125(self):
        res = self.model.calculate(dataclasses.replace(self.model.default_point(), settings=dataclasses.replace(
            self.model.default_point().settings, calculate_sm_masses=True)))
        self.assertIsNone(res.lilith())

    def test_bad_lilith_database(self):
        res = self.model.calculate(self.model.updated(self.point, decay_settings=fs.DecaySettings()))
        with self.assertRaisesRegex(fs.BackendError, "is not a file"):
            res.lilith("/nonexistent/latest.list")


if __name__ == "__main__":
    unittest.main()
