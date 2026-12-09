"""Unit tests for the ``cerebellar_models.MFM`` mean-field package.

Pure tests (no data / no SNN):
  - tuning helpers: find_knee, select_solution, N_OBJ, _objective_vector (incl. the
    rmse_intercepts objective and its intercept term);
  - master-equation integrators (first/second order): output shape, mossy clamping,
    and first-order relaxation to a constant transfer function.

Integration tests (skipped unless the fitted no-PLV analytical TFs are on disk):
  - AnalyticalTransferFunction load + set_gains round-trip + gain monotonicity;
  - MeanFieldSimulation response_curve monotonicity and set_gains effect;
  - TuningMFM per-connection gain_bounds_override and reg_lambda wiring.
"""

import os
import unittest

import numpy as np

from cerebellar_models.MFM.master_equation import (
    integrate_first_order,
    integrate_second_order,
)
from cerebellar_models.MFM.tuning_MFM import (
    DEFAULT_CI_VEC,
    DEFAULT_NETWORK_SIZES,
    MFM_POPS,
    N_OBJ,
    _objective_vector,
    find_knee,
    select_solution,
)

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TF_DIR = os.path.join(REPO_ROOT, "MFM_pipeline", "3_analytical_TFs", "output_analytical_TFs")
TARGETS = os.path.join(
    REPO_ROOT, "MFM_pipeline", "4_tuning_MFM", "output_MFM_tuning", "snn_targets_Z-.json"
)
HAVE_TFS = os.path.isdir(TF_DIR) and os.path.exists(
    os.path.join(TF_DIR, "analyticalTF_granule_cell.json")
)

T_MF = 3.5e-3
_N = dict(
    Ngrc=DEFAULT_NETWORK_SIZES["Ngrc"],
    Ngoc=DEFAULT_NETWORK_SIZES["Ngoc"],
    Nmossy=DEFAULT_NETWORK_SIZES["Nmossy"],
    Nmli=DEFAULT_NETWORK_SIZES["Nmli"],
    Npc=DEFAULT_NETWORK_SIZES["Npc"],
)


def _const_tf(value):
    """A transfer function returning a constant, accepting any call signature
    (first order: TF(fe, fi, w); TFgoc: TF(fm, fgrc, fgoc, w); etc.)."""
    return lambda *args: float(value)


class TestTuningHelpers(unittest.TestCase):
    def test_find_knee_picks_corner(self):
        F = np.array([[0.0, 10.0], [1.0, 1.0], [10.0, 0.0]])  # L-shaped front
        self.assertEqual(find_knee(F), 1)

    def test_select_solution_two_obj_is_knee(self):
        F = np.array([[0.0, 10.0], [1.0, 1.0], [10.0, 0.0]])
        self.assertEqual(select_solution(F), find_knee(F))

    def test_select_solution_many_obj_prefers_ideal(self):
        # 8-objective front: the point nearest the (0,...,0) ideal must be selected
        F = np.array([[0.0] * 8, [1.0] * 8, [0.5] * 8])
        self.assertEqual(select_solution(F), 0)

    def test_n_obj_table(self):
        self.assertEqual(N_OBJ["rmse_intercepts"], 8)
        self.assertEqual(N_OBJ["slopes_intercepts"], 8)
        self.assertEqual(N_OBJ["slopes"], 4)
        self.assertEqual(N_OBJ["curve_slope"], 2)

    def _make_targets_and_curves(self):
        slope_interc = {
            "GrC": (0.5, 5.0),
            "GoC": (0.6, 10.0),
            "MLI": (1.2, 20.0),
            "PC": (2.0, 100.0),
        }
        eval_drives = np.array([10.0, 20.0, 30.0, 40.0])
        mf = np.linspace(4, 80, 20)
        targets = {}
        for p, (sl, ic) in slope_interc.items():
            fr = sl * mf + ic
            targets[p] = {
                "mf": mf.tolist(),
                "fr_mean": fr.tolist(),
                "fr_std": (0 * fr + 1.0).tolist(),
                "slope": sl,
                "intercept": ic,
            }
        curves = {p: slope_interc[p][0] * eval_drives + slope_interc[p][1] for p in MFM_POPS}
        return targets, curves, eval_drives, slope_interc

    def test_rmse_intercepts_zero_on_perfect_match(self):
        targets, curves, eval_drives, _ = self._make_targets_and_curves()
        F = _objective_vector(curves, targets, eval_drives, MFM_POPS, "rmse_intercepts")
        self.assertEqual(len(F), 8)
        self.assertTrue(all(f < 1e-9 for f in F), f"expected ~0, got {F}")

    def test_rmse_intercepts_penalises_only_the_wrong_pop(self):
        targets, curves, eval_drives, _ = self._make_targets_and_curves()
        F0 = _objective_vector(curves, targets, eval_drives, MFM_POPS, "rmse_intercepts")
        bad = dict(curves)
        bad["PC"] = curves["PC"] + 20.0  # shift PC up -> rmse & intercept err for PC only
        F1 = _objective_vector(bad, targets, eval_drives, MFM_POPS, "rmse_intercepts")
        pc = MFM_POPS.index("PC")  # rmse PC at index pc, intercept PC at index 4+pc
        self.assertGreater(F1[pc], F0[pc])
        self.assertGreater(F1[4 + pc], F0[4 + pc])
        for other in (0, 1, 2):  # GrC/GoC/MLI untouched
            self.assertAlmostEqual(F1[other], F0[other], places=9)
            self.assertAlmostEqual(F1[4 + other], F0[4 + other], places=9)

    def test_slopes_intercepts_shape(self):
        targets, curves, eval_drives, _ = self._make_targets_and_curves()
        F = _objective_vector(curves, targets, eval_drives, MFM_POPS, "slopes_intercepts")
        self.assertEqual(len(F), 8)
        self.assertTrue(all(f < 1e-9 for f in F))  # perfect linear match -> slope & intercept ~0


class TestMasterEquationIntegrators(unittest.TestCase):
    def setUp(self):
        self.t = np.arange(0.0, 0.1, 1e-4)
        self.fmossy = np.full(len(self.t), 25.0)
        self.tfs = [_const_tf(10.0)] * 4

    def test_first_order_shape_and_mossy_clamp(self):
        X = integrate_first_order(
            *self.tfs, list(DEFAULT_CI_VEC), self.t, 0.0, self.fmossy, T=T_MF, **_N
        )
        self.assertEqual(X.shape, (len(self.t), 20))
        self.assertTrue(np.allclose(X[:, 8], 25.0))  # mossy mean clamped to the drive

    def test_first_order_relaxes_to_constant_tf(self):
        X = integrate_first_order(
            *self.tfs, list(DEFAULT_CI_VEC), self.t, 0.0, self.fmossy, T=T_MF, **_N
        )
        for idx in (0, 1, 9, 10):  # GrC, GoC, MLI, PC rate states
            self.assertAlmostEqual(X[-1, idx], 10.0, delta=0.5)

    def test_second_order_shape_clamp_and_finite(self):
        X = integrate_second_order(
            *self.tfs, list(DEFAULT_CI_VEC), self.t, 0.0, self.fmossy, T=T_MF, **_N
        )
        self.assertEqual(X.shape, (len(self.t), 20))
        self.assertTrue(np.allclose(X[:, 8], 25.0))
        self.assertTrue(np.all(np.isfinite(X[-1])))

    def test_second_order_rk4_matches_euler_fixed_point(self):
        # the opt-in RK4 stepper keeps shape/clamp/finite and relaxes to the same constant-TF
        # fixed point as the default Euler (TVB-aligned) scheme
        Xe = integrate_second_order(
            *self.tfs, list(DEFAULT_CI_VEC), self.t, 0.0, self.fmossy, T=T_MF, method="euler", **_N
        )
        Xr = integrate_second_order(
            *self.tfs, list(DEFAULT_CI_VEC), self.t, 0.0, self.fmossy, T=T_MF, method="rk4", **_N
        )
        self.assertEqual(Xr.shape, (len(self.t), 20))
        self.assertTrue(np.allclose(Xr[:, 8], 25.0))
        self.assertTrue(np.all(np.isfinite(Xr[-1])))
        for idx in (0, 1, 9, 10):  # GrC, GoC, MLI, PC settled rates agree
            self.assertAlmostEqual(Xr[-1, idx], 10.0, delta=0.5)
            self.assertAlmostEqual(Xr[-1, idx], Xe[-1, idx], delta=0.5)


class TestColors(unittest.TestCase):
    """The shared colour source and the simulate_mfm plotting map agree, and mossy is fuchsia."""

    def test_mossy_is_fuchsia(self):
        from cerebellar_models.MFM.simulate_mfm import _PLOT_COLOR
        from cerebellar_models.MFM.utils import CELL_COLORS

        self.assertEqual(_PLOT_COLOR["mossy"], "fuchsia")
        self.assertEqual(CELL_COLORS["mossy"], (1.0, 0.0, 1.0))

    def test_pop_colors_follow_microzone(self):
        from cerebellar_models.MFM.utils import CELL_COLORS, pop_colors

        self.assertEqual(pop_colors("Z+")["PC"], CELL_COLORS["purkinje_cell_Z+"])  # orange
        self.assertEqual(pop_colors("Z-")["PC"], CELL_COLORS["purkinje_cell_Z-"])  # green


class TestMeanFieldStd(unittest.TestCase):
    """Order-1 std() is the finite-size shot-noise of the master-equation source term."""

    def _sim(self):
        from cerebellar_models.MFM.simulate_mfm import MeanFieldSimulation

        tfs = {k: _const_tf(10.0) for k in ("GrC", "GoC", "MLI", "PC")}
        s = MeanFieldSimulation(
            tfs, DEFAULT_NETWORK_SIZES, list(DEFAULT_CI_VEC), order=1, sim_len=0.1, dt=1e-4
        )
        s.simulate(mossy_input=np.full(len(s._time()), 25.0))
        return s

    def test_variances_match_shot_noise_formula(self):
        from cerebellar_models.MFM.simulate_mfm import STATE_INDEX

        s = self._sim()
        var, std = s.variances(), s.std()
        for lbl, N in (("GrC", "Ngrc"), ("PC", "Npc")):
            nu = s.X[:, STATE_INDEX[lbl]]
            expected = np.clip(nu * (1.0 / s.T - nu) / DEFAULT_NETWORK_SIZES[N], 0.0, None)
            np.testing.assert_allclose(var[lbl], expected)
            np.testing.assert_allclose(std[lbl], np.sqrt(expected))

    def test_smaller_population_has_wider_band(self):
        s = self._sim()
        std = s.std()
        # same settled rate, so the band scales with 1/sqrt(N): PC (N=68) > GrC (N=30420)
        self.assertGreater(std["PC"][-1], std["GrC"][-1])


@unittest.skipUnless(HAVE_TFS, "fitted no-PLV analytical TFs not found on disk")
class TestAnalyticalTF(unittest.TestCase):
    def setUp(self):
        from cerebellar_models.MFM.analytical_tf import AnalyticalTransferFunction

        self.an = AnalyticalTransferFunction.load("granule_cell", TF_DIR)  # tags [mf, GoC]

    def test_set_gains_round_trip(self):
        self.an.set_gains({"mf": 2.0, "GoC": 0.5})
        g = self.an.gains() if callable(self.an.gains) else self.an.gains
        self.assertAlmostEqual(g["mf"], 2.0)
        self.assertAlmostEqual(g["GoC"], 0.5)

    def test_excitatory_gain_increases_output(self):
        mf, goc = 40.0, 20.0
        self.an.set_gains({"mf": 1.0, "GoC": 1.0})
        base = float(self.an.evaluate(mf, goc))
        self.an.set_gains({"mf": 2.0, "GoC": 1.0})
        boosted = float(self.an.evaluate(mf, goc))
        self.assertGreater(boosted, base)  # more excitatory conductance -> higher rate
        self.assertGreaterEqual(base, 0.0)


@unittest.skipUnless(HAVE_TFS, "fitted no-PLV analytical TFs not found on disk")
class TestMeanFieldSimulation(unittest.TestCase):
    def _sim(self):
        from cerebellar_models.MFM.simulate_mfm import MeanFieldSimulation
        from cerebellar_models.MFM.tuning_MFM import DEFAULT_CI_VEC as CI
        from cerebellar_models.MFM.tuning_MFM import default_cell_names

        s = MeanFieldSimulation.from_analytical_tfs(
            default_cell_names("Z-"),
            DEFAULT_NETWORK_SIZES,
            CI,
            tf_dir=TF_DIR,
            order=1,
            sim_len=0.5,
            dt=1e-4,
            seed=0,
        )
        for tf in s.tfs.values():
            tf.use_plv = False
        return s

    def test_response_curve_grc_increases_with_drive(self):
        s = self._sim()
        c = s.response_curve(np.array([8.0, 40.0, 80.0]))
        grc = np.asarray(c["GrC"])
        self.assertEqual(len(grc), 3)
        self.assertTrue(np.all(np.isfinite(grc)))
        self.assertTrue(grc[0] < grc[-1])  # GrC firing grows with mossy drive

    def test_connection_gain_keys_order(self):
        s = self._sim()
        keys = s.connection_gain_keys()
        self.assertIn("mf_to_GrC", keys)
        self.assertIn("GrC_to_GoC", keys)
        self.assertIn("MLI_to_PC", keys)
        self.assertEqual(len(keys), len(set(keys)))  # unique


@unittest.skipUnless(HAVE_TFS and os.path.exists(TARGETS), "TFs or SNN targets not found on disk")
class TestTuningMFMWiring(unittest.TestCase):
    def test_gain_bounds_override_and_reg_lambda(self):
        import shutil
        import tempfile

        from cerebellar_models.MFM.tuning_MFM import TuningMFM

        tmp = tempfile.mkdtemp(prefix="mfm_tuning_test_")
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        t = TuningMFM(
            TARGETS,
            tf_dir=TF_DIR,
            microzone="Z-",
            mode="gains",
            objective="rmse_intercepts",
            use_plv=False,
            eval_drives=(8, 40, 80),
            gain_bounds=(0.2, 3.0),
            gain_bounds_override={"GrC_to_GoC": (0.2, 1.35)},
            reg_lambda=0.02,
            order=1,
            sim_len=0.5,
            n_cpu=1,
            output_dir=tmp,
        )
        j = t.var_keys.index("GrC_to_GoC")
        self.assertAlmostEqual(float(t.xu[j]), 1.35)  # per-connection cap applied
        self.assertAlmostEqual(float(t.xl[j]), 0.2)
        other = t.var_keys.index("mf_to_GrC")
        self.assertAlmostEqual(float(t.xu[other]), 3.0)  # others keep the global bound
        self.assertEqual(t.reg_lambda, 0.02)


if __name__ == "__main__":
    unittest.main()
