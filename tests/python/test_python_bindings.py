"""Runtime tests for the Phametron Python bindings (CTest python_bindings)."""

from __future__ import annotations

import math
import os
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
os.environ.setdefault("PHAMETRON", str(ROOT / "config"))

import phametron


DATA = ROOT / "tests" / "data"


class PythonBindingTests(unittest.TestCase):
    def test_version(self) -> None:
        self.assertTrue(phametron.version())

    def test_load_residuals_and_toas(self) -> None:
        with phametron.load_session(
            str(DATA / "simple.par"), str(DATA / "simple.tim")
        ) as session:
            self.assertEqual(session.pulsar_name(), "J0000+0000")
            session.compute_residuals()
            result = session.residuals()
            self.assertEqual(len(result.sat_mjd), 3)
            self.assertEqual(len(result.residual_seconds), 3)
            self.assertEqual(result.sites, ["@", "@", "@"])
            self.assertEqual(len(result.error_seconds), 3)
            self.assertAlmostEqual(result.error_seconds[0], 13.48e-6, places=12)
            self.assertTrue(all(math.isfinite(v) for v in result.residual_seconds))
            self.assertTrue(math.isfinite(result.mean_us))
            self.assertGreaterEqual(result.rms_us, 0.0)

    def test_parameters(self) -> None:
        with phametron.load_session(str(DATA / "simple.par")) as session:
            params = session.parameters()
            self.assertIn("F0", params)
            self.assertIn("F1", params)
            f0 = params["F0"]
            self.assertAlmostEqual(f0.value, 205.9308937297593, places=10)
            self.assertEqual(f0.fit_flag, 1)
            self.assertTrue(f0.is_fitted)

            session.set_parameter("F1", value=-4.5e-16, fit=True)
            f1 = session.parameter("F1")
            self.assertAlmostEqual(f1.value, -4.5e-16, places=27)
            self.assertEqual(f1.fit_flag, 1)
            self.assertTrue(f1.is_fitted)

            session.set_parameter("F1", fit=False)
            self.assertEqual(session.parameter("F1").fit_flag, 0)

            session.clear_fit_flags()
            self.assertEqual(session.parameter("F0").fit_flag, 0)
            self.assertFalse(session.parameter("F0").is_fitted)

    def test_design_matrix_and_fit(self) -> None:
        with phametron.load_session(
            str(DATA / "simple.par"), str(DATA / "simple.tim")
        ) as session:
            # simple.tim has two live TOAs; drop the F1 fit so ZERO+F0 is
            # exactly determined (the fixture par fits both F0 and F1).
            session.set_parameter("F1", fit=False)
            design = session.build_design_matrix()
            self.assertGreaterEqual(design.rows, design.data_rows)
            self.assertEqual(len(design.labels), len(design.columns))
            self.assertIn("param_ZERO", design.labels)
            self.assertIn("param_f", design.labels)
            self.assertEqual(len(design.residuals), design.rows)
            self.assertEqual(len(design.errors), design.rows)
            for column in design.columns:
                self.assertEqual(len(column), design.rows)

            result = session.fit(method="qr", rescale=True)
            self.assertEqual(result.nparams, len(result.updates))
            self.assertEqual(result.nparams, 2)
            self.assertTrue(math.isfinite(result.chi_squared))
            self.assertIsNotNone(result.covariance)
            self.assertEqual(len(result.covariance), result.nparams)
            # Applying the fit refreshes residuals at the updated parameters.
            postfit = session.residuals()
            self.assertEqual(len(postfit.residual_seconds), 3)
            self.assertTrue(all(math.isfinite(v) for v in postfit.residual_seconds))
            self.assertNotEqual(session.parameter("F0").value, 205.9308937297593)
            self.assertGreater(session.parameter("F0").uncertainty, 0.0)

            with tempfile.TemporaryDirectory() as tmp:
                tmp_path = Path(tmp)
                out_par = tmp_path / "out.par"
                out_res = tmp_path / "residuals.dat"
                out_resid = tmp_path / "resid.txt"
                out_tim = tmp_path / "out.tim"
                session.write_par(str(out_par))
                session.write_residuals(str(out_res), classic=True)
                session.write_residuals(str(out_resid), classic=False)
                session.write_tim(str(out_tim))
                self.assertIn("F0", out_par.read_text())
                self.assertEqual(len(out_res.read_text().splitlines()), 3)
                self.assertGreaterEqual(len(out_resid.read_text().splitlines()), 1)
                self.assertIn("FORMAT 1", out_tim.read_text())

    def test_side_outputs_and_deleted_toa(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            old_cwd = os.getcwd()
            os.chdir(tmp)
            try:
                with phametron.load_session(
                    str(DATA / "golden" / "g6_ifunc" / "ifunc.par"),
                    str(DATA / "golden" / "g6_ifunc" / "ifunc.tim"),
                ) as session:
                    session.set_toa_deleted(0, True)
                    session.compute_residuals()
                    self.assertTrue(session.residuals().deleted[0])
                    session.set_toa_deleted(0, False)
                    session.compute_residuals()
                    self.assertFalse(session.residuals().deleted[0])
                    session.write_side_outputs()
                    ifunc = Path("ifunc.dat")
                    self.assertTrue(ifunc.exists())
                    lines = ifunc.read_text().splitlines()
                    self.assertEqual(len(lines), 5)
                    self.assertTrue(lines[0].endswith("1.000"))
            finally:
                os.chdir(old_cwd)

    def test_errors_and_context_manager(self) -> None:
        session = phametron.Session()
        with self.assertRaises(phametron.PhametronError):
            session.load_tim(str(DATA / "simple.tim"))
        session.load_par(str(DATA / "simple.par"))
        with self.assertRaises(phametron.PhametronError):
            session.parameter("NO_SUCH_PARAMETER")
        with self.assertRaises(phametron.PhametronError):
            session.set_parameter("NO_SUCH_PARAMETER", value=1.0)
        session.close()
        session.close()
        with self.assertRaises(phametron.PhametronError):
            session.pulsar_name()


if __name__ == "__main__":
    unittest.main(verbosity=2)
