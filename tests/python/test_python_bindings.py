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

    def test_preprocessing_api(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            delete_file = tmp_path / "delete.txt"
            delete_file.write_text("55264.371234567891\n")
            with phametron.load_session(
                str(DATA / "simple.par"), str(DATA / "simple.tim")
            ) as session:
                session.delete_from_file(str(delete_file))
                session.compute_residuals()
                self.assertEqual(session.residuals().deleted, [True, False, True])

            with phametron.load_session(
                str(DATA / "simple.par"), str(DATA / "simple.tim")
            ) as session:
                session.compute_residuals()
                before = session.residuals().sat_mjd
                session.simulate(1.0)
                session.compute_residuals()
                after = session.residuals().sat_mjd
                expected = before[0] + math.sin(0.003 * before[0]) / 86400.0
                self.assertAlmostEqual(after[0], expected, places=12)

            flagged_tim = tmp_path / "flagged.tim"
            flagged_tim.write_text(
                "FORMAT 1\n"
                "a 1400 55264.371234567891 13.48 @ -f L-wide\n"
                "b 1400 55266.427386503121 12.11 @ -f S-wide\n"
            )
            with phametron.load_session(
                str(DATA / "simple.par"), str(flagged_tim)
            ) as session:
                session.filter("-f", "L-wide")
                session.compute_residuals()
                self.assertEqual(session.residuals().deleted, [True, False])

            with phametron.load_session(
                str(DATA / "simple.par"), str(flagged_tim)
            ) as session:
                session.pass_toas("-f S-wide")
                session.compute_residuals()
                self.assertEqual(session.residuals().deleted, [True, False])

            modify_file = tmp_path / "modify.txt"
            modify_file.write_text("-f L-wide 55264 55265 L2-wide\n")
            with phametron.load_session(
                str(DATA / "simple.par"), str(flagged_tim)
            ) as session:
                session.modify_file(str(modify_file))
                out_tim = tmp_path / "modified.tim"
                session.write_tim(str(out_tim))
                text = out_tim.read_text()
                self.assertIn("-f L2-wide", text)
                self.assertIn("-f S-wide", text)

            with phametron.load_session(
                str(DATA / "simple.par"), str(DATA / "simple.tim")
            ) as session:
                session.set_start_last(1.0)
                start = session.parameter("START")
                self.assertTrue(start.is_set)
                self.assertEqual(start.fit_flag, 1)
                self.assertAlmostEqual(start.value, 55267.1 - 1.0, places=9)
                old_epoch = session.parameter("PEPOCH").value
                session.set_epoch("center")
                self.assertNotAlmostEqual(
                    session.parameter("PEPOCH").value, old_epoch, places=6
                )
                session.compute_residuals()
                self.assertEqual(len(session.residuals().sat_mjd), 3)

            with phametron.load_session(
                str(DATA / "golden" / "g6_tim" / "jump.par"),
                str(DATA / "golden" / "g6_tim" / "jump.tim"),
            ) as session:
                before_par = tmp_path / "before.par"
                session.write_par(str(before_par))
                self.assertIn("JUMP", before_par.read_text())
                session.clear_jumps()
                after_par = tmp_path / "after.par"
                session.write_par(str(after_par))
                self.assertNotIn("JUMP", after_par.read_text())

    def test_plugin_invocation_and_listing(self) -> None:
        plugins = phametron.list_plugins()
        names = {plugin["name"]: plugin for plugin in plugins}
        for expected in (
            "general2",
            "exportres",
            "matrix",
            "flagOutliers",
            "autoDM",
            "averageData",
            "angle",
            "fixData",
            "plotMany",
            "plk",
            "quickplot",
            "splk",
            "grTemplate",
            "residual_stats",
        ):
            self.assertIn(expected, names)
            self.assertTrue(names[expected]["builtin"])

        with tempfile.TemporaryDirectory() as tmp:
            with phametron.load_session(
                str(DATA / "simple.par"), str(DATA / "simple.tim")
            ) as session:
                session.compute_residuals()
                session.run_plugin(
                    "general2",
                    ["-s", "{SAT} {post}\\n", "-outfile", "g2.txt"],
                    output_dir=tmp,
                )
                lines = (Path(tmp) / "g2.txt").read_text().splitlines()
                self.assertEqual(len(lines), 2)
                self.assertAlmostEqual(
                    float(lines[0].split()[0]), 55264.371234567891, places=8
                )

                session.run_plugin(
                    "exportres", output_dir=tmp
                )
                self.assertIn("arch0", (Path(tmp) / "out.res").read_text())

                session.run_plugin(
                    "residual_stats", output_dir=tmp
                )
                stats = (Path(tmp) / "residual_stats.json").read_text()
                self.assertIn('"pulsar": "J0000+0000"', stats)
                self.assertIn('"n_used": 2', stats)

    def test_plugin_capture_and_dirs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            with phametron.load_session(
                str(DATA / "simple.par"), str(DATA / "simple.tim")
            ) as session:
                session.set_parameter("F1", fit=False)
                session.compute_residuals()
                session.fit()
                captured = session.run_plugin_capture(
                    "matrix", plugin_dirs=[tmp]
                )
                self.assertIn("Param", captured)
                self.assertIn("YOFF", captured)
                self.assertIn("F0", captured)
                self.assertIn("1.00000000", captured)

                text = session.run_plugin_capture(
                    "general2",
                    ["-s", "{sat} {post}\\n"],
                    plugin_dirs=[],
                )
                self.assertEqual(len(text.splitlines()), 2)

                # averageData full port through Python (same stride engine).
                Path(tmp, "minimal.par").write_text(
                    (DATA / "simple.par").read_text()
                )
                Path(tmp, "minimal.tim").write_text(
                    (DATA / "simple.tim").read_text()
                )
                Path(tmp, "stride.txt").write_text(
                    f"55264.0 55268.0 {Path(tmp, 'minimal.par')} "
                    f"{Path(tmp, 'minimal.tim')}\n"
                )
                session.run_plugin(
                    "averageData",
                    ["-t", str(Path(tmp, "stride.txt"))],
                    output_dir=tmp,
                )
                self.assertTrue(Path(tmp, "avpts.tim").exists())
                self.assertTrue(Path(tmp, "short.tim").exists())

    def test_global_session_fit(self) -> None:
        fixture = DATA / "golden" / "g7_global"
        with phametron.load_global_session(
            [
                (str(fixture / "psr_a.par"), str(fixture / "psr_a.tim")),
                (str(fixture / "psr_b.par"), str(fixture / "psr_b.tim")),
            ],
            str(fixture / "global.par"),
        ) as session:
            self.assertEqual(session.num_pulsars(), 2)
            self.assertEqual(session.pulsar_name(0), "J1000+0000")
            self.assertEqual(session.pulsar_name(1), "J2000+0000")
            session.compute_residuals()
            result = session.fit()
            self.assertEqual(result.nparams, 5)
            self.assertEqual(result.labels[0], "F0")
            self.assertTrue(result.is_global[0])
            self.assertFalse(result.is_global[1])
            self.assertIsNotNone(result.covariance)
            self.assertEqual(len(result.covariance), result.nparams)
            f0_0 = session.parameter(0, "F0")
            f0_1 = session.parameter(1, "F0")
            self.assertAlmostEqual(f0_0.value, 205.93089425241992, places=9)
            self.assertAlmostEqual(f0_1.value, f0_0.value, places=12)
            self.assertAlmostEqual(f0_0.uncertainty, 4.40588785e-07, places=12)
            f1_a = session.parameter(0, "F1")
            f1_b = session.parameter(1, "F1")
            self.assertAlmostEqual(f1_a.value, -6.961239830389276e-13, places=24)
            self.assertAlmostEqual(f1_b.value, -6.969012576673458e-13, places=24)
            self.assertIn("F0", session.parameters(0))
            residuals = session.residuals(0)
            self.assertEqual(len(residuals.sat_mjd), 12)
            self.assertEqual(residuals.sites[0], "@")
            with tempfile.TemporaryDirectory() as tmp:
                out_par = Path(tmp) / "out.par"
                session.write_par(0, str(out_par))
                self.assertIn("F0", out_par.read_text())

    def test_gls_fit_and_set_dm_file_and_side_output_dir(self) -> None:
        fixture = DATA / "golden" / "g6_noise"
        with phametron.load_session(
            str(fixture / "gls.par"), str(fixture / "gls.tim")
        ) as session:
            session.compute_residuals()
            result = session.fit_gls(str(fixture / "covar.dat"))
            self.assertEqual(result.nparams, 3)
            self.assertIsNotNone(result.covariance)
            self.assertAlmostEqual(
                session.parameter("F0").value, 205.93089378956414, places=10
            )
            self.assertAlmostEqual(
                session.parameter("F1").value, -1.199989761830844e-14, places=28
            )

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            with phametron.load_session(
                str(DATA / "simple.par"), str(DATA / "simple.tim")
            ) as session:
                dm_file = tmp_path / "dm.txt"
                dm_file.write_text(
                    "55263 10\n55264 15\n55265 16\n55266 17\n"
                )
                session.set_dm_file(str(dm_file))
                out_tim = tmp_path / "dm.tim"
                session.write_tim(str(out_tim))
                text = out_tim.read_text()
                self.assertIn("-dm 15", text)
                self.assertIn("-dm 17", text)
                self.assertNotIn("-dm 10", text)

            with phametron.load_session(
                str(DATA / "simple.par"), str(DATA / "simple.tim")
            ) as session:
                session.set_dm_file(
                    str(tmp_path / "dm.txt"), trim_only=True
                )
                out_tim = tmp_path / "trim.tim"
                session.write_tim(str(out_tim))
                self.assertNotIn("-dm", out_tim.read_text())

            with phametron.load_session(
                str(DATA / "golden" / "g6_ifunc" / "ifunc.par"),
                str(DATA / "golden" / "g6_ifunc" / "ifunc.tim"),
            ) as session:
                session.compute_residuals()
                side_dir = tmp_path / "side"
                side_dir.mkdir()
                session.write_side_outputs(str(side_dir))
                self.assertTrue((side_dir / "ifunc.dat").exists())

    def test_write_polyco_and_predictor(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fixture = DATA / "golden" / "g8_polyco"
            with phametron.load_session(
                str(fixture / "minimal.par"), str(fixture / "minimal.tim")
            ) as session:
                prefix = str(Path(tmp) / "py_")
                session.write_polyco(
                    "55264.6 55265.6 60 12 12 @ 1400",
                    file_prefix=prefix,
                    output_dir=tmp,
                )
                self.assertTrue(Path(prefix + "polyco_new.dat").exists())
                self.assertTrue(Path(prefix + "newpolyco.dat").exists())
                text = Path(prefix + "polyco_new.dat").read_text()
                self.assertIn("0000+0000", text)

            fixture = DATA / "golden" / "g8_pred"
            with phametron.load_session(
                str(fixture / "minimal.par"), str(fixture / "minimal.tim")
            ) as session:
                session.write_predictor(
                    "@ 55264.0 55266.0 400.0 800.0 12 10 86400",
                    output_dir=tmp,
                )
                pred = Path(tmp) / "t2pred.dat"
                self.assertTrue(pred.exists())
                self.assertIn("ChebyModelSet", pred.read_text())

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
