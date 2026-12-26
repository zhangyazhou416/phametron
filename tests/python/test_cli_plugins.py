"""CLI tests for the ported TEMPO2 output plugins (general2, exportres)."""

from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PHAM = Path(sys.argv[1]).resolve()
del sys.argv[1]
GOLDEN = ROOT / "tests" / "data" / "golden"
ENV = dict(os.environ)
ENV.setdefault("PHAMETRON", str(ROOT / "config"))

GENERAL2_MINIMAL_TEMPLATE = (
    "{sat}|{bat}|{post}|{pre}|{err}|{freq}|{file}|"
    "{pulseN0}|{pulseN}|{npulse}|{x}\\n"
)
GENERAL2_CLOCKS_TEMPLATE = (
    "{sat}|{bat}|{post}|{clock0}|{clock2}|{clock4}|{clkchain}|"
    "{clk_corrA}|{tt2tb}|{ut1}|{earth_ssb1}|{sun_earth1}|{shapiro}|"
    "{roemer}|{freqSSB}|{solarangle}|{solar-theta}|{x}\\n"
)
GENERAL2_NOISE_TEMPLATE = (
    "{posttn}|{tnrn}|{tnrnerr}|{tnchrom}|{tnchromerr}|{tndm}|{tndmerr}|"
    "{tnswgp}|{tnswgperr}|{tnwhite}|{tnwhiteerr}\\n"
)


def run_pham(
    *args: str, cwd: Path | None = None, input_text: str | None = None
) -> subprocess.CompletedProcess:
    return subprocess.run(
        [str(PHAM), *args],
        cwd=str(cwd) if cwd is not None else None,
        env=ENV,
        text=True,
        capture_output=True,
        input=input_text,
    )


def read_lines(path: Path) -> list[str]:
    return path.read_text().splitlines()


def assert_fields_close(
    case: unittest.TestCase,
    actual_lines: list[str],
    expected_lines: list[str],
    sep: str | None = None,
) -> None:
    """Compare records field by field: numbers with tolerance, text exact."""
    case.assertEqual(len(actual_lines), len(expected_lines))
    for line_index, (actual, expected) in enumerate(zip(actual_lines, expected_lines)):
        actual_fields = actual.split(sep) if sep is not None else actual.split()
        expected_fields = expected.split(sep) if sep is not None else expected.split()
        case.assertEqual(
            len(actual_fields),
            len(expected_fields),
            f"line {line_index}: {actual!r} vs {expected!r}",
        )
        for field_index, (a, b) in enumerate(zip(actual_fields, expected_fields)):
            try:
                fa = float(a)
                fb = float(b)
            except ValueError:
                case.assertEqual(
                    a, b, f"line {line_index} field {field_index}"
                )
                continue
            if math.isnan(fa) and math.isnan(fb):
                continue
            case.assertTrue(
                math.isclose(fa, fb, rel_tol=1e-8, abs_tol=1e-12),
                f"line {line_index} field {field_index}: {a!r} vs {b!r}",
            )


def assert_average_data_close(
    case: unittest.TestCase,
    actual_lines: list[str],
    expected_lines: list[str],
) -> None:
    """Compare avpts.tim records: SAT tolerates ~millisecond refit drift."""
    case.assertEqual(len(actual_lines), len(expected_lines))
    case.assertEqual(actual_lines[0], expected_lines[0])
    for line_index, (actual, expected) in enumerate(
        zip(actual_lines[1:], expected_lines[1:]), start=1
    ):
        a = actual.split()
        e = expected.split()
        case.assertEqual(len(a), len(e), f"line {line_index}: {actual!r}")
        case.assertEqual(a[0], e[0])
        for index in (1, 3):
            case.assertTrue(
                math.isclose(float(a[index]), float(e[index]), rel_tol=1e-5, abs_tol=1e-12),
                f"line {line_index} field {index}: {a[index]} vs {e[index]}",
            )
        case.assertLessEqual(
            abs(float(a[2]) - float(e[2])),
            1e-9,
            f"line {line_index} SAT: {a[2]} vs {e[2]}",
        )
        case.assertEqual(a[4:], e[4:], f"line {line_index}")


class CliPluginTests(unittest.TestCase):
    def test_general2_minimal_matches_reference(self) -> None:
        fixture = GOLDEN / "g1_spin"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            result = run_pham(
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "-output",
                "general2",
                "-s",
                GENERAL2_MINIMAL_TEMPLATE,
                "-outfile",
                "out.txt",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            assert_fields_close(
                self,
                read_lines(tmp_path / "out.txt"),
                read_lines(GOLDEN / "g6_plugins" / "ref_general2_minimal.txt"),
                sep="|",
            )

    def test_general2_clocks_matches_reference(self) -> None:
        fixture = GOLDEN / "g3_clocks"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            result = run_pham(
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "-output",
                "general2",
                "-s",
                GENERAL2_CLOCKS_TEMPLATE,
                "-outfile",
                "out.txt",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            assert_fields_close(
                self,
                read_lines(tmp_path / "out.txt"),
                read_lines(GOLDEN / "g6_plugins" / "ref_general2_clocks.txt"),
                sep="|",
            )

    def test_general2_noise_tokens_match_reference(self) -> None:
        fixture = GOLDEN / "g6_tnfam"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            result = run_pham(
                "-f",
                str(fixture / "chrom.par"),
                str(fixture / "coe.tim"),
                "-output",
                "general2",
                "-s",
                GENERAL2_NOISE_TEMPLATE,
                "-outfile",
                "out.txt",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            # Values near 1e-22 live below the relative tolerance; only the
            # residuals and error columns are meaningful here.
            assert_fields_close(
                self,
                read_lines(tmp_path / "out.txt"),
                read_lines(GOLDEN / "g6_plugins" / "ref_general2_noise.txt"),
                sep="|",
            )

    def test_exportres_matches_reference(self) -> None:
        fixture = GOLDEN / "g1_spin"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            result = run_pham(
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "--plugin",
                "exportres",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            assert_fields_close(
                self,
                read_lines(tmp_path / "out.res"),
                read_lines(GOLDEN / "g6_plugins" / "ref_exportres_minimal.res"),
            )

    def test_general2_template_commands_and_generic_args(self) -> None:
        fixture = GOLDEN / "g1_spin"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            template = tmp_path / "template.txt"
            template.write_text("{FORMAT%.6Lg}{sat}\\t{TAB 24}{post}\\n")
            result = run_pham(
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "--plugin",
                "general2",
                "-file",
                str(template),
                "-outfile",
                "out.txt",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            lines = read_lines(tmp_path / "out.txt")
            self.assertEqual(len(lines), 8)
            # FORMAT applies (no leading space when written as {FORMAT...});
            # the tab and TAB padding advance the printed column position.
            self.assertTrue(lines[0].startswith("55264.4\t"))
            self.assertGreaterEqual(len(lines[0].split("\t")[1]), 24 - 7)

            result = run_pham(
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "--plugin",
                "general2",
                "--plugin-arg=-s",
                "--plugin-arg={FORMAT%.6Lg}{SAT}\n",
                "--plugin-arg=-outfile",
                "--plugin-arg=out2.txt",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(len(read_lines(tmp_path / "out2.txt")), 8)

    def test_general2_derivative_token(self) -> None:
        fixture = GOLDEN / "g1_spin"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            result = run_pham(
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "-output",
                "general2",
                "-s",
                "{d_F0}\\n",
                "-outfile",
                "out.txt",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            lines = read_lines(tmp_path / "out.txt")
            self.assertEqual(len(lines), 8)
            # First TOA x = bat - PEPOCH = 0.371234567891 d; the F0 column
            # is x*86400/F0.
            expected = 0.371234567891 * 86400.0 / 205.9308937297593
            self.assertAlmostEqual(float(lines[0]), expected, delta=1e-6)

    def test_general2_nofit_prefit_equals_postfit(self) -> None:
        fixture = GOLDEN / "g3_clocks"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            result = run_pham(
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "-nofit",
                "-output",
                "general2",
                "-s",
                "{pre}|{post}\n",
                "-outfile",
                "out.txt",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            for line in read_lines(tmp_path / "out.txt"):
                pre, post = line.split("|")
                self.assertAlmostEqual(float(pre), float(post), places=18)

    def test_matrix_matches_reference(self) -> None:
        fixture = GOLDEN / "g2_coe"
        cases = [
            ("ref_matrix_coe_result1.txt", ["--plugin", "matrix"]),
            (
                "ref_matrix_coe_result2.txt",
                [
                    "--plugin",
                    "matrix",
                    "--plugin-arg=-result",
                    "--plugin-arg=2",
                    "--plugin-arg=-tol",
                    "--plugin-arg=0.5",
                ],
            ),
            (
                "ref_matrix_coe_result3.txt",
                [
                    "--plugin",
                    "matrix",
                    "--plugin-arg=-result",
                    "--plugin-arg=3",
                    "--plugin-arg=-param",
                    "--plugin-arg=F0",
                ],
            ),
            (
                "ref_matrix_coe_nofit.txt",
                ["-nofit", "--plugin", "matrix"],
            ),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            for golden_name, extra in cases:
                result = run_pham(
                    "-f",
                    str(fixture / "minimal.par"),
                    str(fixture / "minimal.tim"),
                    *extra,
                    cwd=tmp_path,
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                expected = (GOLDEN / "g6_plugins" / golden_name).read_text()
                self.assertEqual(result.stdout, expected, golden_name)

    def test_matrix_global_matches_reference(self) -> None:
        fixture = GOLDEN / "g7_global"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            result = run_pham(
                "-f",
                str(fixture / "psr_a.par"),
                str(fixture / "psr_a.tim"),
                "-f",
                str(fixture / "psr_b.par"),
                str(fixture / "psr_b.tim"),
                "-global",
                str(fixture / "global.par"),
                "--plugin",
                "matrix",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            expected = (GOLDEN / "g6_plugins" / "ref_matrix_global.txt").read_text()
            self.assertEqual(result.stdout, expected)

    def test_add_pulse_number_matches_reference(self) -> None:
        fixture = GOLDEN / "g1_spin"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            result = run_pham(
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "--plugin",
                "add_pulseNumber",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(
                (tmp_path / "withpn.tim").read_text(),
                (GOLDEN / "g6_plugins" / "ref_add_pulseNumber_withpn.tim").read_text(),
            )

    def test_add_pulse_number_removes_pnadd_and_replaces_pn(self) -> None:
        fixture = GOLDEN / "g1_spin"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            tim = tmp_path / "minimal.tim"
            lines = (fixture / "minimal.tim").read_text().splitlines()
            lines[1] = lines[1] + " -pnadd 5 -pn 3"
            tim.write_text("\n".join(lines) + "\n")
            result = run_pham(
                "-f",
                str(fixture / "minimal.par"),
                str(tim),
                "--plugin",
                "add_pulseNumber",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            text = (tmp_path / "withpn.tim").read_text()
            self.assertNotIn("-pnadd", text)
            self.assertEqual(text.count(" -pn "), 8)
            second_line = text.splitlines()[1]
            self.assertIn(" -pn 0 ", second_line)

    def test_store_tndm_matches_reference(self) -> None:
        fixture = GOLDEN / "g6_nestlike"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            result = run_pham(
                "-f",
                str(fixture / "nestlike_dm.par"),
                str(fixture / "nestlike.tim"),
                "--plugin",
                "storeTNDM",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            assert_fields_close(
                self,
                read_lines(tmp_path / "tndm_offset.txt"),
                read_lines(GOLDEN / "g6_plugins" / "ref_storeTNDM_tndm_offset.txt"),
            )
            assert_fields_close(
                self,
                read_lines(tmp_path / "tndm.tim"),
                read_lines(GOLDEN / "g6_plugins" / "ref_storeTNDM_tndm.tim"),
            )

    def test_flag_outliers_matches_reference(self) -> None:
        fixture = GOLDEN / "g3_clocks"
        cases = [
            (
                "ref_flagOutliers_clocks_sigma30.tim",
                ["-sigma", "30", "-prefitMaxDeleteFrac", "0.1", "-out", "clean.tim"],
                "outliers found: 4",
                False,
            ),
            (
                "ref_flagOutliers_clocks_refit.tim",
                ["-sigma", "30", "-prefitMaxDeleteFrac", "0.5", "-out", "clean.tim"],
                "temp deleted for refit: 4",
                True,
            ),
        ]
        for golden_name, plugin_args, summary_line, refit in cases:
            with self.subTest(golden=golden_name):
                with tempfile.TemporaryDirectory() as tmp:
                    tmp_path = Path(tmp)
                    args = []
                    for value in plugin_args:
                        args.append(f"--plugin-arg={value}")
                    result = run_pham(
                        "-f",
                        str(fixture / "minimal.par"),
                        str(fixture / "minimal.tim"),
                        "--plugin",
                        "flagOutliers",
                        *args,
                        cwd=tmp_path,
                    )
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertIn(summary_line, result.stdout)
                    self.assertIn(
                        "refit performed: yes" if refit else "refit performed: no",
                        result.stdout,
                    )
                    self.assertEqual(
                        (tmp_path / "clean.tim").read_text(),
                        (GOLDEN / "g6_plugins" / golden_name).read_text(),
                    )

    def test_flag_outliers_refit_matches_reference(self) -> None:
        fixture = GOLDEN / "g1_spin"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            result = run_pham(
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "--plugin",
                "flagOutliers",
                "--plugin-arg=-sigma",
                "--plugin-arg=30",
                "--plugin-arg=-prefitMaxDeleteFrac",
                "--plugin-arg=0.5",
                "--plugin-arg=-out",
                "--plugin-arg=clean.tim",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("temp deleted for refit: 4", result.stdout)
            self.assertIn("refit performed: yes", result.stdout)
            self.assertIn("outliers found: 4", result.stdout)
            self.assertEqual(
                (tmp_path / "clean.tim").read_text(),
                (GOLDEN / "g6_plugins" / "ref_flagOutliers_spin_refit.tim").read_text(),
            )

    def test_auto_dm_matches_reference_grid(self) -> None:
        fixture = GOLDEN / "g6_nestlike"
        cases = [
            ("ref_autoDM_nestlike_dt20.grid", ["-dt", "20"]),
            ("ref_autoDM_nestlike_dt40m2.grid", ["-dt", "40", "-mode", "2"]),
        ]
        prefixes = ("DMMODEL", "DMOFF", "CONSTRAINT_EFACTOR", "CONSTRAIN")
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            for golden_name, plugin_args in cases:
                with self.subTest(golden=golden_name):
                    out_par = tmp_path / "J0000+0000_dm.par"
                    if out_par.exists():
                        out_par.unlink()
                    args = []
                    for value in plugin_args:
                        args.append(f"--plugin-arg={value}")
                    result = run_pham(
                        "-nofit",
                        "-f",
                        str(fixture / "nestlike.par"),
                        str(fixture / "nestlike.tim"),
                        "--plugin",
                        "autoDM",
                        *args,
                        cwd=tmp_path,
                    )
                    self.assertEqual(result.returncode, 0, result.stderr)
                    actual = [
                        line
                        for line in read_lines(out_par)
                        if line.startswith(prefixes)
                    ]
                    expected = read_lines(
                        GOLDEN / "g6_plugins" / golden_name
                    )
                    self.assertEqual(actual, expected)

    def test_average_data_matches_reference(self) -> None:
        fixture = GOLDEN / "g3_clocks"
        cases = [
            (
                "ref_averageData_clocks_stride.tim",
                ["-t", "stride.txt"],
                True,
            ),
            (
                "ref_averageData_clocks_autoblock.tim",
                ["-autoblock"],
                False,
            ),
            (
                "ref_averageData_clocks_blockinterval.tim",
                ["-blockInterval", "1.0", "-reqPoints", "2"],
                False,
            ),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            shutil.copyfile(fixture / "minimal.par", tmp_path / "minimal.par")
            shutil.copyfile(fixture / "minimal.tim", tmp_path / "minimal.tim")
            (tmp_path / "stride.txt").write_text(
                "57753.9 57754.2 minimal.par minimal.tim\n"
                "57754.4 57757.9 minimal.par minimal.tim\n"
            )
            for golden_name, plugin_args, _needs_stride in cases:
                with self.subTest(golden=golden_name):
                    avpts = tmp_path / "avpts.tim"
                    if avpts.exists():
                        avpts.unlink()
                    args = []
                    for value in plugin_args:
                        args.append(f"--plugin-arg={value}")
                    result = run_pham(
                        "-f",
                        str(fixture / "minimal.par"),
                        str(fixture / "minimal.tim"),
                        "--plugin",
                        "averageData",
                        *args,
                        cwd=tmp_path,
                    )
                    self.assertEqual(result.returncode, 0, result.stderr)
                    assert_average_data_close(
                        self,
                        read_lines(avpts),
                        read_lines(GOLDEN / "g6_plugins" / golden_name),
                    )
                    if _needs_stride:
                        # Full per-stride port also writes the reference
                        # diagnostic files short.tim / strideN.res / strideN.
                        self.assertEqual(
                            (tmp_path / "short.tim").read_text(),
                            (GOLDEN / "g6_plugins" / "ref_averageData_clocks_short.tim").read_text(),
                        )
                        self.assertEqual(
                            (tmp_path / "stride0.res").read_text(),
                            (GOLDEN / "g6_plugins" / "ref_averageData_clocks_stride0.res").read_text(),
                        )
                        diag_lines = read_lines(tmp_path / "stride0")
                        expected_diag = read_lines(
                            GOLDEN / "g6_plugins" / "ref_averageData_clocks_stride0.diag"
                        )
                        self.assertEqual(len(diag_lines), len(expected_diag))
                        for actual_line, expected_line in zip(diag_lines, expected_diag):
                            self.assertEqual(actual_line.split()[0], expected_line.split()[0])
                            self.assertEqual(len(actual_line.split()), len(expected_line.split()))
                            self.assertEqual(actual_line.split()[-1], expected_line.split()[-1])

    def test_average_data_fitf0_and_options(self) -> None:
        fixture = GOLDEN / "g3_clocks"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            shutil.copyfile(fixture / "minimal.par", tmp_path / "minimal.par")
            shutil.copyfile(fixture / "minimal.tim", tmp_path / "minimal.tim")
            (tmp_path / "stride.txt").write_text(
                "57753.9 57754.2 minimal.par minimal.tim\n"
                "57754.4 57757.9 minimal.par minimal.tim\n"
            )
            result = run_pham(
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "-gr",
                "averageData",
                "-t",
                "stride.txt",
                "-fitf0",
                "-addFlag",
                "-f",
                "-addFlag",
                "-fe",
                "-addText",
                "hello",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            assert_average_data_close(
                self,
                read_lines(tmp_path / "avpts.tim"),
                read_lines(GOLDEN / "g6_plugins" / "ref_averageData_clocks_fitf0.tim"),
            )
            for line in read_lines(tmp_path / "avpts.tim")[1:]:
                self.assertIn("-f unknown  -fe unknown  hello ", line)

    def test_fix_data_plot1_matches_reference(self) -> None:
        fixture = GOLDEN / "g3_clocks"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            shutil.copyfile(fixture / "minimal.par", tmp_path / "minimal.par")
            lines = read_lines(fixture / "minimal.tim")
            flagged = [lines[0]]
            for index, line in enumerate(lines[1:]):
                value = "L" if index % 2 == 0 else "S"
                flagged.append(f"{line} -f {value}")
            (tmp_path / "minimal.tim").write_text("\n".join(flagged) + "\n")
            result = run_pham(
                "-gr",
                "fixData",
                "-f",
                str(tmp_path / "minimal.par"),
                str(tmp_path / "minimal.tim"),
                "-flag",
                "-f",
                "-plot",
                "1",
                "-script",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(
                result.stdout,
                (GOLDEN / "g6_plugins" / "ref_fixData_clocks_table.txt").read_text(),
            )
            self.assertEqual(
                (tmp_path / "fixData.tim").read_text(),
                (GOLDEN / "g6_plugins" / "ref_fixData_clocks_fixData.tim").read_text(),
            )

    def test_angle_plugin_matches_reference(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            base_lines = read_lines(ROOT / "tests" / "data" / "simple.par")
            tim_text = (ROOT / "tests" / "data" / "simple.tim").read_text()

            def make(name: str, psrj: str, raj: str, decj: str) -> tuple[Path, Path]:
                out = []
                for line in base_lines:
                    if line.startswith("PSRJ"):
                        line = f"PSRJ {psrj}"
                    elif line.startswith("RAJ"):
                        line = f"RAJ {raj} 0"
                    elif line.startswith("DECJ"):
                        line = f"DECJ {decj} 0"
                    out.append(line)
                par = tmp_path / f"{name}.par"
                tim = tmp_path / f"{name}.tim"
                par.write_text("\n".join(out) + "\n")
                tim.write_text(tim_text)
                return par, tim

            p1 = make("p1", "J0001+0000", "00:00:00.0000", "+00:00:00.0000")
            p2 = make("p2", "J0002+0000", "01:00:00.0000", "+30:00:00.0000")
            p3 = make("p3", "J0003+0000", "12:30:00.0000", "-45:00:00.0000")
            result = run_pham(
                "-gr",
                "angle",
                "-f",
                str(p1[0]),
                str(p1[1]),
                "-f",
                str(p2[0]),
                str(p2[1]),
                "-f",
                str(p3[0]),
                str(p3[1]),
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(
                (tmp_path / "angles").read_text(),
                (GOLDEN / "g6_plugins" / "ref_angle_three.txt").read_text(),
            )

    def test_graphical_plugins_write_postscript(self) -> None:
        clocks = GOLDEN / "g3_clocks"
        spin = GOLDEN / "g1_spin"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            plk_res = tmp_path / "plk.res"
            cases = [
                (
                    "many.ps",
                    [
                        "-gr",
                        "plotMany",
                        "-f",
                        str(clocks / "minimal.par"),
                        str(clocks / "minimal.tim"),
                        "-f",
                        str(spin / "minimal.par"),
                        str(spin / "minimal.tim"),
                        "-g",
                        f"{tmp_path / 'many.ps'}/cps",
                        "-plotus",
                    ],
                ),
                (
                    "many_overlay.ps",
                    [
                        "-gr",
                        "plotMany",
                        "-f",
                        str(clocks / "minimal.par"),
                        str(clocks / "minimal.tim"),
                        "-f",
                        str(spin / "minimal.par"),
                        str(spin / "minimal.tim"),
                        "-g",
                        f"{tmp_path / 'many_overlay.ps'}/cps",
                        "-overlay",
                        "1",
                        "-plotus",
                    ],
                ),
                (
                    "plk.ps",
                    [
                        "-gr",
                        "plk",
                        "-f",
                        str(clocks / "minimal.par"),
                        str(clocks / "minimal.tim"),
                        "-grdev",
                        f"{tmp_path / 'plk.ps'}/cps",
                        "-us",
                        "-xplot",
                        "7",
                        "-yplot",
                        "2",
                        "-outres",
                        str(plk_res),
                    ],
                ),
                (
                    "quick.ps",
                    [
                        "-gr",
                        "quickplot",
                        "-f",
                        str(clocks / "minimal.par"),
                        str(clocks / "minimal.tim"),
                        "-grdev",
                        f"{tmp_path / 'quick.ps'}/cps",
                        "-ms",
                        "-xplot",
                        "6",
                        "-yplot",
                        "1",
                    ],
                ),
                (
                    "splk.ps",
                    [
                        "-gr",
                        "splk",
                        "-f",
                        str(clocks / "minimal.par"),
                        str(clocks / "minimal.tim"),
                        "-g",
                        f"{tmp_path / 'splk.ps'}/cps",
                        "-reswrite",
                    ],
                ),
            ]
            for output_name, args in cases:
                with self.subTest(plot=output_name):
                    result = run_pham(*args, cwd=tmp_path)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    output = tmp_path / output_name
                    self.assertTrue(output.exists(), output_name)
                    text = output.read_text(errors="replace")
                    self.assertTrue(text.startswith("%!PS"), output_name)
                    self.assertGreater(len(text), 1000, output_name)
            res_text = plk_res.read_text()
            self.assertIn("#PSR J0000+0000\n", res_text)
            self.assertIn("#RAJ 00:00:00.000000\n", res_text)
            self.assertIn("#DECJ +00:00:00.000000\n", res_text)
            self.assertEqual(len(res_text.splitlines()), 4 + 8)
            self.assertTrue((tmp_path / "J0000+0000.res").exists())

    def test_stridefit2_matches_reference(self) -> None:
        fixture = GOLDEN / "g1_spin"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            result = run_pham(
                "-gr",
                "stridefit2",
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "-start",
                "55264",
                "-end",
                "55291",
                "-dt",
                "10",
                "-width",
                "10",
                "-param",
                "F0",
                "-param",
                "F1",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            assert_fields_close(
                self,
                read_lines(tmp_path / "stridefit.out"),
                read_lines(GOLDEN / "g6_plugins" / "ref_stridefit2_spin.out"),
            )

    def test_dm_plugin_matches_reference(self) -> None:
        fixture = GOLDEN / "g3_clocks"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            par = tmp_path / "minimal.par"
            par.write_text(
                (fixture / "minimal.par").read_text() + "DM 15.0 1\n"
            )
            lines = read_lines(fixture / "minimal.tim")
            tim_lines = [lines[0]]
            for index, line in enumerate(lines[1:]):
                parts = line.split()
                parts[1] = "1400.000" if index % 2 == 0 else "800.000"
                tim_lines.append(" ".join(parts))
            tim = tmp_path / "minimal.tim"
            tim.write_text("\n".join(tim_lines) + "\n")
            (tmp_path / "stride.txt").write_text(
                "57753.9 57754.2 minimal.par minimal.tim\n"
                "57754.4 57757.9 minimal.par minimal.tim\n"
            )
            result = run_pham(
                "-gr",
                "dm",
                "-f",
                str(par),
                str(tim),
                "-t",
                "stride.txt",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            assert_fields_close(
                self,
                read_lines(tmp_path / "dmvals.dat"),
                read_lines(GOLDEN / "g6_plugins" / "ref_dm_clocks_dmvals.dat"),
            )

    def test_simul_dm_matches_reference(self) -> None:
        fixture = GOLDEN / "g3_clocks"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            par = tmp_path / "minimal.par"
            shutil.copyfile(fixture / "minimal.par", par)
            (tmp_path / "minimal.tim").write_text(
                "FORMAT 1\n"
                "h0.rf 2500.000 57753.950000000000 10.0 gbt\n"
                "l0.rf 700.000 57753.950010000000 10.0 gbt\n"
                "h1.rf 2500.000 57754.500000000000 10.0 gbt\n"
                "l1.rf 700.000 57754.500010000000 10.0 gbt\n"
                "h2.rf 2500.000 57755.250000000000 10.0 gbt\n"
                "l2.rf 700.000 57755.250010000000 10.0 gbt\n"
                "h3.rf 2500.000 57756.100000000000 10.0 gbt\n"
                "l3.rf 700.000 57756.100010000000 10.0 gbt\n"
            )
            result = run_pham(
                "-gr",
                "simulDM",
                "-f",
                str(par),
                str(tmp_path / "minimal.tim"),
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(
                result.stdout,
                (GOLDEN / "g6_plugins" / "ref_simulDM_clocks.txt").read_text(),
            )

    def test_interactive_plk_scripted_keys_and_replay(self) -> None:
        fixture = GOLDEN / "g3_clocks"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            record = tmp_path / "strokes.txt"
            result = run_pham(
                "-gr",
                "plk",
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "-grdev",
                f"{tmp_path / 'plk_int.ps'}/cps",
                "-keys",
                "2xE:PMq",
                "-record",
                str(record),
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("Refit completed", result.stdout)
            self.assertIn("Undelete all", result.stdout)
            self.assertTrue((tmp_path / "new.par").exists())
            self.assertIn("PSRJ", (tmp_path / "new.par").read_text())
            self.assertTrue((tmp_path / "plk_int.ps").exists())
            self.assertGreater((tmp_path / "plk_int.ps").stat().st_size, 1000)
            self.assertTrue(record.exists())
            self.assertGreaterEqual(len(read_lines(record)), 7)

            replay_out = tmp_path / "replay.ps"
            result = run_pham(
                "-gr",
                "plk",
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "-grdev",
                f"{replay_out}/cps",
                "-interactive",
                "-replay",
                str(record),
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(replay_out.exists())
            self.assertGreater(replay_out.stat().st_size, 1000)

            withpn = tmp_path / "withpn.tim"
            result = run_pham(
                "-gr",
                "quickplot",
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "-grdev",
                f"{tmp_path / 'quick_int.ps'}/cps",
                "-keys",
                "nq",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(withpn.exists())
            self.assertIn("-pn", withpn.read_text())

    def test_interactive_splk_scripted_keys(self) -> None:
        fixture = GOLDEN / "g3_clocks"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            result = run_pham(
                "-gr",
                "splk",
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "-g",
                f"{tmp_path / 'splk_int.ps'}/cps",
                "-keys",
                "prxyq",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("Wrote .res files", result.stdout)
            self.assertTrue((tmp_path / "J0000+0000.res").exists())
            res_text = (tmp_path / "J0000+0000.res").read_text()
            self.assertIn("#PSR J0000+0000\n", res_text)
            self.assertEqual(len(res_text.splitlines()), 4 + 8)
            self.assertTrue((tmp_path / "splk_int.ps").exists())
            self.assertGreater((tmp_path / "splk_int.ps").stat().st_size, 1000)

    def test_interactive_plk_host_parameter_and_fit_edits(self) -> None:
        fixture = GOLDEN / "g3_clocks"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            result = run_pham(
                "-gr",
                "quickplot",
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "-grdev",
                f"{tmp_path / 'edits.ps'}/cps",
                "-keys",
                "cPq",
                input_text="F1\n",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("F1 fitting off", result.stdout)
            par_text = (tmp_path / "new.par").read_text()
            self.assertIn("PSRJ J0000+0000", par_text)
            f1_line = next(
                line for line in par_text.splitlines() if line.startswith("F1 ")
            )
            self.assertEqual(len(f1_line.split()), 2)  # fit flag/error omitted when off

            result = run_pham(
                "-gr",
                "quickplot",
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "-grdev",
                f"{tmp_path / 'pedit.ps'}/cps",
                "-keys",
                "pPq",
                input_text="F0\n205.5\n",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            par_text = (tmp_path / "new.par").read_text()
            f0_line = next(
                line for line in par_text.splitlines() if line.startswith("F0 ")
            )
            self.assertAlmostEqual(float(f0_line.split()[1]), 205.5, places=6)

    def test_graphical_plugin_mapping_errors_and_template(self) -> None:
        fixture = GOLDEN / "g3_clocks"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            result = run_pham(
                "-gr",
                "definitely_not_a_plugin",
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 2)
            self.assertIn("not supported", result.stderr)
            self.assertIn("plotMany", result.stderr)
            result = run_pham(
                "-gr",
                "grTemplate",
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)

    def test_json_format_plugin_stdout_policy(self) -> None:
        fixture = GOLDEN / "g2_coe"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            base = [
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "--format",
                "json",
            ]
            for extra, expected in (
                (["--plugin", "matrix"], "plugin 'matrix'"),
                (["-output", "flagOutliers"], "plugin 'flagOutliers'"),
                (["-output", "general2"], "general2"),
            ):
                result = run_pham(*base, *extra, cwd=tmp_path)
                self.assertEqual(result.returncode, 2, result.stderr)
                self.assertIn("--format json", result.stderr)
                self.assertIn(expected, result.stderr)

            result = run_pham(
                *base,
                "--plugin",
                "general2",
                "--plugin-arg=-s",
                "--plugin-arg={SAT}\\n",
                "--plugin-arg=-outfile",
                "--plugin-arg=g2.txt",
                cwd=tmp_path,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            payload = json.loads(result.stdout)
            self.assertIsInstance(payload, (dict, list))
            self.assertGreaterEqual(len(read_lines(tmp_path / "g2.txt")), 1)

    def test_general2_missing_template_fails(self) -> None:
        fixture = GOLDEN / "g1_spin"
        with tempfile.TemporaryDirectory() as tmp:
            result = run_pham(
                "-f",
                str(fixture / "minimal.par"),
                str(fixture / "minimal.tim"),
                "-output",
                "general2",
                cwd=Path(tmp),
            )
            self.assertEqual(result.returncode, 1)
            self.assertIn("must use -s or -file", result.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
