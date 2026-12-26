"""CLI tests for the ported TEMPO2 output plugins (general2, exportres)."""

from __future__ import annotations

import math
import os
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


def run_pham(*args: str, cwd: Path | None = None) -> subprocess.CompletedProcess:
    return subprocess.run(
        [str(PHAM), *args],
        cwd=str(cwd) if cwd is not None else None,
        env=ENV,
        text=True,
        capture_output=True,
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
