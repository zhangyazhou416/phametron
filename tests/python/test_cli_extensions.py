"""CLI extension smoke tests: --print-pipeline, --strict-par, --format json."""

from __future__ import annotations

import json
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
DATA = ROOT / "tests" / "data"
ENV = dict(os.environ)
ENV.setdefault("PHAMETRON", str(ROOT / "config"))


def run_pham(*args: str, cwd: Path | None = None) -> subprocess.CompletedProcess:
    return subprocess.run(
        [str(PHAM), *args],
        cwd=str(cwd) if cwd is not None else None,
        env=ENV,
        text=True,
        capture_output=True,
    )


class CliExtensionTests(unittest.TestCase):
    def test_print_pipeline(self) -> None:
        result = run_pham("--print-pipeline")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("clock_corrections", result.stdout)
        self.assertIn("residual_formation", result.stdout)
        self.assertIn("spin_phase", result.stdout)

    def test_json_output_single(self) -> None:
        result = run_pham(
            "-f",
            str(DATA / "simple.par"),
            str(DATA / "simple.tim"),
            "--nofit",
            "--format",
            "json",
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        payload = json.loads(result.stdout)
        self.assertEqual(payload["pulsar"], "J0000+0000")
        self.assertEqual(payload["n_toas"], 3)
        self.assertEqual(payload["n_used"], 2)
        self.assertIn("mean_us", payload["residuals"])
        self.assertIn("rms_us", payload["residuals"])
        self.assertIn("F0", payload["parameters"])
        self.assertFalse(payload["fit"]["performed"])
        self.assertEqual(len(payload["toas"]), 3)
        self.assertTrue(payload["toas"][2]["deleted"])
        self.assertEqual(payload["toas"][0]["site"], "@")

    def test_json_output_multiple_models_is_array(self) -> None:
        par = str(DATA / "simple.par")
        tim = str(DATA / "simple.tim")
        result = run_pham(
            "-f", par, tim, "-f", par, tim, "--nofit", "--format", "json"
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        payload = json.loads(result.stdout)
        self.assertIsInstance(payload, list)
        self.assertEqual(len(payload), 2)
        self.assertEqual(payload[0]["pulsar"], "J0000+0000")

    def test_bad_format_is_rejected(self) -> None:
        result = run_pham(
            "-f",
            str(DATA / "simple.par"),
            str(DATA / "simple.tim"),
            "--nofit",
            "--format",
            "yaml",
        )
        self.assertEqual(result.returncode, 2)
        self.assertIn("--format", result.stderr)

    def test_strict_par(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            par = root / "strict.par"
            tim = root / "strict.tim"
            shutil.copyfile(DATA / "simple.par", par)
            shutil.copyfile(DATA / "simple.tim", tim)
            with par.open("a") as out:
                out.write("TOTALLY_UNKNOWN 42 0\n")
            lenient = run_pham(
                "-f", str(par), str(tim), "--nofit", cwd=root
            )
            self.assertEqual(lenient.returncode, 0, lenient.stderr)
            strict = run_pham(
                "-f", str(par), str(tim), "--nofit", "--strict-par", cwd=root
            )
            self.assertEqual(strict.returncode, 1)
            self.assertIn("unknown parameter", strict.stderr)
            self.assertIn("TOTALLY_UNKNOWN", strict.stderr)
            self.assertIn("strict.par:12", strict.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
