# SPDX-License-Identifier: MIT
"""Offline verification invokes no external services and needs no article PDF."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'tools'))
from verify_notes import verify_files


class TestNotes(unittest.TestCase):
    def test_signed_comparison(self):
        subprocess.run([sys.executable, "-I", "tools/verify_notes.py",
                        "2026-12-18-comparison"], cwd=ROOT, check=True)

    def test_tampered_result(self):
        text = (ROOT / 'notes/2026-12-18-comparison.md').read_text(encoding="utf-8")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            (root / "experiments").mkdir()
            (root / "experiments/clos_figure_check.py").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "mismatch"):
                verify_files(root, text)
