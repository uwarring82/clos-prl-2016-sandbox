# SPDX-License-Identifier: MIT
"""Check both cap-96 archives, including their original SHA-256 identities."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cap96_records as pair
import mps_cap96
import phase_audit


class Cap96Records(unittest.TestCase):
    def test_records_and_analysis_routes(self):
        base = pair.ROOT / pair.MPS
        saved = json.loads((base / "cap96-pair.json").read_text())
        self.assertEqual(pair.report(), saved)
        for rec in saved["records"]:
            n = rec["ions"]
            name = f"n{n}_96_2.json"
            spin = json.loads((base / name).read_text())
            phase = json.loads((base / "phase-audit" / name).read_text())
            self.assertEqual(mps_cap96.run(n, 96, 2), phase)
            t, _, z64, z96, _ = phase_audit.load_case(n, 7)
            np.testing.assert_array_equal(z96, phase["sz"])
            d = z96 - spin["sz"]
            self.assertAlmostEqual(np.max(abs(d)), rec["max_abs"])
            self.assertAlmostEqual(np.sqrt(np.mean(d*d)), rec["rms"])
            self.assertAlmostEqual(t[abs(d).argmax()], rec["peak_period"])
            mask = (t >= 1) & (t <= 13)
            self.assertEqual(int(mask.sum()), 121)
            s64 = np.std(z64[mask], ddof=1)
            self.assertAlmostEqual(s64, rec["sample_sd"]["baseline64"])
            for key, z in (("spin96", np.array(spin["sz"])), ("phase96", z96)):
                sd = np.std(z[mask], ddof=1)
                self.assertAlmostEqual(sd, rec["sample_sd"][key])
                self.assertAlmostEqual(sd/s64 - 1, rec["relative_sd_change"][key])

    def test_each_manifest_rejects_the_other_run(self):
        for n in (4, 5):
            name = f"n{n}_96_2.json"
            original = pair.MPS / name
            moved = pair.MPS / "phase-audit" / name
            for source, note in ((moved, "mps-96"), (original, "mps-cap96"), (original, "phases")):
                with self.assertRaisesRegex(ValueError, "differs from"):
                    pair.read(pair.ROOT, source, original, [note])


if __name__ == "__main__":
    unittest.main()
