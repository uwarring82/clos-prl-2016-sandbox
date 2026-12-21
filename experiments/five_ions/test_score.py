# SPDX-License-Identifier: MIT
"""Artificial arrays with closed-form means. No study phases."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.stats import t

sys.path.insert(0, str(Path(__file__).resolve().parent))
import score as s


def paths(n):
    x = np.zeros((n, 981))
    for a, amp in ((9, .4), (21, .2), (45, .05)):
        x[:, a*20+1:a*20+79] = (amp + np.arange(n)[:,None]/1000)*np.tile([1,-1],39)
    return x


class Scores(unittest.TestCase):
    def test_loops(self):
        for m in (16,64):
            x = paths(m)
            reports, raw = s.spin_windows(x, .99)
            def difference(z):
                def v(a):
                    p = z[:, a*20:a*20+81]
                    p = p - p.mean(axis=1, keepdims=True)
                    r, c = np.triu_indices(len(z),1)
                    return (p@p.T)[r,c].mean()/80
                return v(21)-v(9)
            loo = [difference(np.delete(x, j, axis=0)) for j in range(m)]
            np.testing.assert_allclose(raw["D21"][1], loo, atol=1e-14)
            d = reports["D21"]
            expected = difference(x) + t.ppf(.975,m-1)*np.std(loo,ddof=1)*(m-1)/np.sqrt(m)
            self.assertAlmostEqual(d["hi"],expected)
            self.assertTrue(d["decline"])
            self.assertAlmostEqual(reports[s.WIDE]["plugin"], x.mean(0)[20:261].var(ddof=1))
            self.assertEqual(reports["V45"]["sd"]["status"],"resolved")
            self.assertEqual(reports["V37"]["sd"]["status"],"upper_only")
            self.assertFalse(s.spin_windows(0*x, .99)[0]["D45"]["decline"])

    def test_empty(self):
        x = paths(16)
        x[8:] = -x[:8]
        v = s.spin_windows(x, .99)[0]["V45"]
        self.assertLess(v["hi"], 0)
        self.assertIsNone(v["sd"]["hi"])
        self.assertEqual(v["sd"]["status"],"empty")
        self.assertGreater(v["hoeffding_upper"],0)
        r = s.variance(-.001, np.linspace(-.01,.01,16), .002,81,.99)
        self.assertEqual(r["sd"], dict(status="upper_only",hi=np.sqrt(r["hi"])))

    def test_grid(self):
        def rows(n, factor):
            return [dict(spin=x*factor, overlap=np.full(481,.002), mass=.99, initial=.0055)
                    for x in paths(n)]
        cell = dict(main=rows(64,1.), bridge=rows(16,1.), low=rows(16,.9))
        grid = dict.fromkeys(s.KHZ, cell)
        out = s.score_grid(grid)
        json.dumps(out, allow_nan=False)
        self.assertTrue(out["all_both"])
        self.assertEqual(out["envelopes"]["D"]["inside"],7)
        pairs = out["cells"]["200"]["paired"]
        self.assertFalse(pairs["support"]["flag"])
        self.assertTrue(pairs["dynamics"]["flag"])
        self.assertAlmostEqual(pairs["dynamics"]["shifts"]["V9"]["estimate"],
                               .19 * s.spin_windows(paths(16),.99)[0]["V9"]["estimate"])
        self.assertEqual(pairs["support"]["shifts"]["V21"]["se"],0)
        with self.assertRaises(ValueError):
            s.score_grid({200:cell})
        cell["main"].pop()
        with self.assertRaises(ValueError):
            s.score_grid(grid)


if __name__ == "__main__":
    unittest.main()
