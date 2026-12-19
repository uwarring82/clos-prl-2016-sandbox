# SPDX-License-Identifier: MIT
"""Synthetic controls for independent reduced-model checks."""
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
from spectral import Spectrum
import transfer_check as tc


class TransferChecks(unittest.TestCase):
    def setUp(self):
        self.x = 1+np.arange(5*128)/128
        labels = np.array([[0, 1], [1, 2], [0, 2]])
        self.lines = [Spectrum(np.array([.38, .82+det, 1.2+det]),
                               np.array([.22, -.15, .02]), labels.copy(), 0., 3)
                      for det in (0., .7)]

    def prepare(self):
        def fake(cutoff, det):
            s = self.lines[int(det > 0)]
            return s.f, s.c, s.indices
        with patch.object(tc, 'laguerre_lines', side_effect=fake):
            return tc.prepare(2, 2, self.lines, self.x)

    def test_synthetic_labels_and_direct_slices(self):
        replay = self.prepare()
        for rate in (64, 128):
            samples = [np.real(np.exp(2j*np.pi*np.outer(self.x, s.f[:2])) @ (2*s.c[:2]))
                       for s in self.lines]
            sd = np.array([[z[i:i+256:128//rate].std(ddof=1) for i in range(len(z)-255)]
                           for z in samples])
            result = tc.check(replay, rate, 2, sd)
            self.assertEqual(result['checked_starts'], 385)
            self.assertEqual(result['label_mismatches'], 0)
            self.assertGreater(result['kernel_starts'], 2)
            self.assertLess(result['max_abs_error'], 1e-12)
            with self.assertRaises(ValueError):
                tc.check(replay, rate, 2, sd[:, :-1])
            with self.assertRaises(ValueError):
                tc.check(replay, rate, 2, sd+.01)
            sd[1, -1] = sd[0, -1]
            with self.assertRaises(ValueError):
                tc.check(replay, rate, 2, sd)

    def test_ranking_and_band_edges(self):
        np.testing.assert_array_equal(tc._classes(np.array([-.002, -.001, .001, .002]), .001),
                                      [-1, 0, 0, 1])
        s = self.lines[0]
        with patch.object(tc, 'laguerre_lines', return_value=(s.f, s.c, s.indices[::-1])):
            with self.assertRaises(ValueError):
                tc.prepare(2, 2, self.lines, self.x)
        with self.assertRaises(ValueError):
            tc.prepare(2, 2, self.lines, self.x[::-1])
