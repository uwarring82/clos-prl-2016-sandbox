# SPDX-License-Identifier: MIT
"""Compare the July 4 and 17 Fig. 4 archives. OpenAI Codex, 2026-12-18.

Retrospective control with the two closed forms fixed in PR #6. Set
a=f(v-u) or max(f(v-u),(u-v)/4), then C=v+a, W=|a|/2. Keep f, the
joint inverse maps and thresholds unchanged. No optimizer or tuning.
"""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
from deff_history import JULY17, PIN, checked, sweep
from fig3_legacy_links import TABLES, summary
from fig4_population import EPS, ROUND, TOL, endpoints, inverse_radii

REFERENCE = '82f4ff240383f2ef943bd00b548428549b10e91e24661fbdbd0f23a6c52ef65a'
JULY04 = [
    'efd34be4f182fae350ecb8f7a88bb0e94ebbf3bd42ca380c74f2694da64ededc',
    '019ae3277fcdf10dd6ba39d7b03c58c57fd2a4c9f25987124896e868c97bff45',
    '4e68a9c93e3d981cbac2013c1347fa57b2bdebf318b558dba1a1017efb4d03f8',
    '7105eed1aa94ec04ed925273ec3079d428e7fcda324222cf4d2b23f61eb6ac5e',
    '9242de9f0abd3b36ae91d939c37d3452f0244bc9082b16733f94e9c494da466e',
    'b520cd9fc10be6e76e85be2bd0b3234ca177340733a1f56c238ff7a5302a2b6a',
]


def grid(src, day, digests):
    folder = src/f'DP num res_fig_4_2015_07_{day}'
    tables = summary(checked(folder/'SummaryDeffVsDetAllIons.dat', digests[0]))
    for n, (digest, t) in enumerate(zip(digests[1:], tables, strict=True), 1):
        raw = sweep(src, n, digest, day=day)
        c, _, _ = endpoints(raw, t)
        a = raw[np.lexsort((raw[:, 0], raw[:, 4]))]
        np.testing.assert_array_equal(a[:, 0], np.tile(np.arange(c+1), len(t)))
        np.testing.assert_array_equal(a[:, 4], np.repeat(t[:, 2], c+1))
        yield t, a[:, 1].reshape(len(t), c+1), a[:, 2:-1]


def score(t, values, f):
    u, v = values[:, -2:].T
    center, width = t[:, 3], t[:, 4]/2
    signed = f*(v-u)
    _, rs, rc = inverse_radii(u, v, center, width, f)
    out = dict(ties=int(sum(u == v)), falls=int(sum(v < u)))
    for key, a, r in [('secant', signed, rs),
                      ('constrained', np.maximum(signed, (u-v)/4), rc)]:
        hit = (abs(v+a-center) <= TOL) & (abs(abs(a)/2-width) <= TOL)
        compatible = r <= ROUND+EPS
        out[key] = dict(direct=int(hit.sum()), compatible=int(compatible.sum()),
                        exceptions_MHz=t[~compatible, 2].tolist())
    return out


def compare(first, second, ref):
    t, a, settings = first
    s, b, other = second
    np.testing.assert_array_equal(settings, other)
    np.testing.assert_array_equal(t[:, :3], s[:, :3])
    np.testing.assert_array_equal(s[:, 2], np.array(ref['rows'])[:, 0])
    np.testing.assert_array_equal(b[:, -2:], np.array(ref['rows'])[:, 1:3])
    np.testing.assert_array_equal(settings[0, 4:], ref['nbar'])
    if a.shape[1] != ref['cutoff']+1 or t[0, 0] != ref['N']:
        raise ValueError('Mismatched July 17 reference')
    same = np.all(a[:, -2:] == b[:, -2:], axis=1)
    earlier = np.any(a[:, :-2] != b[:, :-2], axis=1)
    result = dict(N=int(t[0, 0]), cutoff=a.shape[1]-1, factor=ref['factor'],
                  changed_MHz=t[~same, 2].tolist())
    # Record the paired inputs and earliest part of the shared suffix.
    # This reveals when three- or four-point fits would see the same data.
    last_diff = np.max(np.where(a != b, np.arange(a.shape[1]), -1), axis=1)
    result['columns'] = ['MHz', 'u04', 'v04', 'offset04', 'u17', 'v17', 'offset17',
                         'last_differing_cutoff']
    result['pairs'] = np.column_stack((t[:, 2], a[:, -2:], t[:, 4], b[:, -2:],
                                       s[:, 4], last_diff)).tolist()
    for key, mask in [('shared', same), ('changed', ~same)]:
        if not mask.any():
            continue
        result[key] = dict(count=int(mask.sum()), earlier_changed=int(earlier[mask].sum()),
                           same_offset=int(sum(t[mask, 4] == s[mask, 4])),
                           same_center=int(sum(t[mask, 3] == s[mask, 3])),
                           july04=score(t[mask], a[mask], ref['factor']),
                           july17=score(s[mask], b[mask], ref['factor']))
    return result


def report(src):
    baseline = HERE.parents[1]/'results/population/fig4.json'
    ref = json.loads(checked(baseline, REFERENCE).read_text())
    late = [TABLES['SummaryDeffVsDet_AllIons_fig4.dat'], *JULY17]
    pairs = zip(grid(src, '04', JULY04), grid(src, '17', late), ref['series'], strict=True)
    return dict(source_revision=PIN, population_sha256_lf=REFERENCE,
                july04_sha256_lf=JULY04, july17_sha256_lf=late,
                rounding_radius=ROUND, interval_tolerance=EPS, match_tolerance=TOL,
                series=[compare(*pair) for pair in pairs])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dynamics_checkout', type=Path)
    args = parser.parse_args()
    clock = time.perf_counter()
    result = dict(started_utc=datetime.now(timezone.utc).isoformat(),
                  script_sha256=sha256(HERE.read_bytes()).hexdigest(),
                  python=platform.python_version(), numpy=np.__version__)
    result.update(report(args.dynamics_checkout/'legacy'/'clos 2016 prl'))
    result['elapsed_s'] = time.perf_counter()-clock
    print(json.dumps(result, indent=2, allow_nan=False))
