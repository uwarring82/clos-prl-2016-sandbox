# SPDX-License-Identifier: MIT
"""Open held-out late times after the forecast lock. Audit all grids."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import spin_predict as sp

TARGETS = sp.OUT / 'targets.json'
FROZEN = '3aaf52c478e06b0b706a3dcd4e6c6b86220cd131606123aaa5fa8808f68aecaf'


def read_lock():
    raw = sp.LOCK.read_bytes()
    sp.require(sha256(raw).hexdigest()==FROZEN, 'forecast digest')
    lock = json.loads(raw)
    sp.require(lock['protocol_sha256']==sha256(sp.DESIGN.read_bytes()).hexdigest(),
               'protocol digest')
    for split in ('training', 'test'):
        keys = sorted((r['variant'],r['detuning'],r['nbar']) for r in lock[split])
        design = sorted((v,d,o) for v in sp.PLAN['variants']
                        for d in sp.PLAN[split]['detuning_MHz']
                        for o in sp.PLAN[split]['occupations'])
        sp.require(keys==design, 'row mismatch')
    return lock


def run_block(task):
    split, det, nc = task
    lock = read_lock()
    rates = sp.groups(nc)
    fast = max(rates.values())
    e, v = sp.spectrum(det, nc)
    a, b = sp.PLAN['periods']['early']
    rows = []
    for occ in sp.PLAN[split]['occupations']:
        cfg = dict(sp.preset(2), nbar=occ, det=det, nc=nc, cycles=b, steps=b*fast+1)
        p, retained = sp.thermal(occ, nc+1)
        # Compare *every* early sample against the complex implementation.
        early = sp.early(e, v, p, nc+1, fast)
        ref = sp.reference(cfg, list(range(a*fast, b*fast)))
        check = np.array([[f['z'], sum(f['mi'][:2]), f['total']] for f in ref['frames']])
        late = sp.late(e, v, p, fast)
        freq = np.array(cfg['omega'])
        control, weight = sp.clos_ed.evolve(
            2, nc, freq, 1, cfg['drive'], det, occ,
            sp.grid('late',fast)/cfg['drive'], weights=cfg['eta']*np.sqrt(freq/freq[0]))
        for variant, rate in rates.items():
            step = fast//rate
            row, = [r for r in lock[split] if r['variant']==variant and
                    r['detuning']==det and r['nbar']==occ]
            z, w, joint = check[::step].T
            target = float(late[::step].std(ddof=1))
            require_same = [
                abs(row['mean_W'] - w.mean()), abs(row['mean_B'] - joint.mean()),
                abs(row['R'] - w.sum()/joint.sum()), abs(row['D'] - ref['deff']),
                abs(row['early_sd'] - z.std(ddof=1)), abs(row['retained'] - weight),
                abs(retained-weight), abs(target-control[::step].std(ddof=1))]
            if split=='training':
                require_same.append(abs(target-row['target']))
            e1 = np.max(np.abs(early[::step]-check[::step]))
            e2 = np.max(np.abs(late[::step]-control[::step]))
            tests = [e1, e2, *require_same]
            sp.require(np.isfinite(tests).all() and max(tests) <= 1e-8, 'grid cross-check')
            rows.append(dict(split=split,variant=variant, detuning=det, nbar=occ,
                             target=target, max_early_error=float(e1),
                             max_late_error=float(e2), max_summary_error=float(max(require_same))))
    return rows


def unlock(jobs):
    read_lock()
    sp.require(not TARGETS.exists(), 'targets already exist')
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        tasks = sp.tasks('training') + sp.tasks('test')
        rows = [r for block in pool.map(run_block,tasks) for r in block]
    sp.write_new(TARGETS, dict(forecasts_sha256=FROZEN, rows=rows))
    print(len(rows), 'case-variants checked', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, default=1)
    unlock(parser.parse_args().jobs)
