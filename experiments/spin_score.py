# SPDX-License-Identifier: MIT
"""Fixed comparisons of sealed predictions. No simulation or fitting."""
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from spin_targets import TARGETS, FROZEN, read_lock
from spin_predict import OUT, PLAN, require, write_new


def stats(errors):
    return {'mae': float(np.abs(errors).mean()),
            'rmse': float(np.sqrt(np.mean(errors**2))),
            'bias': float(errors.mean())}


def compare(errors, name):
    """Rows are detuning-major, two preparations per detuning."""
    d = (np.abs(errors[name]) - np.abs(errors[name+'_R'])).reshape(-1,2)
    return dict(gain=float(d.mean()), by_preparation=d.mean(axis=0).tolist(),
                by_detuning=d.mean(axis=1).tolist(),
                wins=int(np.sum(d.mean(axis=1)>0)))


def decision(results, name):
    p = results['primary']
    change = p['comparisons'][name]
    delta = change['gain']
    threshold = max(PLAN['min_mae_gain'],
                    PLAN['min_fractional_gain'] * p['models'][name]['mae'])
    controls = [results[key]['comparisons'][name]['gain']
                for key in ('cutoff', 'sampling')]
    enough = (delta >= threshold and min(change['by_preparation']) > 0 and
              change['wins'] >= PLAN['min_blocks_won'])
    robust = all(x>0 and abs(delta-x) < PLAN['max_gain_change_fraction']*delta
                 for x in controls)
    outcome = 'failed' if not enough else ('success' if robust else 'inconclusive')
    return {"outcome": outcome, "required_gain": threshold,
            "primary_pass": bool(enough), "numerical_pass": bool(robust)}


def key(row):
    return row['variant'], row['detuning'], tuple(row['nbar'])


def evaluate():
    lock = read_lock()
    targets = json.loads(TARGETS.read_bytes())
    require(targets['forecasts_sha256']==FROZEN, 'wrong lock')
    rows = targets['rows']
    tab = {(r['split'],key(r)):r for r in rows}
    pairs = {(split,key(r)):r for split in ('training','test') for r in lock[split]}
    require(set(tab)==set(pairs) and len(tab)==len(rows)==144, 'targets')
    checks = {k:max(abs(row[k]) for row in rows) for k in (
        'max_early_error','max_late_error','max_summary_error')}
    require(max(checks.values())<=1e-8, 'audit tolerances')
    require(all(abs(tab[k]['target']-r['target'])<=1e-8
                for k,r in pairs.items() if k[0]=='training'), 'training check')
    test = PLAN['test']
    summaries, changes = {}, {}
    for variant in PLAN['variants']:
        held = []
        for det in test['detuning_MHz']:
            for occ in test['occupations']:
                k = ('test',(variant, det, tuple(occ)))
                truth = tab[k]['target']
                err = {label:pairs[k]['predictions'][label]-truth
                       for label in PLAN['features']}
                held.append(dict(detuning=det, nbar=occ, target=truth, errors=err))
        e = {label:np.array([r['errors'][label] for r in held])
             for label in PLAN['features']}
        require(all(np.isfinite(val).all() for val in e.values()), 'score inputs')
        summaries[variant] = dict(models={k:stats(v) for k,v in e.items()},
                                 comparisons={k:compare(e,k) for k in ('static','adjusted')},
                                 held_out=held)
        # Numerical audit includes both fitting and held-out rows.
        audit = []
        for k,r in pairs.items():
            split,(var,det,occ) = k
            if var!=variant:
                continue
            j = (split,('primary',det,occ))
            q = pairs[j]
            audit.append([r['retained'],abs(r['R']-q['R']),
                          abs(r['D']/q['D']-1), abs(tab[k]['target']-tab[j]['target'])])
        wt,dr,dd,dy = np.asarray(audit).T
        changes[variant] = dict(retained_range=[float(wt.min()),float(wt.max())],
            max_abs_R=float(dr.max()), max_rel_D=float(dd.max()), max_abs_target=float(dy.max()))
    return dict(forecasts_sha256=FROZEN,
                targets_sha256=sha256(TARGETS.read_bytes()).hexdigest(),
                outcome={k:decision(summaries,k) for k in ('static','adjusted')},
                cross_check=checks, discrepancies=changes, results=summaries)


if __name__ == '__main__':
    data = evaluate()
    write_new(OUT/'scores.json', data)
    print(json.dumps(data['outcome'],indent=2))
