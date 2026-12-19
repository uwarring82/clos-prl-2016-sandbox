# SPDX-License-Identifier: MIT
"""Compare a scratch replay to published JSON as described in the data guide."""
from hashlib import sha256
import json
import math
from pathlib import Path


def compare(x, y, label):
    if isinstance(x, dict) and isinstance(y, dict) and x.keys() == y.keys():
        return max((compare(x[k], y[k], f'{label}.{k}') for k in x), default=0.)
    if isinstance(x, list) and isinstance(y, list) and len(x) == len(y):
        return max((compare(a, b, f'{label}[{i}]')
                    for i,(a,b) in enumerate(zip(x,y))), default=0.)
    if isinstance(x,float) and isinstance(y,float) and math.isclose(x,y,abs_tol=1e-8,rel_tol=0):
        return abs(x-y)
    if type(x) is type(y) and x == y:
        return 0.
    raise ValueError(f'{label} differs')


def load(folder):
    target = (folder/'targets.json').read_bytes()
    scores = json.loads((folder/'scores.json').read_bytes())
    if scores.pop('targets_sha256') != sha256(target).hexdigest():
        raise ValueError('target digest mismatch')
    return json.loads(target), scores


if __name__ == '__main__':
    old = Path('published')
    new = Path('results/spin-prediction')
    print('maximum forecast file change', compare(
        json.loads((old/'forecasts.json').read_bytes()),
        json.loads(Path('replay-forecasts.json').read_bytes()), 'forecast'))
    for a,b,name in zip(load(old),load(new),['targets','scores']):
        print('maximum', name, 'change', compare(a,b,name))
