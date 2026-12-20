# SPDX-License-Identifier: MIT
"""Apply the protocol without reading spin SD until the score command.

Input tables are lists of records {arm, kHz, inf, 12}. Values are raw Q in
the feature table and raw spin SD in the target table. No imputation.
"""

import json
from hashlib import sha256
from math import exp, isfinite, log, sqrt
from pathlib import Path
from statistics import fmean
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from forecast import OUT, TIMES, PRIMARY


def key(r):
    return r["arm"], r["kHz"]


def table(rows, expected):
    out = {}
    for r in rows:
        k = key(r)
        if k in out or type(r["kHz"]) is not int or set(r) != {"arm", "kHz", *TIMES}:
            raise ValueError(f"Invalid columns or duplicate {k}")
        if not all(type(r[t]) in (float, int) and isfinite(r[t]) and r[t] > 0 for t in TIMES):
            raise ValueError(f"Invalid value {k}")
        out[k] = r
    if set(out) != set(map(key, expected)):
        raise ValueError("Grid mismatch")
    return out


def lock(frozen, features):
    q = table(features, frozen["forecasts"])
    out = []
    for f in frozen["forecasts"]:
        arm, det = key(f)
        initial = frozen["arms"][arm]["purity"]
        vals = q[arm, det]
        if vals["inf"] > vals["12"] + 1e-12 or vals["12"] > initial + 1e-12:
            raise ValueError("Expected Q(inf) <= Q(12) <= Q(0)")
        item = dict(arm=arm, kHz=det)
        for t in TIMES:
            m = frozen["models"][t]
            gain = initial / vals[t]
            x, z = log(f["B_ratio"]), log(gain / f[t]["G0"])
            pred = {
                "unchanged": 0.0,
                "fixed_gain": -m["both"]["b"] * x,
                "fixed_baseline": -m["both"]["g"] * z,
            }
            for k in ("both", "B_only", "G_only", "tied", "without_four"):
                pred[k] = -m[k]["b"] * x - m[k]["g"] * z
            item[t] = dict(
                Q=vals[t], G=gain, log_change=pred, forecast_sd=f[t]["s0"] * exp(pred["both"])
            )
        out.append(item)
    return out


def errors(rows):
    return {
        k: dict(rmse=sqrt(fmean(r[k] ** 2 for r in rows)), bias=fmean(r[k] for r in rows))
        for k in rows[0]
    }


def decision(scores):
    avg = scores["primary"]
    rivals = ("unchanged", "B_only", "G_only", "tied")
    best = min(avg[k]["rmse"] for k in rivals)
    return (
        best > 0
        and avg["both"]["rmse"] <= 0.95 * best
        and all(scores[arm]["both"]["rmse"] < scores[arm]["unchanged"]["rmse"] for arm in PRIMARY)
    )


def score(frozen, locked, targets):
    y = table(targets, frozen["forecasts"])
    if list(map(key, locked)) != list(map(key, frozen["forecasts"])):
        raise ValueError("Lock mismatch")
    out = {}
    for t in TIMES:
        by_arm = {arm: [] for arm in frozen["arms"]}
        for f, r in zip(frozen["forecasts"], locked, strict=True):
            obs = log(y[key(f)][t] / f[t]["s0"])
            by_arm[r["arm"]].append({k: v - obs for k, v in r[t]["log_change"].items()})
        by_arm["primary"] = [r for arm in PRIMARY for r in by_arm[arm]]
        stats = {k: errors(v) for k, v in by_arm.items()}
        out[t] = dict(errors=stats, criterion_met=decision(stats))
    return out


def main(args):
    frozen = (OUT / "frozen.json").read_bytes()
    model = json.loads(frozen)
    if len(args) == 2 and args[0] == "lock":
        features = Path(args[1]).read_bytes()
        return dict(
            model_sha256=sha256(frozen).hexdigest(),
            features_sha256=sha256(features).hexdigest(),
            predictions=lock(model, json.loads(features)),
        )
    if len(args) == 4 and args[0] == "score":
        saved = json.loads(Path(args[2]).read_bytes())
        if saved != main(["lock", args[1]]):
            raise ValueError("Features, coefficients or locked predictions changed")
        return score(model, saved["predictions"], json.loads(Path(args[3]).read_bytes()))
    raise SystemExit("lock Q.json | score Q.json lock.json SD.json")


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1:]), indent=1, allow_nan=False))
