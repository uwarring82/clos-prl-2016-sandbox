# SPDX-License-Identifier: MIT
"""Fixed training, feature-only forecasts and paired scoring. No ED here."""
from hashlib import sha256
import json
from math import fsum, log, sqrt
from pathlib import Path
from statistics import fmean
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from refit import HIGH, KINDS, ROOT, SCORES, fit, read

DATA = ROOT / "results/fig4fresh"
HORIZONS = ("inf", "12")
BOXES = ("high", "bridge", "low")
GRID = [(n, j, (a + b*j)/1000) for n, a, b in ((2, 53, 100), (3, 63, 120)) for j in range(10)]


def training():
    path = "results/fig4time/score.json"
    old = read(ROOT / path, SCORES[path])
    rows = []
    for name, digest in sorted(old["records"].items()):
        r = read(ROOT / "results/fig4time/runs" / name, digest)["result"]
        n = r["n"]
        if n not in (2, 3) or r["nc"] != HIGH[n]:
            continue
        mass = r["retained"]
        w, = [w for w in r["windows"] if w["length"] == 12]
        rows.append(dict(n=n, det=r["detuning_MHz"],
                         sd={"inf": mass*r["sd_inf"], "12": mass*w["sd"]["20"]},
                         component={"inf": mass*r["d_component_inf"], "12": mass*w["d_component"]},
                         mixed={"inf": r["d_mixed_inf"]/mass**2, "12": w["d_mixed"]/mass**2}))
    if [sum(r["n"] == n for r in rows) for n in (2, 3)] != [12, 4]:
        raise ValueError("Incomplete training set")
    if {(n, det) for n, _, det in GRID} & {(r["n"], r["det"]) for r in rows}:
        raise ValueError("Overlapping train and test settings")
    return rows


def models(rows, t):
    out = {}
    for kind in KINDS:
        for mode in ("within", "pooled", "half"):
            p = 0.5 if mode == "half" else fit(rows, kind, t, t, mode == "within")["p"]
            offsets = {str(n): fmean(log(r["sd"][t]) + p*log(r[kind][t])
                                     for r in rows if mode == "pooled" or r["n"] == n)
                       for n in (2, 3)}
            out[kind + "_" + mode] = dict(p=p, a=offsets, predictor=kind)
    for n in (2, 3):
        points = sorted([[r["det"], log(r["sd"][t])] for r in rows if r["n"] == n])
        out[str(n)] = dict(points=points, mean=fmean(y for _, y in points))
    return out


def predict(model, n, det, dims):
    data = model[str(n)]
    pts = data["points"]
    (x, y), (u, v) = next((a, b) for a, b in zip(pts, pts[1:]) if a[0] <= det <= b[0])
    pred = dict(mean=data["mean"], interpolate=y + (v-y)*(det-x)/(u-x))
    for name, m in model.items():
        if "p" in m:
            pred[name] = m["a"][str(n)] - m["p"]*log(dims[m["predictor"]])
    return pred


def record(folder, phase, n, j, det):
    raw = (folder / f"{phase}{n}_{j}.json").read_bytes()
    data = json.loads(raw)
    if (data["n"], data["j"], data["detuning_MHz"]) != (n, j, det) or set(data["boxes"]) != set(BOXES):
        raise ValueError("Record off grid")
    return data["boxes"], sha256(raw).hexdigest()


def lock(folder, model):
    forecasts = []
    for n, j, d in GRID:
        boxes, digest = record(folder, "f", n, j, d)
        if any("sd" in x[t] for x in boxes.values() for t in HORIZONS):
            raise ValueError("Spin target in feature file")
        pred = {b: {t: predict(model[t], n, d, boxes[b][t]) for t in HORIZONS} for b in BOXES}
        forecasts.append(dict(n=n, j=j, detuning_MHz=d, feature_sha256=digest, log_sd=pred))
    return forecasts


def metrics(rows):
    return {k: sqrt(fmean(r[k]**2 for r in rows)) for k in rows[0]}


def verdict(rmse):
    for k, other in (("mixed", "component"), ("component", "mixed")):
        a, b = k + "_within", other + "_within"
        all_ = rmse["both"]
        if (all_[a] <= 0.95*all_[b] and all_[a] < all_["mean"]
                and all(rmse[n][a] < rmse[n][b] for n in ("2", "3"))):
            return k
    return "inconclusive"


def score(folder, forecasts):
    out = {}
    points = []
    for p in forecasts:
        n, j, d = p["n"], p["j"], p["detuning_MHz"]
        f, digest = record(folder, "f", n, j, d)
        r, _ = record(folder, "t", n, j, d)
        if digest != p["feature_sha256"] or any(
                abs(f[b][t][k]/r[b][t][k]-1) > 1e-9 for b in BOXES for t in HORIZONS for k in KINDS):
            raise ValueError("Feature mismatch on recomputation")
        points.append((n, r, p["log_sd"]))
    for b in BOXES:
        out[b] = {}
        for t in HORIZONS:
            residuals = [dict(n=n, errors={k: v-log(r[b][t]["sd"]) for k, v in pred[b][t].items()})
                         for n, r, pred in points]
            rmse = {g: metrics([r["errors"] for r in residuals if g == "both" or str(r["n"]) == g])
                    for g in ("both", "2", "3")}
            out[b][t] = dict(rmse=rmse, decision=verdict(rmse))
    # Descriptive refits follow scoring. They cannot change any forecast.
    rows = [dict(n=n, **{k: {t: r["high"][t][k] for t in HORIZONS} for k in (*KINDS, "sd")})
            for n, r, _ in points]
    out["descriptive"] = {t: {k: {g: fit([r for r in rows if g in ("within", "pooled")
                                  or str(r["n"]) == g], k, t, t, g == "within")
                                  for g in ("within", "pooled", "2", "3")} for k in KINDS}
                          for t in HORIZONS}
    return out


if __name__ == "__main__":
    cmd = sys.argv[1]
    path = Path(sys.argv[2]) if len(sys.argv) > 2 else DATA / "runs"
    if cmd == "train":
        result = {t: models(training(), t) for t in HORIZONS}
    elif cmd == "lock":
        result = lock(path, json.loads((DATA / "model.json").read_text()))
    elif cmd == "score":
        result = score(path, json.loads((DATA / "predictions.json").read_text()))
    else:
        sys.exit("train, lock [RUN_DIR] or score [RUN_DIR]")
    print(json.dumps(result, indent=1, allow_nan=False))
