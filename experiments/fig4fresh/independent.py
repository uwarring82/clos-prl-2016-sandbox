# SPDX-License-Identifier: MIT
"""Independent numerical audit from archived records. No propagation or SD extraction.

No repository imports or writes.
"""

import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "results" / "fig4fresh"
ARCHIVE = ROOT / "results" / "fig4time"
SCORE = DATA / "score.json"
DUR = ("inf", "12")
BOXES = ("low", "bridge", "high")
DIMENSIONS = ("mixed", "component")
HISTORY = {2: [0, 100, 200, 300, 400, 500, 600, 700, 800, 850, 900, 1000], 3: [0, 400, 800, 1200]}
GRID = {2: range(53, 1000, 100), 3: range(63, 1200, 120)}
SIZES = {2: [16, 22], 3: [11, 12]}
TEMP = {2: np.array([0.3, 1.0]), 3: np.array([0.6, 1.1, 0.9])}
DIFF = {}


def load(file, checksum=None):
    content = file.read_bytes()
    if checksum is not None:
        assert hashlib.sha256(content).hexdigest() == checksum, file
    return json.loads(content)


def close(what, observed, expected, limit=1e-11):
    a, b = np.asarray(observed), np.asarray(expected)
    assert a.shape == b.shape, (what, a.shape, b.shape)
    err = np.abs(a - b).max()
    assert err <= limit, (what, err, observed, expected)
    DIFF.setdefault(what, []).append((a.size, err))


def support(n, s):
    q = TEMP[n] / (1 + TEMP[n])
    return np.prod(1 - q ** (s + 1)), np.prod((1 - q) / (1 + q) * (1 - q ** (2 * s + 2)))


def archived():
    manifest = load(
        ARCHIVE / "score.json", "51fc5e007fc46cf9b174135d17043cabd8820844571840f612e8621ade3cddd8"
    )
    # Columns N, MHz, log mixed, log component, log SD. Convert to raw in log space.
    points = {t: [] for t in DUR}
    for n, detunings in HISTORY.items():
        nc = SIZES[n][-1]
        mass, _ = support(n, nc)
        for khz in detunings:
            path = ARCHIVE / "runs" / f"n{n}_det{khz/1000:.2f}_nc{nc}.json"
            r = load(path, manifest["records"][path.name])["result"]
            assert (r["n"], r["detuning_MHz"], r["nc"]) == (n, khz / 1000, nc)
            close("thermal mass", r["retained"], mass)
            (w,) = [v for v in r["windows"] if v["length"] == 12]
            for t, vals in (
                ("inf", [r["d_mixed_inf"], r["d_component_inf"], r["sd_inf"]]),
                ("12", [w["d_mixed"], w["d_component"], w["sd"]["20"]]),
            ):
                raw = np.log(vals) + np.log(mass) * np.array([-2, 1, 1])
                points[t].append([n, khz / 1000, *raw])
    return {t: np.array(points[t]).T for t in DUR}


def fit(n, x, y, mode):
    # Orthogonal factorisation of the full design, no manual demeaning.
    A = (n[:, None] == [2, 3]).astype(float) if mode in {"half", "within"} else np.ones((n.size, 1))
    if mode == "half":
        shift = np.linalg.lstsq(A, y + 0.5 * x, rcond=None)[0]
        return shift, {"p": 0.5}
    design = np.column_stack((A, -x))
    q, r = np.linalg.qr(design)
    b = np.linalg.solve(r, q.T @ y)
    res = y - design @ b
    dof = len(n) - len(b)
    ss = r[-1, -1] ** 2
    return np.broadcast_to(b[:-1], (2,)), dict(
        p=b[-1], naive_se=np.linalg.norm(res) / (abs(r[-1, -1]) * np.sqrt(dof)), log_d_ss=ss, dof=dof
    )


def audit():
    score = load(SCORE)
    model = load(DATA / "model.json")
    forecasts = load(DATA / "predictions.json")
    train = archived()
    assert len(forecasts) == 20
    index = {(p["n"], p["j"]): p for p in forecasts}
    phis, measurements, locked, cells = [], [], [], []
    for n, freq in GRID.items():
        for j, k in enumerate(freq):
            assert k not in HISTORY[n]
            row = index[n, j]
            assert row["detuning_MHz"] == k / 1000
            cells.append([n, k / 1000])
            locked.append(row["log_sd"])
            for records, stage, digest in (
                (phis, "features", row["feature_sha256"]),
                (measurements, "targets", None),
            ):
                source = DATA / "runs" / f"{stage[0]}{n}_{j}.json"
                r = load(source, digest)
                assert (r["stage"], r["n"], r["j"], r["detuning_MHz"]) == (stage, n, j, k / 1000)
                for box in BOXES:
                    u = r["boxes"][box]
                    nc = SIZES[n][int(box != "low")]
                    s = SIZES[n][int(box == "high")]
                    assert (u["nc"], u["support"], u["dimension"]) == (nc, s, 2 * (nc + 1) ** n)
                    close("thermal mass + purity", (u["mass"], u["initial_purity"]), support(n, s))
                    if stage == "features":
                        assert "trace" not in u and all(
                            not any(name.startswith("sd") for name in u[t]) for t in DUR
                        )
                records.append(r["boxes"])
    ion, det = np.array(cells).T
    for t in DUR:
        nt, dt, xt0, xt1, yt = train[t]
        ctrl = {k: np.empty(len(det)) for k in ("mean", "interpolate")}
        for N in (2, 3):
            s, u = (nt == N), (ion == N)
            close("control grid", model[t][str(N)]["points"], np.stack((dt[s], yt[s]), axis=1))
            ctrl["mean"][u] = np.mean(yt[s])
            close("control mean", model[t][str(N)]["mean"], np.mean(yt[s]))
            ctrl["interpolate"][u] = np.interp(det[u], dt[s], yt[s])
        pars = {}
        for name, x in zip(DIMENSIONS, (xt0, xt1)):
            for mode in ("pooled", "within", "half"):
                label = f"{name}_{mode}"
                c, fitted = fit(nt, x, yt, mode)
                p = fitted["p"]
                ref = model[t][label]
                assert ref["predictor"] == name
                close("coefficients", (ref["a"]["2"], ref["a"]["3"], ref["p"]), (*c, p))
                pars[label] = (c[ion.astype(int) - 2], p, name)
        for box in BOXES:

            def vector(data, field):
                return np.array([r[box][t][field] for r in data])

            for name in DIMENSIONS:
                close(
                    "feature / target minus 1",
                    vector(phis, name) / vector(measurements, name) - 1,
                    np.zeros(20),
                    1e-9,
                )
            y = np.log(vector(measurements, "sd"))
            pred = ctrl.copy()
            for label, (a, p, name) in pars.items():
                pred[label] = a - p * np.log(vector(phis, name))
            assert all(set(row[box][t]) == set(pred) for row in locked)
            for label, values in pred.items():
                close("locked predictions", [row[box][t][label] for row in locked], values)
            E = np.column_stack(list(pred.values())) - y[:, None]
            ref = score[box][t]
            rmse = {}
            for group, mask in (("both", ion > 0), ("2", ion == 2), ("3", ion == 3)):
                rms = np.linalg.norm(E[mask], axis=0) / np.sqrt(mask.sum())
                close("RMSE", [ref["rmse"][group][k] for k in pred], rms)
                rmse[group] = dict(zip(pred, rms))
            allerr = rmse["both"]
            best, second = sorted(("mixed_within", "component_within"), key=allerr.get)
            gain = 1 - allerr[best] / allerr[second]
            win = (
                gain >= 0.05
                and allerr[best] < allerr["mean"]
                and all(rmse[n][best] < rmse[n][second] for n in ("2", "3"))
            )
            result = best.split("_")[0] if win else "inconclusive"
            assert ref["decision"] == result
            print(t, box, result, "relative advantage", format(gain, ".7f"))
            if box != "high":
                continue
            for g, r in rmse.items():
                print(g, " ".join(f"{k}={v:.7g}" for k, v in r.items()))
            for name in DIMENSIONS:
                x = np.log(vector(measurements, name))
                for group in ("pooled", "within", "2", "3"):
                    use = ion == int(group) if group.isdecimal() else ion > 0
                    _, fitted = fit(ion[use], x[use], y[use], group)
                    desc = score["descriptive"][t][name][group]
                    close("high-box refits", [desc[k] for k in fitted], list(fitted.values()))
                    print(t, name, group, "p=%.7g naive_se=%.7g" % (fitted["p"], fitted["naive_se"]))
    for name, pairs in DIFF.items():
        print(
            name,
            sum(q[0] for q in pairs),
            "values checked, max abs diff %.4g" % max(q[1] for q in pairs),
        )


if __name__ == "__main__":
    audit()
