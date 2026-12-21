# SPDX-License-Identifier: MIT
"""Two declared supplements to the frozen relaxation study. Neither enters the decision.

null   Scatter of the four-period spin SD at late times, where the trace is stationary.
cut7   The five four-ion settings in a cutoff-7 box, scored with the frozen rule.
"""

import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run
import score
from reference import RATES, STARTS, WIDTH
from run import CUTS, KHZ, ROOT, ed, weights

NOTES = ("2026-12-20-relax-plan", "2026-12-20-relax-amend")
PILOT = ((4, 6, 0), (3, 12, 63))
PAIRS, EARLIEST, LATEST, LAG, RATE = 200, 1e3, 1e5, 12, 20
QUANTILES = (0.025, 0.16, 0.5, 0.84, 0.975)
CUT7 = 7


def spectrum(n, nc, khz):
    axial, drive, nb = ed.TABLE3[n]
    ratio, b = ed.modes(n)
    omega = axial * ratio
    eta = 0.54 * b * np.sqrt(omega[0] / omega)
    e, v = ed.eigh(ed.hamiltonian(nc, omega, eta, drive, khz / 1000), overwrite_a=True, driver="evd")
    return e, np.ascontiguousarray(v[: len(e) // 2]), drive, nb


def coefficients(up, w):
    c = 2 * (up.T @ up)
    c.flat[:: len(c) + 1] -= 1
    c *= up.T @ (w[:, None] * up)
    return 0.5 * (c + c.T)


def local_sd(e, c, drive, starts):
    """Sample SD on [a, a+4] at 20 intervals per period for every start a, in periods."""
    offsets = np.arange(WIDTH * RATE + 1) / RATE
    t = (np.asarray(starts)[:, None] + offsets).ravel() / drive
    z = np.empty(len(t))
    for i in range(0, len(t), 1620):
        phase = 2 * np.pi * np.outer(e - e[0], t[i : i + 1620])
        z[i : i + 1620] = 0.0
        for fn in (np.cos, np.sin):
            waves = fn(phase)
            z[i : i + 1620] += np.einsum("it,it->t", waves, c @ waves)
    return z.reshape(len(starts), -1).std(axis=1, ddof=1)


def null(n, nc, khz):
    """Windows drawn uniformly in start time between 10^3 and 10^5 periods, in pairs 12 periods apart."""
    e, up, drive, nb = spectrum(n, nc, khz)
    c = coefficients(up, weights(nb, nc, nc))
    del up
    rng = np.random.default_rng([20261220, n, nc, khz])
    starts = np.sort(rng.uniform(EARLIEST, LATEST, PAIRS))
    first, second = local_sd(e, c, drive, starts), local_sd(e, c, drive, starts + LAG)
    early = local_sd(e, c, drive, np.array([1.0, 5.0, 9.0])) if (n, nc, khz) in PILOT else None
    both, ratio = np.r_[first, second], second / first
    out = dict(
        n=n, nc=nc, kHz=khz, pairs=PAIRS, range_periods=[EARLIEST, LATEST], lag_periods=LAG, rate=RATE,
        rms=float(np.sqrt(np.mean(both**2))),
        sd_quantiles={str(q): float(v) for q, v in zip(QUANTILES, np.quantile(both, QUANTILES))},
        log_sd_spread=float(np.log(both).std(ddof=1)),
        ratio_quantiles={str(q): float(v) for q, v in zip(QUANTILES, np.quantile(ratio, QUANTILES))},
        ratio_at_most_0p9=float((ratio <= 0.9).mean()),
        first=first.tolist(), second=second.tolist(),
    )
    if early is not None:
        out["pilot_sd_starts_1_5_9"] = early.tolist()
    return out


def chance(records, draws=20000):
    """Chance of meeting rules 1 to 3 with five independent stationary pairs."""
    rng = np.random.default_rng(20261220)
    out = {}
    for r in records:
        a, b = np.array(r["first"]) / r["rms"], np.array(r["second"]) / r["rms"]
        i = rng.integers(0, len(a), (draws, 5))
        ratio = b[i] / a[i]
        rule1 = np.exp(np.log(a[i]).mean(1)) >= 1.2
        rule23 = (np.exp(np.log(ratio).mean(1)) <= 0.9) & ((ratio < 1).sum(1) >= 4)
        out[f"n{r['n']}_{r['kHz']}"] = dict(rule1=float(rule1.mean()), rules2_3=float(rule23.mean()),
                                            rules1_3=float((rule1 & rule23).mean()))
    return out


def cut7(khz):
    """Low support 6 and full support 7 in the cutoff-7 Hamiltonian, with the frozen evaluation."""
    e, up, drive, nb = spectrum(4, CUT7, khz)
    boxes = {label: dict(nc=CUT7, support=s, **run.evaluate(e, up, weights(nb, CUT7, s), drive))
             for label, s in (("bridge7", CUTS[4][1]), ("high7", CUT7))}
    return dict(n=4, kHz=khz, drive_MHz=drive, nbar=nb, rate=max(RATES), boxes=boxes)


def write(path, result):
    for stem in NOTES:
        subprocess.run([sys.executable, "-I", ROOT / "tools/verify_notes.py", stem], check=True)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise FileExistsError(path)
    started, clock = datetime.now(timezone.utc).isoformat(), time.perf_counter()
    record = dict(
        revision=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        note_sha256={s: sha256((ROOT / "notes" / (s + ".md")).read_bytes()).hexdigest() for s in NOTES},
        started_utc=started, **result(), python=platform.python_version(), numpy=np.__version__,
        scipy=scipy.__version__, machine=platform.machine(), system=platform.system(),
        threads={k: os.environ.get(k) for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")},
    )
    record["elapsed_s"] = time.perf_counter() - clock
    with path.open("x", encoding="utf-8") as f:
        f.write(json.dumps(record, indent=1, allow_nan=False) + "\n")
    print(path.name, sha256(path.read_bytes()).hexdigest(), f"{record['elapsed_s']:.0f} s")


def table(folder):
    """Place the scored windows in each setting's own stationary scatter and rescore cutoff 7."""
    scored = score.score(folder / "runs")["cases"]["primary"]["rows"]
    out = dict(null={}, cut7={})
    for n, (_, hi) in CUTS.items():
        for d in KHZ:
            r = json.loads((folder / "null" / f"n{n}_{d}.json").read_bytes())
            if (r["n"], r["nc"], r["kHz"]) != (n, hi, d):
                raise ValueError("Wrong null record")
            row, ref = scored[n][d], scored[n][d]["reference"]
            both = np.r_[r["first"], r["second"]]
            ratio = np.array(r["second"]) / np.array(r["first"])
            sd = {a: row["local"][str(a)]["sd"] for a in STARTS}
            out["null"][f"n{n}_{d}"] = dict(
                rms_over_reference=r["rms"] / ref,
                R_quantiles={q: v / ref for q, v in r["sd_quantiles"].items()},
                above_97p5=[a for a in STARTS if sd[a] > r["sd_quantiles"]["0.975"]],
                below_2p5=[a for a in STARTS if sd[a] < r["sd_quantiles"]["0.025"]],
                upper_tail={str(a): float((both >= sd[a]).mean()) for a in STARTS},
                ratio_21_over_9=sd[21] / sd[9],
                stationary_ratio_at_most_observed=float((ratio <= sd[21] / sd[9]).mean()),
                ratio_at_most_0p9=r["ratio_at_most_0p9"],
            )
    rows = {}
    for label in ("bridge7", "high7"):
        rows[label] = {}
        for d in KHZ:
            r = json.loads((folder / "cut7" / f"n4_{d}.json").read_bytes())
            if (r["n"], r["kHz"], r["boxes"][label]["nc"]) != (4, d, CUT7):
                raise ValueError("Wrong cutoff-7 record")
            rows[label][d] = score.reduce_box(r["boxes"][label], 20, "central")
        out["cut7"][label] = dict(
            summary=score.assess(rows[label]),
            local_sd_change={str(d): {str(a): rows[label][d]["local"][str(a)]["sd"]
                             / scored[4][d]["local"][str(a)]["sd"] - 1 for a in STARTS} for d in KHZ},
            reference_change={str(d): rows[label][d]["reference"] / scored[4][d]["reference"] - 1 for d in KHZ},
            R={str(d): {str(a): rows[label][d]["local"][str(a)]["over_stationary"] for a in STARTS} for d in KHZ},
        )
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("pilot")
    p = sub.add_parser("null")
    p.add_argument("out", type=Path)
    p.add_argument("n", type=int, choices=CUTS)
    p.add_argument("khz", type=int, choices=KHZ)
    p = sub.add_parser("cut7")
    p.add_argument("out", type=Path)
    p.add_argument("khz", type=int, choices=KHZ)
    sub.add_parser("table").add_argument("folder", type=Path)
    args = parser.parse_args()
    if args.command == "pilot":
        records = [null(*setting) for setting in PILOT]
        print(json.dumps(dict(records=records, chance=chance(records)), indent=1, allow_nan=False))
    elif args.command == "null":
        write(args.out / f"n{args.n}_{args.khz}.json", lambda: null(args.n, CUTS[args.n][1], args.khz))
    elif args.command == "cut7":
        write(args.out / f"n4_{args.khz}.json", lambda: cut7(args.khz))
    else:
        print(json.dumps(table(args.folder), indent=1, allow_nan=False))


if __name__ == "__main__":
    main()
