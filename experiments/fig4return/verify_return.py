# SPDX-License-Identifier: MIT
"""Replay the four-ion cutoff scores without importing the solver or scorer.

Check the saved spectral summaries, thermal weights and lag curves. The
individual spectra and component purities require a numerical rerun.
"""
from datetime import datetime, timezone
from hashlib import sha256
import json
from math import fsum, isclose, prod
import os
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[2]
BASE = "results/fig4time/score.json"
DATA = "results/fig4return"
PLAN = "2026-12-20-fig4-return-plan"
INPUTS = (BASE, f"notes/{PLAN}.md", "experiments/fig4return/return_ed.py",
          "experiments/fig4return/study.py", "experiments/fig4time/fig4_ed.py",
          "numerics/chain.py", "numerics/clos_ed.py", "bench/methods/propagators.py")
DETUNINGS = (0., .2, .5, .7, .8, 1., 1.2, 1.4, 1.6)
TIMES = ("6", "12", "24", "inf")
KINDS = ("component", "mixed")
LIMIT = .005


def check(actual, expected, label):
    if isinstance(expected, dict) and isinstance(actual, dict) and actual.keys() == expected.keys():
        for key in expected:
            check(actual[key], expected[key], f"{label}/{key}")
    elif isinstance(expected, list) and isinstance(actual, list) and len(actual) == len(expected):
        for i, item in enumerate(expected):
            check(actual[i], item, f"{label}/{i}")
    elif type(expected) is float and type(actual) in (float, int):
        if not isclose(actual, expected, rel_tol=2e-11, abs_tol=2e-13):
            raise ValueError(f"{label} got {actual}, expected {expected}")
    elif type(actual) is not type(expected) or actual != expected:
        raise ValueError(f"{label} differs from the independent reconstruction")


def digest(name):
    return sha256((ROOT / name).read_bytes()).hexdigest()


def thermal(nc):
    """Ordinary probability mass and normalised purity of the truncated product."""
    modes = [[(1-q)*q**j for j in range(nc+1)] for q in (7/17, .5, .5, .5)]
    mass = prod(fsum(p) for p in modes)
    return mass, prod(fsum(x*x for x in p) for p in modes) / mass**2


def bounds(values, size, support, label):
    floors = dict(component=1., mixed=1/thermal(support)[1])
    for kind in KINDS:
        for t, pair in values.items():
            upper = size if t.startswith("inf") else values["inf"][kind]
            if not floors[kind]-1e-9 <= pair[kind] <= upper+1e-9:
                raise ValueError(f"{label} invalid {kind} dimension at {t}")


def issued_at():
    """Compare reported run times with the receipt authenticated by verify_notes.py."""
    path = ROOT / "notes/timestamps" / (PLAN + ".tsr")
    info = subprocess.check_output(["openssl", "ts", "-reply", "-in", path, "-text"],
                                   env=dict(os.environ, LC_ALL="C"), text=True)
    date, = re.findall(r"^Time stamp: (.+) GMT$", info, re.M)
    return datetime.strptime(date, "%b %d %H:%M:%S %Y").replace(tzinfo=timezone.utc)


def check_run(doc, inputs, det, nc, label, issued):
    r = doc["result"]
    size = 2 * (nc+1)**4
    mass, purity = thermal(nc)
    check([r["n"], r["nc"], r["detuning_MHz"], r["dimension"], r["retained"]],
          [4, nc, det, size, mass], label)
    if nc <= 6:
        check([w["length"] for w in r["windows"]], [6, 12, 24], label)
        values = {str(w["length"]): {k: w["d_"+k] for k in KINDS} for w in r["windows"]}
        values["inf"] = {k: r["d_"+k+"_inf"] for k in KINDS}
        bounds(values, size, nc, label)
        return values, None

    check(doc["input_sha256"], inputs, label)
    if not (re.fullmatch("[0-9a-f]{40}", doc["revision"])
            and datetime.fromisoformat(doc["started_utc"]) > issued
            and 0 < doc["elapsed_s"] < float("inf")):
        raise ValueError(f"{label} invalid run metadata")
    check(r["restricted_retained"], thermal(nc-1)[0], label)
    check([r["drive_MHz"], r["nbar"], r["tol_MHz"]], [1.37, [.7, 1., 1., 1.], 1e-10], label)
    # The same four-ion geometry was used for every archived and new box.
    reference = json.loads((ROOT / "results/fig4time/runs/n4_det0.00_nc6.json").read_bytes())["result"]
    for key in ("omega_MHz", "eta"):
        check(r[key], reference[key], f"{label}/{key}")
    groups = r["energy_groups"]
    if not 1 <= groups["inf_coarse"] <= groups["inf"] <= groups["inf_fine"] <= size:
        raise ValueError(f"{label} invalid energy grouping")
    native, restricted = r["native"], r["restricted"]
    bounds(native, size, nc, label)
    bounds(restricted, size, nc-1, label)
    for values in native, restricted:
        for kind in KINDS:
            # Coalescing adjacent energies can only increase purity.
            total = values["inf"][kind]
            if not values["inf_coarse"][kind]-1e-9 <= total <= values["inf_fine"][kind]+1e-9:
                raise ValueError(f"{label} inconsistent energy grouping at infinity")
    c = thermal(nc-1)[0]/mass
    for t in TIMES + ("inf_fine", "inf_coarse"):
        # The added thermal shell is a convex mixture with weight 1-c.
        # Its component dimension lies in [1, size]. For mixed purity the
        # cross term is non-negative and the shell purity is at least 1/size.
        tail = (native[t]["component"] - c*restricted[t]["component"])/(1-c)
        if not 1-1e-8 <= tail <= size+1e-8:
            raise ValueError(f"{label} invalid shell dimension at {t}")
        if 1/native[t]["mixed"] + 1e-12 < c*c/restricted[t]["mixed"] + (1-c)**2/size:
            raise ValueError(f"{label} invalid mixed overlap at {t}")

    for k, initial in (("component", 1.), ("mixed", purity)):
        lag = r["returns"][k]
        check(len(lag), 241, label)
        check(lag[0], initial, label)
        if not all(-1e-10 <= v <= initial+1e-10 for v in lag):
            raise ValueError(f"{label} out-of-range {k} return")
        # A discrete time average over m consecutive samples has spectral
        # kernel sin²(mx)/(m sin x)² >= sinc²(mx). For the component curve
        # Jensen gives E[1/Q] >= 1/E[Q]. This is a bound, not a quadrature fit.
        for t in TIMES[:-1]:
            m = 10*int(t)
            q = (m*lag[0] + 2*fsum((m-j)*lag[j] for j in range(1, m))) / m**2
            if q*native[t][k] < 1-1e-9:
                raise ValueError(f"{label} inconsistent {k} lag curve at {t}")
    return native, restricted


def main():
    inputs = {path: digest(path) for path in INPUTS}
    check(inputs[BASE], "51fc5e007fc46cf9b174135d17043cabd8820844571840f612e8621ade3cddd8", BASE)
    archive = json.loads((ROOT / BASE).read_bytes())["records"]
    issued = issued_at()
    files, rows, passed = {}, [], {}
    for det in DETUNINGS:
        for nc in (5, 6, 7, 8):
            name = f"n4_det{det:.2f}_nc{nc}.json"
            directory = "results/fig4time" if nc < 7 else DATA
            path = f"{directory}/runs/{name}"
            files[path] = digest(path)
            if nc < 7:
                check(files[path], archive[name], path)
            doc = json.loads((ROOT / path).read_bytes())
            high, restricted = check_run(doc, inputs, det, nc, path, issued)
            if nc > 5:
                ratio = (thermal(nc-1)[0]/thermal(nc)[0])**2
                for t in TIMES:
                    for k in KINDS:
                        a, b = low[t][k], high[t][k]
                        change = 1 - a/b
                        ok = abs(b-a) <= LIMIT*b
                        passed[det, nc, t, k] = ok
                        rows.append({"detuning_MHz": det, "nc": nc, "duration": t, "kind": k,
                                     "low": a, "high": b, "change": change, "pass": ok,
                                     "evolution": (restricted[t][k]-a)/b if restricted else None,
                                     "ensemble": 1-restricted[t][k]/b if restricted else None,
                                     "norm_only": 1-ratio if k == "mixed" else None,
                                     "raw_ratio_minus_one": ratio/(a/b)-1 if k == "mixed" else None,
                                     "stable": (ok and passed[det, 7, t, k]) if nc == 8 else None})
            low = high

    summary = []
    for nc in (6, 7, 8):
        for t in TIMES:
            for k in KINDS:
                cell = [r for r in rows if (r["nc"], r["duration"], r["kind"]) == (nc, t, k)]
                summary.append(dict(nc=nc, duration=t, kind=k, passed=sum(r["pass"] for r in cell),
                                    max_abs=max(abs(r["change"]) for r in cell),
                                    stable=sum(r["stable"] for r in cell) if nc == 8 else None))
    check(sorted(str(p.relative_to(ROOT)) for p in (ROOT / DATA / "runs").glob("*.json")),
          sorted(path for path in files if path.startswith(DATA+"/")), "saved runs")
    score = json.loads((ROOT / DATA / "score.json").read_bytes())
    for key, expected in dict(files=files, limit=LIMIT, rows=rows, summary=summary).items():
        check(score[key], expected, key)
    print("Verified 18 baseline and 18 larger-box records, 216 comparisons and 24 summaries.")


if __name__ == "__main__":
    main()
