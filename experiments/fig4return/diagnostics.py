# SPDX-License-Identifier: MIT
"""Summarise the frozen sensitivity diagnostics using the stored records."""
import argparse
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2] / "results/fig4return"
KINDS = ("component", "mixed")


def diagnostics():
    score = json.loads((ROOT / "score.json").read_bytes())
    data = {}
    tolerance = []
    for path in sorted((ROOT / "runs").glob("*.json")):
        row = json.loads(path.read_bytes())["result"]
        det, nc = row["detuning_MHz"], row["nc"]
        data[det, nc] = row
        for model in ("native", "restricted"):
            d = row[model]
            for k in KINDS:
                for t in ("inf_fine", "inf_coarse"):
                    tolerance.append(dict(detuning_MHz=det, nc=nc, kind=k, preparation=model,
                                          variant=t, relative=abs(d[t][k]/d["inf"][k]-1)))
    detunings = sorted({d for d, _ in data})
    if len(detunings) != 9 or len(data) != 18:
        raise ValueError("Incomplete grid")
    lags = []
    for det in detunings:
        for k in KINDS:
            a, b = [data[det, nc]["returns"][k] for nc in (7, 8)]
            diff = [abs(y-x) for x, y in zip(a, b, strict=True)]
            peak = max(diff)
            lags.append(dict(detuning_MHz=det, kind=k, max_abs=peak,
                             lag_periods=diff.index(peak)/10))
    sizes = {str(nc): data[detunings[0], nc]["retained"] for nc in (7, 8)}
    effects = []
    for row in score["summary"]:
        if row["nc"] < 7:
            continue
        keys = ("nc", "kind", "duration")
        points = [r for r in score["rows"] if all(row[k] == r[k] for k in keys)]
        item = {k: row[k] for k in keys}
        for field in ("evolution", "ensemble", "change"):
            changes = [r[field] for r in points]
            item[field] = [min(changes), max(changes)]
        item["opposite_signs"] = sum(r["evolution"]*r["ensemble"] < 0 for r in points)
        if row["kind"] == "mixed":
            item["norm_only"] = points[0]["norm_only"]
            item["max_abs_raw_ratio_minus_one"] = max(abs(r["raw_ratio_minus_one"]) for r in points)
        effects.append(item)
    return dict(retained=sizes, lag_peaks=lags, signed_ranges=effects,
                largest_tolerance_shift=max(tolerance, key=lambda x: x["relative"]))


def table():
    """One row per detuning, definition and duration. All D values are dimensionless."""
    rows = json.loads((ROOT / "score.json").read_bytes())["rows"]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["detuning_MHz", "definition", "duration_periods", "D5", "D6", "D7", "D8",
                     "change_5_6_pct", "change_6_7_pct", "change_7_8_pct",
                     "pass_6_7", "pass_7_8", "stable"])
    for det in sorted({r["detuning_MHz"] for r in rows}):
        for kind in KINDS:
            for t in ("6", "12", "24", "inf"):
                steps = [r for r in rows if (r["detuning_MHz"], r["kind"], r["duration"]) ==
                         (det, kind, t)]
                writer.writerow([det, kind, t, steps[0]["low"], *(r["high"] for r in steps),
                                 *(100*r["change"] for r in steps), steps[1]["pass"],
                                 steps[2]["pass"], steps[2]["stable"]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", action="store_true", help="Write the compact CSV instead")
    if parser.parse_args().table:
        table()
    else:
        print(json.dumps(diagnostics(), allow_nan=False, indent=1))
