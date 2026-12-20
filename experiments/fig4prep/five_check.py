# SPDX-License-Identifier: MIT
"""Retrospective check of the conditional SD forecast using existing traces only."""
from hashlib import sha256
import json
from math import exp, isclose, prod, sqrt
from pathlib import Path
from statistics import fmean, stdev
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "bench/methods"))
from cap96_records import RESULTS, compare


def forecast_range(frozen, horizon):
    """Image of the original gain envelope, without refitting or uncertainty claims."""
    fit = frozen["models"][horizon]["both"]
    five = frozen["five"]
    section = five[horizon]

    def model(gain):
        return exp(fit["a"]) * five["B_full"]**(-fit["b"]) * gain**(-fit["g"])

    centre = model(section["G_centre"])
    if not isclose(centre, section["sd_at_centre"], rel_tol=1e-12):
        raise ValueError("Original SD centre does not reproduce")
    return dict(sd_at_centre=centre, sd_over_gain_range=sorted(map(model, section["G_range"])))


def check():
    frozen = json.loads((ROOT / "results/fig4prep/frozen.json").read_bytes())
    five = frozen["five"]
    source = (ROOT / RESULTS / "n5.json").read_bytes()
    record = json.loads(source)
    runs = compare(5)  # verifies archived MPS inputs, original paths and sampling grid
    ref = record["runs"]["typical_converged"]
    means = record["parameters"]["nbar"]
    mass = prod(1 - (m/(1+m))**(c+1) for m, c in zip(means, ref["cutoffs"], strict=True))
    if (means != five["nbar"] or not isclose(ref["retained"], mass, rel_tol=1e-12)
            or not isclose(prod(1+2*m for m in means), five["B_full"], rel_tol=1e-12)
            or 0 in five["kHz"]):
        raise ValueError("Check preparation or detuning scope")
    traces = {}
    for key in ("spin96", "phase96"):
        raw = mass * runs["sample_sd"][key]
        # If all old points are retained, their centred sum of squares cannot decrease.
        traces[key] = dict(sd_box=runs["sample_sd"][key], sd_raw=raw,
                           nested_20_min_sd_raw=raw*sqrt(120/240))

    for seed in (7, 8):
        ensemble = json.loads((ROOT / RESULTS / "phases" / f"n5_s{seed}.json").read_bytes())
        columns = ensemble["sz_time_by_column"]
        if (ensemble["source_sha256"] != sha256(source).hexdigest()
                or ensemble["periods"] != record["periods"] or ensemble["seed"] != seed
                or ensemble["cutoffs"] != ref["cutoffs"] or ensemble["ions"] != 5
                or len(columns) != 131 or any(len(row) != 16 for row in columns)):
            raise ValueError("Unexpected phase record")
        sd = stdev(fmean(row) for row in columns[10:])
        traces[f"phase_mean_seed_{seed}"] = dict(sd_box=sd, sd_raw=mass*sd)

    return dict(conditional_model={t: forecast_range(frozen, t) for t in ("inf","12")},
                forecast_kHz=five["kHz"], archived_kHz=0, intervals_per_period=10,
                periods=[1, 13], sample_count=121, ddof=1, cutoffs=ref["cutoffs"],
                retained_mass=mass, traces=traces)


if __name__ == "__main__":
    print(json.dumps(check(), indent=1, allow_nan=False))
