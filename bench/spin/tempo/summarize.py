# SPDX-License-Identifier: MIT
"""Distinguish a TEMPO prefix from a complete PT, check both on a short window."""
import json
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]/"numerics"))
from clos_ed import evolve

REF = HERE.parent/"reference/stage0.json"
NAMES = ("zero","plus","minus")


def read(p):
    data = json.loads(p.read_text())
    for name, pin in data["inputs_sha256"].items():
        file = REF if name == REF.name else HERE/name
        if sha256(file.read_bytes()).hexdigest() != pin:
            raise ValueError(f"{name} fingerprint changed")
    if data["status"] == "started":
        status = next((f for f in (p.with_suffix(".exit.json"),
                                    p.with_suffix(".guard.json")) if f.exists()), None)
        if status is None:
            raise RuntimeError(f"Unfinished record {p.name}")
        info = json.loads(status.read_text())
        if not info["exit_code"] or not data["progress"]:
            raise ValueError(f"Invalid interrupted state {p.name}")
        data["status"] = "interrupted_checkpoint"
        data["reason"] = info.get("reason", "exit 137")
        data["exit"] = info
        data["seconds"] = data["progress"][-1][3]
        data["peak_MiB"] = data["progress"][-1][2]
    return data


def distance(pred, ref):
    diff = np.subtract(pred,ref)
    return dict(max_abs=float(max(abs(diff))), rms=float(np.mean(diff**2)**0.5))


def summary():
    ref = json.loads(REF.read_text())
    x = np.asarray(ref["x"])
    result = {"long":{}, "short":{}}
    for path in sorted(HERE.glob("*.json")):
        if path.name=="summary.json" or path.name.endswith((".exit.json",".guard.json")):
            continue
        r = read(path)
        key = r["case"]
        row = dict(status=r["status"], reason=r.get("reason"),
                   last_step=r["progress"][-1][0], target=r["full_steps"],
                   peak_bond=r["peak_bond"], seconds=r["seconds"], peak_MiB=r["peak_MiB"])
        if "exit" in r:
            row["exit"] = r["exit"]
        if r["method"] == "direct":
            values = np.asarray(r["traces"][key]["z"])
            grid = np.arange(len(values))*r["dt_us"]*ref["drive_MHz"]
            common = x[x<=grid[-1]]
            z = np.interp(common, grid, values)
            row.update(last_x=float(grid[-1]), common_samples=len(common),
                       residuals=(z-ref[key][:len(common)]).tolist(),
                       **distance(z,ref[key][:len(common)]))
        result["long"][path.name] = row
    for step, power in (("04",6),("02",6),("01",6),("01",7),("01",8)):
        label=f"{step}_{power}"
        pt = read(HERE / "short" / f"pt_zero_{label}.json")
        if pt["status"]!="diagnostic":
            raise ValueError("Missing complete short PT")
        row={}
        for case in NAMES:
            direct = read(HERE / "short" / f"direct_{case}_{label}.json")
            assert direct["status"]=="diagnostic"
            times = np.arange(pt["requested_steps"]+1)*pt["dt_us"]
            grid = ref["drive_MHz"]*times
            assert grid[-1]>=0.3 and pt["dt_us"]==direct["dt_us"]
            target, _ = evolve(1,22,[ref["mode_MHz"]],ref["eta"],ref["drive_MHz"],
                               ref["detuning_MHz"][case],ref["nbar"],times)
            a,b = (np.asarray(r["traces"][case]["z"]) for r in (direct,pt))
            item = {"direct_vs_pt": distance(a,b)}
            for key, y in (("direct",a),("pt",b)):
                z = np.interp(x[:4],grid,y)
                item[key] = dict(mesh=distance(y,target),
                                 four_points=distance(z,ref[case][:4]),
                                 residuals=(z-ref[case][:4]).tolist())
            row[case] = item
        result["short"][label] = row
    return result


if __name__ == "__main__":
    print(json.dumps(summary(), indent=1, allow_nan=False))
