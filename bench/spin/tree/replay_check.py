# SPDX-License-Identifier: MIT
"""Same-host check of the 48 to 64 increment after a change of runner."""
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
import check1
from check import HERE, read, errors


def summarize():
    ref,pins = check1.check_inputs(3)
    records = {}
    out = {}
    for cap in (48,64):
        key = f"n3_zero_primary_{cap}_14-17-15_2"
        replay = read(HERE / "replay3" / (key+".json"))
        primary = read(HERE / "runs3" / (key+".json"))
        for row in (replay,primary):
            check1.check_row(key,row,3,ref,pins)
        records[cap] = replay
        out[str(cap)] = dict(vs_primary=errors(replay["z"],primary["z"],ref["x"]),
                             vs_ed=errors(replay["z"],ref["zero"],ref["x"]),
                             seconds=replay["seconds"], compiled_s=replay["compiled_s"])
    for k in ("julia","package","json","cpu","machine","threads","blas_threads","startup_flags"):
        if records[48]["environment"][k]!=records[64]["environment"][k]:
            raise ValueError(f"{k} differs in pair")
    out["cpu"] = records[64]["environment"]["cpu"]
    out["increment"] = errors(records[64]["z"],records[48]["z"],ref["x"])
    out["within_cap_tolerance"] = out["increment"]["max_abs"] <= 0.001
    return out


if __name__=="__main__":
    print(json.dumps(summarize(),indent=1,allow_nan=False))
