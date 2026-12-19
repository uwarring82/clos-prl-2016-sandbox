"""Recompute an explorer run with SciPy and embed it in a new offline HTML.

    python -I explorer/highcut.py three.html --input run.json --nc 11 --steps 261
    python -I explorer/highcut.py --self-test

Without an input, use the three-ion Table III model with Table II cutoff 11.
At that cutoff each dense complex matrix occupies 182 MiB. Allow several GiB
of free memory and substantial runtime. Start with a sparse grid for a check.
"""

import argparse
import json
from pathlib import Path
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build import build
from presets import preset
from reference import reference

START = '<script id="data" type="application/json">'


def configuration(source=None, nc=None, steps=None):
    """Only reuse model parameters. Recompute even if the export has cached frames."""
    if source is None:
        source = dict(preset(3), nc=11)
    if not isinstance(source, dict):
        raise ValueError("expected a run or model object")
    src = source.get("config", source)
    if not isinstance(src, dict) or set(src) != set(preset(3)):
        raise ValueError("expected the explorer's model keys")
    cfg = {key: src[key] for key in preset(3)}
    if nc is not None:
        cfg["nc"] = nc
    if steps is not None:
        cfg["steps"] = steps

    def check(key, low, high, *, vector=False, integer=False):
        values = cfg[key] if vector else [cfg[key]]
        if not isinstance(values, list) or len(values) != (cfg["N"] if vector else 1):
            raise ValueError(f"{key} must supply one value per mode")
        for value in values:
            if type(value) not in ((int,) if integer else (int, float)) or not low <= value <= high:
                raise ValueError(f"{key} must be in [{low}, {high}]")

    check("N", 1, 3, integer=True)
    check("nc", 1, {1: 50, 2: 20, 3: 11}[cfg["N"]], integer=True)
    check("steps", 2, 2001, integer=True)
    check("spin", -1, 1, integer=True)
    if cfg["spin"] == 0:
        raise ValueError("spin must be +1 or -1")
    check("drive", 0.01, 10)
    check("det", -10, 10)
    check("cycles", 0.05, 100)
    check("omega", 0.001, 20, vector=True)
    check("eta", -2, 2, vector=True)
    check("nbar", 0, 20, vector=True)
    return cfg


def render(config):
    html = build()
    if html.count(START) != 1:
        raise ValueError("expected one inline data block")
    begin = html.index(START) + len(START)
    end = html.index("</script>", begin)
    data = json.loads(html[begin:end])
    data["extra"] = dict(config=config, **reference(config, range(config["steps"]), with_entanglement=True))
    block = json.dumps(data, allow_nan=False, separators=(",", ":")).replace("<", r"\u003c")
    return html[:begin] + block + html[end:]


def self_test():
    assert configuration()["nc"] == 11
    for n in (1, 2, 3):
        src = {"config": dict(preset(n), det=-0.2, spin=-1), "frames": [None]}
        cfg = configuration(src, nc=1, steps=3)
        html = render(cfg)
        data = json.loads(html.split(START)[1].split("</script>")[0])
        extra = data["extra"]
        assert [p["config"] for p in data["presets"]] == [preset(j) for j in (1, 2, 3)]
        assert extra["config"] == cfg and cfg["det"] == -0.2
        assert len(extra["frames"]) == 3 and abs(extra["frames"][0]["z"] + 1) < 1e-10
        assert all(0 <= f["ef"][0] <= f["ef"][1] <= 1 and len(f["ln"]) == n*(n+1)//2
                   and 0 <= f["lnAll"] <= 1+1e-10 for f in extra["frames"])
        assert abs(extra["frames"][-1]["t"] - cfg["cycles"]/cfg["drive"]) < 1e-10
    for invalid in (dict(preset(3), nc=12), dict(preset(2), eta=[0.1]),
                    dict(preset(1), det="</script>")):
        try:
            configuration(invalid)
        except ValueError:
            continue
        raise AssertionError("invalid input accepted")
    print("Three tiny runs and input checks passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", type=Path, help="new .html file")
    parser.add_argument("--input", type=Path, help="exported Run JSON or bare model JSON")
    parser.add_argument("--nc", type=int, help="override inclusive Fock cutoff")
    parser.add_argument("--steps", type=int, help="override number of samples")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return
    if not args.output or args.output.suffix.lower() != ".html" or args.output.exists():
        parser.error("supply a new HTML output path")
    try:
        source = json.loads(args.input.read_text(encoding="utf-8")) if args.input else None
        cfg = configuration(source, args.nc, args.steps)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    dimension = 2 * (1 + cfg["nc"]) ** cfg["N"]
    print(f"Computing {cfg['steps']} samples in dimension {dimension}", flush=True)
    start = time.perf_counter()
    html = render(cfg)
    with args.output.open("x", encoding="utf-8") as file:
        file.write(html)
    print(f"{args.output} · {time.perf_counter()-start:.2f} s")


if __name__ == "__main__":
    main()
