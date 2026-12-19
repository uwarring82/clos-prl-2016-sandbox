"""Build the offline single-file instrument with no runtime dependencies."""
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def read(name):
    return (HERE / name).read_text(encoding="utf-8").strip()


def build():
    app = read("shell.html")
    worker = "\n".join(read(name + ".js") for name in ("eigen", "hermitian", "solver", "worker"))
    presets = [json.loads(read(f"preset{n}.json")) for n in (1, 2, 3)]
    for n, preset in enumerate(presets, 1):
        extra = json.loads(read(f"entanglement{n}.json"))
        for frame, fields in zip(preset["frames"], extra, strict=True):
            if (set(fields) != {"ln", "lnAll", "ef"} or len(fields["ln"]) != len(frame["mi"])
                    or not 0 <= fields["ef"][0] <= fields["ef"][1] <= 1
                    or not 0 <= fields["lnAll"] <= 1 + 1e-10):
                raise ValueError(f"Invalid entanglement data for N={n}")
            frame.update(fields)
    checks = json.loads(read("entanglement-cutoff.json"))
    high, = [v for v in checks if v["config"] == dict(presets[2]["config"], nc=11)]
    high_check = {i: {"mode2": f["ln"][1], "joint": f["lnAll"]}
                  for i, f in zip(high["indices"], high["frames"], strict=True)}
    payload = {"presets": presets, "figure": json.loads(read("figure.json")),
               "highCheck": high_check}
    for key, value in (("STYLE", read("style.css")), ("WORKER", worker),
                       ("DATA", json.dumps(payload, allow_nan=False, separators=(",", ":"))),
                       ("APP", read("app.js"))):
        if "</script" in value.lower() or app.count("@@" + key + "@@") != 1:
            raise ValueError(f"Bad inline block {key}")
        app = app.replace("@@" + key + "@@", value)
    return app + "\n"


if __name__ == "__main__":
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "index.html"
    out.write_text(build(), encoding="utf-8")
    print(f"{out.name} · {out.stat().st_size} bytes")
