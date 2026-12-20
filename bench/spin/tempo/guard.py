# SPDX-License-Identifier: MIT
"""Monitor the retry between PT sweeps as well as at sweep boundaries."""
import json
from pathlib import Path
import subprocess
import sys
import time

out = Path(sys.argv[1])
meta = out.with_suffix(".guard.json")
if out.exists() or meta.exists():
    raise FileExistsError(out)
cmd = [sys.executable,"-I",str(Path(__file__).with_name("run_tempo.py")),
       "pt","zero","0.04","1e-6",str(out),"--rss-limit","4096"]
p = subprocess.Popen(cmd)
t0 = time.perf_counter()
peak = 0.
reason = "exited"
min_available = 1e9
while p.poll() is None:
    try:
        lines = Path(f"/proc/{p.pid}/status").read_text().splitlines()
        rss = next((int(v.split()[1])/1024 for v in lines if v.startswith("VmRSS:")),0.)
    except (FileNotFoundError, ProcessLookupError):
        break
    lines = Path("/proc/meminfo").read_text().splitlines()
    available = next(int(v.split()[1])/1024 for v in lines if v.startswith("MemAvailable:"))
    peak = max(peak,rss)
    min_available = min(min_available,available)
    if rss > 3584 or available < 1750:
        reason = "rss" if rss > 3584 else "host RAM"
        p.terminate()
        break
    time.sleep(.2)
status = dict(exit_code=p.wait(), reason=reason, peak_sampled_MiB=peak,
              min_host_available_MiB=min_available, seconds=time.perf_counter()-t0,
              rss_stop_MiB=3584, available_floor_MiB=1750, polling_s=.2)
meta.write_text(json.dumps(status,indent=1)+"\n")
print(status)
