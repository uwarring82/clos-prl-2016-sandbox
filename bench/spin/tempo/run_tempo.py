# SPDX-License-Identifier: MIT
"""One frozen stage-0 OQuPy run. Write a checkpoint after each sweep."""
import argparse
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import platform
import resource
import time

import numpy as np
import oqupy as oq
import scipy
import tensornetwork as tn

HERE = Path(__file__).resolve().parent
REF = HERE.parent / "reference" / "stage0.json"
DET = {"zero": 0.0, "plus": 0.7, "minus": -0.7}
NU, ETA, DRIVE, NBAR = 0.724, 0.54, 0.73, 0.8
W = 2*np.pi*NU
UP, DOWN = np.diag([1., 0.]), np.diag([0., 1.])
SZ = UP - DOWN
SX = np.array([[0., 1.], [1., 0.]])


def system(case):
    h = (DRIVE*SX + DET[case]*SZ)/2 + NU*ETA**2*DOWN
    return oq.System(2*np.pi*h)


def kernel(t):
    return (W*ETA)**2 * ((2*NBAR + 1)*np.cos(W*t) - 1j*np.sin(W*t))


class Line(oq.CustomCorrelations):
    """Undamped mode. Only the two integration domains used at full memory."""
    def __init__(self):
        super().__init__(kernel)

    def correlation_2d_integral(self, delta, time_1, time_2=None,
                               shape='square', **kwargs):
        a = W*delta
        if shape == 'square':
            return kernel(time_1) * (delta*np.sinc(a/(2*np.pi)))**2
        if shape == 'upper-triangle' and time_1 == 0:
            return ETA**2 * ((2*NBAR+1)*2*np.sin(a/2)**2 - 1j*(a-np.sin(a)))
        raise ValueError(f'Unexpected integration domain {shape} at {time_1}')


def check_integrals():
    ref, exact = oq.CustomCorrelations(kernel), Line()
    errors = []
    for dt in (0.04, 0.02, 0.01):
        for lag in (0, 1, 21, 444):
            args = dict(delta=dt, time_1=lag*dt, epsrel=1e-10,
                        shape="square" if lag else "upper-triangle")
            errors.append(abs(ref.correlation_2d_integral(**args) -
                              exact.correlation_2d_integral(**args)))
    assert max(errors) < 1e-12
    return float(max(errors))


def save(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
    tmp.replace(path)


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


class Limit(Exception):
    pass


def output(dynamics):
    rho = dynamics.states
    z = np.trace(rho@SZ, axis1=1, axis2=2)
    return dict(z=z.real.tolist(), trace_drift=float(max(abs(np.trace(
                rho, axis1=1, axis2=2)-1))), imaginary_z=float(max(abs(z.imag))))


def run(method, case, dt, eps, out, steps=None, rss_limit=1536, seconds=7200):
    if out.exists():
        raise FileExistsError(out)
    if method == "pt" and case != "zero":
        raise ValueError("PT builds one tensor for all detunings. Use zero.")
    resource.setrlimit(resource.RLIMIT_AS, ((rss_limit+1024)*2**20, resource.RLIM_INFINITY))
    quadrature = check_integrals()
    full = math.ceil((14.7 if case == "zero" else 13.0) / DRIVE / dt)
    if steps is None:
        steps = full
    if not 2 <= steps <= full:
        raise ValueError("invalid step count")
    end = (steps + 0.01)*dt
    pins = {f.name: sha256(f.read_bytes()).hexdigest() for f in
            (REF, HERE/"protocol.md", HERE/"requirements.txt", Path(__file__))}
    result = dict(method=method, case=case, dt_us=dt, epsrel=eps,
                  inputs_sha256=pins, full_steps=full, requested_steps=steps,
                  memory="full", unique=False, params=dict(nu=NU, eta=ETA,
                  drive=DRIVE, nbar=NBAR, detuning_MHz=DET), python=platform.python_version(),
                  oqupy=oq.__version__, numpy=np.__version__, scipy=scipy.__version__,
                  tensornetwork=tn.__version__, blas_threads=os.getenv("OPENBLAS_NUM_THREADS"),
                  rss_limit_MiB=rss_limit, wall_limit_s=seconds,
                  integral_max_error=quadrature, peak_bond=0,
                  progress_columns=["step","bond","peak_MiB","seconds"],
                  progress=[], status="started", traces={})
    start = time.perf_counter()
    bath = oq.Bath(DOWN, Line())
    params = oq.TempoParameters(dt=dt, epsrel=eps, dkmax=None)
    if method == "pt":
        obj = oq.PtTempo(bath=bath, start_time=0., end_time=end, parameters=params)
    else:
        obj = oq.Tempo(system(case), bath, params, UP, 0.)
    backend = obj._backend_instance
    advance = backend.compute_step

    def monitored():
        answer = advance()
        bond = max(backend._mps.bond_dimensions, default=1)
        result["peak_bond"] = max(result["peak_bond"], int(bond))
        t = time.perf_counter() - start
        peak = rss()
        result["progress"].append([int(backend.step), int(bond), peak, round(t, 5)])
        if method == "direct":
            result["traces"].setdefault(case, {"z":[1.]})["z"].append(
                float(np.trace(answer[1].reshape(2, 2) @ SZ).real))
        if backend.step % 5 == 0 or t > seconds or peak > rss_limit:
            save(out, result)
        if peak > rss_limit or t > seconds:
            raise Limit("rss" if peak > rss_limit else "time")
        return answer

    backend.compute_step = monitored
    try:
        if method == "pt":
            pt = obj.get_process_tensor(progress_type="silent")
            result["construction_s"] = time.perf_counter()-start
            result["evaluation_s"] = {}
            for k in DET:
                tick = time.perf_counter()
                dyn = oq.compute_dynamics(system(k), initial_state=UP, process_tensor=pt,
                                          progress_type="silent")
                result["traces"][k] = output(dyn)
                result["evaluation_s"][k] = time.perf_counter() - tick
        else:
            dyn = obj.compute(end, progress_type="silent")
            result["traces"][case] = output(dyn)
        assert all(len(tr["z"]) == steps+1 for tr in result["traces"].values())
        result["status"] = "complete" if full == steps else "diagnostic"
    except (Limit, MemoryError) as err:
        result["status"] = "resource_stop"
        result["reason"] = str(err) if isinstance(err, Limit) else "memory"
    result["seconds"] = time.perf_counter() - start
    result["peak_MiB"] = rss()
    save(out, result)
    print(result["status"], result["progress"][-1], result["peak_bond"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("method", choices=["direct","pt"])
    p.add_argument("case", choices=DET)
    p.add_argument("dt", type=float)
    p.add_argument("eps", type=float)
    p.add_argument("out", type=Path)
    p.add_argument("--steps", type=int)
    p.add_argument("--rss-limit", type=int, default=1536)
    p.add_argument("--seconds", type=float, default=7200)
    run(**vars(p.parse_args()))
