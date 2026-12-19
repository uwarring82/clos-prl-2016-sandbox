# SPDX-License-Identifier: MIT
"""Replay the numerical N=1 Fig. 2 trace. Print a JSON record to stdout.

Run from the repository root with python -I experiments/fig2_archive.py.
This retrospective diagnostic never fits parameters or reads measured points.
The inferred settings describe this file. The published run remains unidentified.
"""
from datetime import datetime, timezone
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import platform
import subprocess
import sys
import time

import numpy as np
import scipy
from scipy.linalg import eigh, expm

HERE = Path(__file__).resolve()
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "numerics"))
import clos_ed

PARAMS = ROOT / "numerics/params/fig2_N1_dense.json"
TRACE = PARAMS.parent / "ref/1ion_wz0_num_nc20.dat"
PARAMS_SHA = "84f7c976f79ede221f8309a31d2f93c7b7e1e1b8afe04e350d39e61200b3c994"
TRACE_SHA = "bf952864249c42cf0f3d69272d920988c2b27fb09a88ca6f20710152db58ea3d"
LEGACY = ("https://github.com/uwarring82/iontrap-dynamics/blob/"
          "b7f1d7bea783d98119781ff2966b3939f9958346/"
          "legacy/clos%202016%20prl/sbevol_2015_01.m")
ATOL = 1e-10


def checked_bytes(path, expected):
    data = path.read_bytes().replace(b"\r\n", b"\n")
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"Unexpected SHA-256 for {path.name}")
    return data


def source_revision(files):
    """Report a commit only if its tracked inputs match the working copy."""
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=ROOT, text=True,
                                       stderr=subprocess.DEVNULL).strip()
    try:
        if not git("status", "--porcelain", "--", *files):
            git("ls-files", "--error-unmatch", "--", *files)
            return git("rev-parse", "HEAD")
    except (OSError, subprocess.CalledProcessError):
        pass
    return None


def legacy_eta(axial_mhz):
    # sbevol_2015_01.m lines 56, 188–199. Preserve the historical rounding.
    wavelength = 279.65e-9 / np.sqrt(2)
    mass = 25 * 1.66e-27
    omega = 2 * np.pi * axial_mhz * 1e6
    return (2 * np.pi / wavelength) * np.sqrt(1.05457173e-34 / (2 * mass * omega))


def finite_trace(times_us, axial, rabi, nbar, eta, nc, *, direct=False):
    """Directly exponentiate the finite oscillator. Initial spin has sigma_z=+1."""
    d = nc + 1
    a = np.diag(np.sqrt(np.arange(1, d)), k=1)
    flip = (rabi / 2) * expm(1j * eta * (a + a.T))
    levels = axial * np.diag(np.arange(d))
    h_mhz = np.block([[levels, flip], [flip.conj().T, levels]])
    p = (nbar / (1 + nbar)) ** np.arange(d)
    p /= p.sum()

    if direct:
        # Same Hamiltonian, separate propagation and observable calculation.
        rho = np.diag(np.r_[p, np.zeros(d)])
        sz = np.diag(np.r_[np.ones(d), -np.ones(d)])
        values = []
        for t in times_us:
            u = expm(-2j * np.pi * t * h_mhz)
            values.append(np.trace(sz @ u @ rho @ u.conj().T).real)
        return np.array(values)

    energy, v = eigh(h_mhz)
    phases = np.exp(-2j * np.pi * times_us[:, None] * energy)
    down = (v[d:, :] * phases[:, None, :]) @ v[:d, :].conj().T
    return 1 - 2 * (np.sum(np.abs(down) ** 2, axis=1) @ p)


def run():
    start = datetime.now(timezone.utc).isoformat()
    clock = time.perf_counter()
    p = json.loads(checked_bytes(PARAMS, PARAMS_SHA))
    x, ref = np.loadtxt(BytesIO(checked_bytes(TRACE, TRACE_SHA))).T
    np.testing.assert_allclose(x, np.arange(201) * 0.0735, rtol=0, atol=1e-14)
    axial = p["w"][0]
    eta = legacy_eta(axial)
    candidate = (0.735, 0.75, eta)
    cases = [
        ("baseline", p["Om"], p["nbar"], p["eta1"], p["nc"], "projected"),
        ("rabi_only", 0.735, p["nbar"], p["eta1"], 20, "projected"),
        ("rabi_and_nbar", 0.735, 0.75, p["eta1"], 20, "projected"),
        ("projected_20", *candidate, 20, "projected"),
        ("finite_20", *candidate, 20, "finite"),
        ("projected_10", *candidate, 10, "projected"),
        ("finite_10", *candidate, 10, "finite"),
    ]
    rows = {}
    for key, rabi, nbar, ld, nc, boundary in cases:
        t = x / rabi
        if boundary == "projected":
            sz, _ = clos_ed.evolve(1, nc, [axial], ld, rabi, 0., nbar, t)
        else:
            sz = finite_trace(t, axial, rabi, nbar, ld, nc)
        diff = sz - ref
        rows[key] = dict(rabi_MHz=rabi, nbar=nbar, eta=ld, nc=nc,
                         displacement=boundary, rms=float(np.sqrt(np.mean(diff**2))),
                         max_abs=float(np.max(abs(diff))))
        if key == "finite_10":
            direct = finite_trace(t, axial, rabi, nbar, ld, nc, direct=True)
            for curve in (sz, direct):
                np.testing.assert_allclose(curve, ref, rtol=0, atol=ATOL)
            cross = dict(case=key, propagator="expm and density trace",
                         rms_vs_archive=float(np.sqrt(np.mean((direct-ref)**2))),
                         max_abs_vs_ed=float(np.max(abs(direct-sz))))
    files = [HERE, Path(clos_ed.__file__), PARAMS, TRACE]
    hashes = {f.relative_to(ROOT).as_posix(): sha256(f.read_bytes().replace(
              b"\r\n", b"\n")).hexdigest() for f in files}
    return dict(
        title="Clos et al. Fig. 2 archive replay, N=1, zero detuning",
        paper="https://doi.org/10.1103/PhysRevLett.117.170401",
        issue="https://github.com/uwarring82/clos-prl-2016-sandbox/issues/1",
        legacy_source=LEGACY, result_license="CC-BY-4.0", code_license="MIT",
        command="python -I experiments/fig2_archive.py",
        git_commit=source_revision(list(hashes)), sha256_lf=hashes,
        started_utc=start, elapsed_s=time.perf_counter()-clock,
        versions=dict(python=platform.python_version(), numpy=np.__version__,
                      scipy=scipy.__version__, os=platform.system(), arch=platform.machine()),
        grid=dict(points=len(x), start=0, step=0.0735, stop=14.7,
                  assumption="t_us = x / rabi_MHz"),
        observable="sigma_z, initial +1, dimensionless, normalized truncated thermal state",
        axial_MHz=axial, detuning_MHz=0, N=1, projected_extra_levels=30,
        inference="Retrospective rabi_MHz, nbar and nc. Published run unresolved.",
        archive_tolerance_abs=ATOL, cases=rows, cross_check=cross,
    )


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
