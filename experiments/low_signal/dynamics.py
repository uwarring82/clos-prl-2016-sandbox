# SPDX-License-Identifier: MIT
"""Same phase columns for spin, two-vector X and conditional Y, in raw thermal units."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import simpson

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE), str(ROOT / 'experiments/fig4time'), str(ROOT / 'bench/methods')]
import fig4_ed as ed
from propagators import thermal_weights
from replay_phases import RealFactors
import operators
import spin

CUTOFF = {2: 22, 3: 12, 4: 6}
DETUNINGS = (57, 257, 457, 657, 857)
INDICES = 20 * np.array(spin.STARTS)[:, None] + np.arange(81)
STEPS, INDEX = np.unique(INDICES, return_inverse=True)
INDEX = INDEX.reshape(INDICES.shape)
LAGS = np.arange(481) / 40


def archive(n, khz):
    raw = json.loads((ROOT / "results/relax/runs" / f"n{n}_{khz}.json").read_bytes())
    box = raw["boxes"]["high"]
    if (raw["n"], raw["kHz"], raw["rate"], box["nc"], box["support"]) != (n, khz, 40, CUTOFF[n], CUTOFF[n]):
        raise ValueError("Wrong ED reference")
    return np.array(box["trace"])[2 * (INDICES-20)], box


def restrict(grid, levels):
    """Last axis = draws. Select common occupations before flattening in C order."""
    if len(levels) != grid.ndim-1 or any(k > l or k < 1 for k, l in zip(levels, grid.shape)):
        raise ValueError("Invalid phase lattice")
    return grid[tuple(slice(k) for k in levels)].reshape(-1, grid.shape[-1])


def phases(n, khz, batch, role, draws, lattice, levels):
    """PCG64 in canonical draw-major order. Never key by propagation box or worker."""
    rng = np.random.Generator(np.random.PCG64([20261221, n, khz, batch, role]))
    uniform = np.moveaxis(rng.random((draws, *lattice)), 0, -1)
    return np.exp(2j * np.pi * restrict(uniform, levels))


def common_phases(n, khz, batch, role, draws, boxes):
    """For a future paired box check, fix all level counts before the first call."""
    if not boxes or any(len(levels) != n for levels in boxes):
        raise ValueError("Boxes must use the same physical mode order")
    lattice = tuple(map(max, zip(*boxes, strict=True)))
    return [phases(n, khz, batch, role, draws, lattice, levels) for levels in boxes]


def grid_integrals(overlap):
    """Lag is the leading dimension. Return 20 and 40 intervals per period."""
    return [simpson(2*(1-LAGS[::stride, None]/12)*overlap[::stride], dx=stride/480, axis=0)
            for stride in (2, 1)]


def spectral_spin(up, amplitudes, waves, mass):
    """Up-subspace projection, using real BLAS in blocks of sampled times."""
    m, d = up.shape
    r = amplitudes.shape[1]
    result = np.empty((len(waves), r))
    for j in range(0, len(waves), 16):
        block = waves[j:j+16]
        coeff = block.T[:, :, None] * amplitudes[:, None, :]
        real = np.ascontiguousarray(coeff).view(np.float64).reshape(d, -1)
        psi = (up @ real).reshape(m, len(block), 2*r)
        norm = np.einsum("ijk,ijk->jk", psi, psi).reshape(len(block), r, 2).sum(axis=2)
        result[j:j+len(block)] = 2*norm - mass
    return result


class Model:
    def __init__(self, n, khz):
        nc = CUTOFF[n]
        axial, drive, nb = ed.TABLE3[n]
        ratio, b = ed.modes(n)
        omega = axial * ratio
        eta = .54 * b * np.sqrt(omega[0] / omega)
        self.n, self.khz = n, khz
        self.model = RealFactors(omega, eta, drive, [nc]*n, wz=khz/1000)
        self.w = thermal_weights(nb, self.model.levels, renormalise=False)
        self.rootw = np.sqrt(self.w)[:, None]
        h = ed.hamiltonian(nc, omega, eta, drive, khz/1000)
        e, vectors = ed.eigh(h, overwrite_a=True, driver="evd")
        self.up = np.ascontiguousarray(vectors[:len(self.w)])
        del vectors, h
        self.ops = operators.operators(e, self.up, self.w, drive)
        self.exact = {k: operators.moments(v) for k, v in self.ops.items()}
        self.initial = float(self.w @ self.w)
        self.lag = np.exp((-2j*np.pi/drive)*np.outer(LAGS, e))
        self.waves = np.exp((-2j*np.pi/drive)*np.outer(STEPS/20, e))
        self.truth = None
        if khz in DETUNINGS:
            self.truth, box = archive(n, khz)
            np.testing.assert_allclose([self.w.sum(), self.initial, self.exact["continuous"][0]],
                                       [box["mass"], box["initial_purity"], box["Q"]["12"]],
                                       rtol=1e-9, atol=0)
            # Check target windows from the reconstructed Hamiltonian before sampling.
            rho = self.up.T @ (self.w[:, None]*self.up)
            c = 2*(self.up.T @ self.up)
            c.flat[::len(e)+1] -= 1
            c *= rho
            z = ed._spin_trace(e, c, STEPS / (20*drive))
            np.testing.assert_allclose(z[INDEX], self.truth, rtol=0, atol=1e-9)
        else:
            # Check the continuous trace against a separate spectral summation.
            rho = self.up.T @ (self.w[:, None]*self.up)
            ref = sum(np.sum((rho[i:i+256] * np.sinc((e[i:i+256,None]-e)*12/drive))**2)
                      for i in range(0, len(e), 256))
            np.testing.assert_allclose(self.exact["continuous"][0], ref, rtol=1e-9, atol=0)

    def evaluate(self, u, v, check=False):
        z, partner = self.rootw*u, self.rootw*v
        a, b = self.up.T @ z, self.up.T @ partner
        x = np.abs(self.lag @ (b.conj()*a))**2
        q = np.stack([*grid_integrals(x), operators.apply(self.ops['20'], u),
                      operators.apply(self.ops['40'], u)])
        record = {}
        if self.truth is not None or check:
            # The purity-only tier requests a spin check only on its first draw.
            width = len(u[0]) if self.truth is not None else 1
            sz = spectral_spin(self.up, a[:, :width], self.waves, self.w.sum())
            if self.truth is not None:
                record = spin.measure(sz[INDEX].transpose(0, 2, 1), self.truth, self.n)
        audit = self.validate(z[:, 0], partner[:, 0], a[:, 0], x[:, 0], q[:, 0], sz[:, 0]) if check else None
        return record, q, audit

    def validate(self, z, partner, a, x, q, spin_ed):
        """One matched Chebyshev propagation, including all lags and selected windows."""
        model = self.model
        state = np.zeros((2, len(z), 1), complex)
        state[0, :, 0] = z
        y = np.empty(481)
        xm = np.empty(481)
        trace = []
        drift = 0.
        for j in range(481 + 37*20):
            if j:
                state = model.step(state, 1/((40 if j <= 480 else 20)*model.Om), tol=1e-14)
            pop = np.abs(state[:, :, 0])**2
            drift = max(drift, abs(pop.sum()-self.w.sum()))
            if j <= 480:
                xm[j] = abs(np.vdot(partner, state[0, :, 0]))**2
                y[j] = self.w @ pop[0]
            if j % 2 == 0 or j > 480:
                trace.append(pop[0].sum() - pop[1].sum())
        projected = self.up @ (self.lag.T * a[:, None])
        y_ed = self.w @ (np.abs(projected)**2)
        direct = np.array([*grid_integrals(xm[:, None]), *grid_integrals(y[:, None])]).ravel()
        checks = dict(norm=float(drift), spin_max_abs=float(np.max(abs(np.asarray(trace)[STEPS]-spin_ed))),
                      lag_X_over_initial=float(np.max(abs(x-xm))/self.initial),
                      lag_Y_over_initial=float(np.max(abs(y-y_ed))/self.initial),
                      integrated_over_initial=float(np.max(abs(direct-q))/self.initial))
        if not np.isfinite(list(checks.values())).all() or max(checks.values()) > 1e-8:
            raise ArithmeticError(f"Propagation check failed {checks}")
        return checks
