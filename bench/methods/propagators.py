# SPDX-License-Identifier: MIT
"""Matrix-free propagators for the Clos et al. (2016) spin–mode model.

Same Hamiltonian as numerics/clos_ed.py (ordinary MHz, microseconds):

    H/h = sum_j w_j n_j + wz/2 sz + Om/2 (s+ D + s- D^dag),  D = prod_j D_j,

with D_j the displacement exp(i eta_j (a_j + a_j^dag)) exponentiated on
nc_j + 30 levels and projected onto 0..nc_j, exactly as the pinned solver does.
Each mode may have its own cutoff nc_j. The Fock phase |n> -> i^n |n> makes
every D_j real; it is local, so spin populations are unchanged.

The state is never stored as a matrix. H acts through the Kronecker factors in
O(dim * sum_j (nc_j+1)) operations, so memory is a few state vectors.

Thermal averages:
  exact     -- sum over the product-Fock components with p_n > pcut,
               batched as columns (error bounded by the omitted weight);
  typical   -- R random-phase states sum_n sqrt(p_n) e^{i phi_n} |up, n>,
               an unbiased estimator of the same thermal trace.
Time stepping uses a Chebyshev expansion of exp(-iH dt) with spectral bounds
from the diagonal part and ||Om/2 D|| <= Om/2.
"""
from math import ceil
import sys
from pathlib import Path

import numpy as np
from scipy.special import jv

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "numerics"))
from clos_ed import _projected_displacement  # noqa: E402


def real_displacement(nc, eta):
    """Projected displacement in the i^n gauge, which is real."""
    D = _projected_displacement(nc, eta)
    ph = 1j ** np.arange(nc + 1)
    R = ph[:, None] * D * ph.conj()[None, :]
    if abs(R.imag).max() > 1e-12:
        raise ArithmeticError("gauge did not make the displacement real")
    return np.ascontiguousarray(R.real)


class SpinModes:
    """cutoffs: one int per mode (levels 0..nc), or an explicit array of Fock
    numbers for that mode (a window, e.g. around a sampled spectator occupation).
    A window takes the rows and columns of the projected displacement computed
    up to its highest level."""
    def __init__(self, omega, eta, Om, cutoffs, wz=0.0):
        self.omega = np.asarray(omega, float)
        self.eta = np.asarray(eta, float)
        self.levels = [np.arange(c + 1) if np.ndim(c) == 0 else np.asarray(c, int) for c in cutoffs]
        self.N = len(self.omega)
        self.Om, self.wz = float(Om), float(wz)
        self.q = tuple(len(l) for l in self.levels)
        self.d = int(np.prod(self.q))
        self.dim = 2 * self.d
        self.D = [np.ascontiguousarray(real_displacement(int(l.max()), e)[np.ix_(l, l)])
                  for l, e in zip(self.levels, self.eta)]
        E = np.zeros(1)
        for w, l in zip(self.omega, self.levels):
            E = (E[:, None] + w * l[None, :]).ravel()
        self.E0 = E                       # phonon energies on the mode grid
        lo, hi = E.min() - abs(self.wz) / 2, E.max() + abs(self.wz) / 2
        self.center = (lo + hi) / 2
        self.half = (hi - lo) / 2 + abs(self.Om) / 2 + 1e-9

    # --- H acting on a block of columns: X has shape (2, d, K) -------------
    def _kron(self, x, transpose):
        K = x.shape[-1]
        t = x.reshape(self.q + (K,))
        for j, Dj in enumerate(self.D):
            M = Dj.T if transpose else Dj
            t = np.moveaxis(np.tensordot(M, t, axes=(1, j)), 0, j)
        return t.reshape(self.d, K)

    def apply(self, X):
        Y = np.empty_like(X)
        Y[0] = (self.E0 + self.wz / 2)[:, None] * X[0] + (self.Om / 2) * self._kron(X[1], False)
        Y[1] = (self.E0 - self.wz / 2)[:, None] * X[1] + (self.Om / 2) * self._kron(X[0], True)
        return Y

    # Chebyshev step of exp(-2 pi i H dt)
    def step(self, X, dt, tol=1e-12):
        a = 2 * np.pi * self.half * dt
        kmax = int(ceil(abs(a) + 10 * abs(a) ** (1 / 3) + 20))
        c = [jv(k, a) for k in range(kmax + 1)]
        while kmax > 1 and abs(c[kmax]) < tol and abs(c[kmax - 1]) < tol:
            kmax -= 1
        hs = lambda V: (self.apply(V) - self.center * V) / self.half
        T0, T1 = X, hs(X)
        out = c[0] * T0 + 2 * (-1j) * c[1] * T1
        for k in range(2, kmax + 1):
            T0, T1 = T1, 2 * hs(T1) - T0
            out += 2 * (-1j) ** k * c[k] * T1
        self.matvecs = getattr(self, "matvecs", 0) + kmax
        return np.exp(-2j * np.pi * self.center * dt) * out

    def sz(self, X):
        """Per-column sz contribution; columns already carry their weights."""
        return (np.abs(X[0]) ** 2).sum(0) - (np.abs(X[1]) ** 2).sum(0)


def thermal_weights(nbar, q, renormalise=True):
    """Product thermal weights on levels 0..q-1 per mode, or on explicit level arrays."""
    p = np.ones(1)
    for nb, qq in zip(nbar, q):
        n = np.arange(qq) if np.ndim(qq) == 0 else np.asarray(qq)
        g = (nb / (1 + nb)) ** n / (1 + nb)
        p = np.kron(p, g / g.sum() if renormalise else g)
    return p


def evolve_exact(model, nbar, times, pcut=1e-8, block=64, spin=1):
    """Thermal <sz>(t), summing Fock components with p > pcut. Returns (sz, kept_weight, ncomp)."""
    p = thermal_weights(nbar, model.levels)
    idx = np.flatnonzero(p > pcut)
    idx = idx[np.argsort(-p[idx])]
    sz = np.zeros(len(times))
    s = 0 if spin == 1 else 1
    for start in range(0, idx.size, block):
        cols = idx[start:start + block]
        X = np.zeros((2, model.d, cols.size), complex)
        X[s, cols, np.arange(cols.size)] = np.sqrt(p[cols])
        prev = 0.0
        for i, t in enumerate(times):
            if t != prev:
                X = model.step(X, t - prev)
                prev = t
            sz[i] += model.sz(X).sum()
    return sz, float(p[idx].sum()), int(idx.size)


def _uniform(keys, seed):
    """SplitMix64 hash of (key, seed) mapped to [0, 1): reproducible per Fock state."""
    with np.errstate(over="ignore"):
        z = keys + np.uint64(0x9E3779B97F4A7C15) * np.uint64(seed + 1)
        z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        z = z ^ (z >> np.uint64(31))
    return (z >> np.uint64(11)).astype(np.float64) / float(1 << 53)


def evolve_typical(model, nbar, times, R=8, seed=0, spin=1, grid=None, return_samples=False):
    """Random-phase estimate of thermal <sz>(t). Returns (mean, standard error).

    Phases are drawn on a fixed occupation grid (default: the model's own) and
    sliced, so runs with different cutoffs share random numbers on their common
    Fock states; cutoff differences then carry little sampling noise.
    """
    p = thermal_weights(nbar, model.levels)
    grid = tuple(grid or [int(l.max()) + 1 for l in model.levels])
    occ = np.stack([l[i] for l, i in zip(model.levels, np.indices(model.q).reshape(model.N, -1))])
    if any(int(n.max()) >= g for n, g in zip(occ, grid)):
        raise ValueError("phase grid smaller than the model")
    key = np.zeros(model.d, np.uint64)
    for n, g in zip(occ, grid):
        key = key * np.uint64(g) + n.astype(np.uint64)
    phases = _uniform(key[:, None] * np.uint64(R) + np.arange(R, dtype=np.uint64)[None, :], seed)
    s = 0 if spin == 1 else 1
    X = np.zeros((2, model.d, R), complex)
    X[s] = np.sqrt(p)[:, None] * np.exp(2j * np.pi * phases)
    vals = np.zeros((len(times), R))
    prev = 0.0
    for i, t in enumerate(times):
        if t != prev:
            X = model.step(X, t - prev)
            prev = t
        vals[i] = model.sz(X)
    if return_samples:
        return vals
    return vals.mean(1), vals.std(1, ddof=1) / np.sqrt(R)


def chain_parameters(N, w1, Om, nbar, eta_single=0.54):
    """End-ion, equal-mass axial chain, as in explorer/presets.py and bench/harness.py."""
    from chain import modes
    ratios, b = modes(N, center=0)
    omega = w1 * ratios
    eta = eta_single * b * np.sqrt(omega[0] / omega)
    return dict(omega=omega, eta=eta, Om=Om, nbar=list(nbar))


TABLE3 = {  # Clos et al. (2016), supplement Table III, central values
    1: (0.724, 0.73, [0.8]),
    2: (0.707, 0.95, [0.3, 1.0]),
    3: (0.707, 1.28, [0.6, 1.1, 0.9]),
    4: (0.708, 1.37, [0.7, 1.0, 1.0, 1.0]),
    5: (0.709, 1.58, [0.2, 1.0, 1.1, 0.7, 2.3]),
}


def evolve_spectators(params, cutoffs, spectators, times, R=8, S=16, window=3, seed=0):
    """Hybrid estimator for weakly coupled spectator modes.

    For each of S draws, every spectator mode gets a Fock number n from its
    thermal distribution and is represented on the window n-window..n+window,
    starting exactly in |n>. The remaining modes are thermal and handled by R
    random-phase states. Averaging over draws and phases is unbiased for the
    model restricted to those windows. The independent sampling unit is
    the occupation draw, with R phases averaged conditionally within it.
    Returns (mean, pointwise standard error across S draw means)."""
    if S < 2 or R < 1:
        raise ValueError("the spectator SE needs S >= 2 draws and R >= 1 phase")
    rng = np.random.default_rng(seed)
    nbar = params["nbar"]
    rows = []
    for s in range(S):
        levels, drawn = list(cutoffs), {}
        for j in spectators:
            qj = nbar[j] / (1 + nbar[j])
            n = int(rng.geometric(1 - qj) - 1)
            drawn[j] = n
            levels[j] = np.arange(max(0, n - window), n + window + 1)
        m = SpinModes(params["omega"], params["eta"], params["Om"], levels)
        p = np.ones(1)
        for j, l in enumerate(m.levels):
            if j in drawn:
                g = (l == drawn[j]).astype(float)
            else:
                g = (nbar[j] / (1 + nbar[j])) ** l
                g = g / g.sum()
            p = np.kron(p, g)
        rows.append(_typical_with_weights(m, p, times, R, seed * 1000 + s))
    draw_means = np.stack([row.mean(axis=1) for row in rows], axis=1)
    return draw_means.mean(1), draw_means.std(1, ddof=1) / np.sqrt(S)


def _typical_with_weights(model, p, times, R, seed):
    rng = np.random.default_rng(seed)
    X = np.zeros((2, model.d, R), complex)
    X[0] = np.sqrt(p)[:, None] * np.exp(2j * np.pi * rng.random((model.d, R)))
    vals = np.zeros((len(times), R))
    prev = 0.0
    for i, t in enumerate(times):
        if t != prev:
            X = model.step(X, t - prev)
            prev = t
        vals[i] = model.sz(X)
    return vals
