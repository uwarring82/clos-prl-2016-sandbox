# SPDX-License-Identifier: MIT
"""Open-boundary MPS evolution of the Clos spin and oscillator model.

The two spin components have separate trains. Each core has shape
(left, physical * auxiliary, right), with the auxiliary index fastest.
A local purification |n>|n> weighted by sqrt(p_n) gives deterministic
thermal expectations. Pure product starts use auxiliary dimension one.
Kets are in propagators.real_displacement's gauge, i**n times the
oscillator-basis amplitudes. Thermal purifications can omit this phase
by an inverse phase rotation on the auxiliary index.

Use ordinary MHz and microseconds. The projected displacement is retained
as is. The triangular spin generators square to zero individually, even
when the projected displacement is not unitary.
"""
from dataclasses import dataclass
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from propagators import real_displacement  # noqa: E402


@dataclass
class Diagnostics:
    peak_bond: int = 1
    discarded_sum: float = 0.0
    worst_tail: float = 0.0
    cap_hits: int = 0
    compressions: int = 0


def _apply(core, op):
    """Apply a physical operator without touching the local auxiliary."""
    l, d, r = core.shape
    q = op.shape[0]
    return (op @ core.reshape(l, q, -1)).reshape(l, d, r)


def _contract(u, v, g):
    """Contract one suffix block over its local index and both right bonds."""
    return (u @ g).reshape(-1, v.shape[1]*v.shape[2]) @ v.reshape(len(v), -1).conj().T


def _add(a, b, coefficient, cap, tol, stats):
    """Round a + coefficient*b. Never form a global vector.

    Suffix Gram contractions, then a Schmidt sweep to the right.
    tol is an absolute discarded *squared* norm per cut. A hard cap
    may override it. The sum of discarded weights is diagnostic only.
    """
    if len(a) == 1:
        return [a[0] + coefficient * b[0]]
    stats.compressions += 1
    # Suffix Gram matrices of the two branches. The final bond is shared.
    grams = [None] * len(a)
    for j in range(len(a)-1, 0, -1):
        x, y = a[j], b[j]
        if j == len(a)-1:
            xy = np.concatenate((x, y), axis=0).reshape(len(x)+len(y), -1)
            gram = xy @ xy.conj().T
        else:
            rx = x.shape[2]
            x2 = x.reshape(-1, rx)
            y2 = y.reshape(-1, y.shape[2])
            xx = _contract(x2, x, gram[:rx, :rx])
            yy = _contract(y2, y, gram[rx:, rx:])
            xy = _contract(x2, y, gram[:rx, rx:])
            gram = np.block([[xx, xy], [xy.conj().T, yy]])
        grams[j] = gram
    transfer = np.array([[1., coefficient]], dtype=complex)
    out = []
    for j, (x, y) in enumerate(zip(a, b)):
        d = x.shape[1]
        left = (transfer[:, :len(x)] @ x.reshape(len(x),-1)).reshape(-1, x.shape[-1])
        right = (transfer[:, len(x):] @ y.reshape(len(y),-1)).reshape(-1, y.shape[-1])
        if j == len(a) - 1:
            out.append((left + right).reshape(-1, d, 1))
            break
        # The thin QR isolates the Schmidt problem on the small bond space.
        q, r = np.linalg.qr(np.concatenate((left, right), axis=1))
        vals, vecs = np.linalg.eigh(r @ grams[j+1] @ r.conj().T)
        tail = np.cumsum(np.maximum(vals, 0.))
        # At zero tolerance retain even null directions up to the cap.
        # This avoids deciding numerical rank from roundoff in a Gram matrix.
        discard = int(np.searchsorted(tail, tol, side="right")) if tol else 0
        needed = max(1, len(vals) - discard)
        k = min(cap, needed)
        dropped = float(tail[len(vals) - k - 1]) if k < len(vals) else 0.0
        stats.discarded_sum += dropped
        stats.worst_tail = max(stats.worst_tail, dropped)
        stats.cap_hits += int(k < needed)
        stats.peak_bond = max(stats.peak_bond, k)
        u = vecs[:, -k:]
        out.append((q @ u).reshape(-1, d, k))
        transfer = u.conj().T @ r
    return out


def thermal_local(nbar, cutoffs):
    """Purifications of independent thermal states conditioned on the box."""
    if len(nbar) != len(cutoffs) or any(x < 0 or not np.isfinite(x) for x in nbar):
        raise ValueError("one finite nonnegative occupation per mode required")
    if any(not isinstance(c, (int, np.integer)) or c < 0 for c in cutoffs):
        raise ValueError("cutoffs must be nonnegative integers")
    result = []
    for nb, nc in zip(nbar, cutoffs):
        p = (nb / (1 + nb)) ** np.arange(nc + 1)
        result.append(np.diag(np.sqrt(p / p.sum())))
    return result


def evolve(omega, eta, Om, initial, times, *, wz=0., cap=24, tol=1e-12, substeps=2):
    """Spin up and normalized local matrices (physical, auxiliary).

    Advance by substeps equal intervals per output interval, returning
    raw <sz>, norm squared, and compression diagnostics. No renormalization.
    The bond cap applies to each spin component separately, after each
    shear. Direct sums can temporarily have twice the cap. Refine both
    cap and step size, especially for sparse or irregular output times.
    """
    times = np.asarray(times, float)
    if times.ndim != 1 or not np.isfinite(times).all() or np.any(np.diff(np.r_[0., times]) < 0):
        raise ValueError("finite nonnegative nondecreasing times required")
    if len(omega) != len(eta) or len(omega) != len(initial) or len(initial) < 1:
        raise ValueError("one frequency, coupling and state per mode required")
    if not np.all(np.isfinite([*omega, *eta, Om, wz])) or np.any(np.asarray(omega) <= 0):
        raise ValueError("invalid frequency or coupling")
    if not isinstance(cap, int) or cap < 1 or not isinstance(substeps, int) or substeps < 1:
        raise ValueError("cap and substeps must be positive integers")
    if not np.isfinite(tol) or tol < 0:
        raise ValueError("invalid discarded weight")
    local = [np.asarray(v, complex) for v in initial]
    if any(v.ndim != 2 or not v.size or abs(np.linalg.norm(v)-1) > 1e-12
           or not np.isfinite(v).all() for v in local):
        raise ValueError("normalized finite two-dimensional local states required")
    up = [v.reshape(1, -1, 1) for v in local]
    down = None
    stats = Diagnostics()
    D = [real_displacement(len(v)-1, e) for v, e in zip(local, eta)]
    angular = [2j*np.pi*w*np.arange(len(v)) for w, v in zip(omega, local)]

    def shear(target, source, t, dt, sign):
        if source is None:
            return target
        ops = []
        for matrix, freq in zip(D, angular):
            phase = np.exp(freq * t)
            op = matrix if sign == 1 else matrix.T
            ops.append(phase[:, None] * op * phase.conj()[None, :])
        b = [_apply(core, op) for core, op in zip(source, ops)]
        coeff = -1j*np.pi*Om*dt*np.exp(sign*2j*np.pi*wz*t)
        if target is None:
            # First shear acts on an initial product state. Normalize its
            # left factors so the last core carries the component norm.
            for j in range(len(b)-1):
                scale = np.linalg.norm(b[j])
                if scale:
                    b[j] /= scale
                    coeff *= scale
            b[-1] *= coeff
            return b
        return _add(target, b, coeff, cap, tol, stats)

    # Symmetric second-order shear A/2, clock/2, B, clock/2, A/2.
    # Five symmetric factors cancel its cubic local error before truncation.
    a = 1. / (4. - 4.**(1./3.))
    weights = (a, a, 1-4*a, a, a, 0.)
    z, norm = np.empty_like(times), np.empty_like(times)
    prev = 0.
    for i, t in enumerate(times):
        if t != prev:
            h = (t-prev)/substeps
            for s in range(substeps):
                start = prev + s*h
                up = shear(up, down, start, a*h/2, 1)
                pos = 0.
                for f, following in zip(weights, weights[1:]):
                    down = shear(down, up, start + (pos+f/2)*h, f*h, -1)
                    pos += f
                    up = shear(up, down, start + pos*h, (f+following)*h/2, 1)
            prev = t
        pu = np.vdot(up[-1], up[-1]).real
        pd = 0. if down is None else np.vdot(down[-1], down[-1]).real
        z[i], norm[i] = pu-pd, pu+pd
    return z, norm, stats
