"""Entanglement diagnostics of the propagated thermal mixture, in base two."""

from itertools import combinations

import numpy as np
from scipy.linalg import eigvalsh
from scipy.special import entr


def resolved(value):
    """Suppress roundoff-sized nonnegative diagnostics."""
    return 0.0 if value < 1e-12 else float(value)


def trace_bound(joint):
    """Qubit × d partial-transpose bound, Chen et al., Eq. (13)."""
    x = float(np.clip(np.expm1(joint * np.log(2)), 0, 1))
    # Rationalized (1-sqrt(1-x²))/2 avoids loss of precision near zero.
    y = x*x / (2 * (1 + np.sqrt(1-x*x)))
    return float((entr(y)+entr(1-y))/np.log(2))


def log_negativity(rho, a, b):
    """log₂ ||ρ^(T_A)||₁ on a × b, using negative spectral mass."""
    pt = rho.reshape(a, b, a, b).swapaxes(0, 2).reshape(a*b, a*b)
    vals = eigvalsh(pt)
    if abs(vals.sum() - 1) > 1e-9:
        raise ArithmeticError("partial transpose has incorrect trace")
    mass = float(-vals[vals < 0].sum())
    return resolved(np.log1p(2 * mass) / np.log(2))


def ensemble_upper(states):
    """Σ pₖ S(spin|ψₖ) for columns √pₖ |ψₖ⟩ in the spin–Fock basis."""
    up, down = np.split(states, 2, axis=0)
    a = np.sum(np.abs(up)**2, axis=0)
    b = np.sum(np.abs(down)**2, axis=0)
    c = np.sum(up.conj() * down, axis=0)
    p = a + b
    keep = p > 0
    if abs(p.sum() - 1) > 1e-9:
        raise ArithmeticError("incorrect ensemble weight")
    radius = np.hypot((a-b)[keep], 2*np.abs(c[keep])) / p[keep]
    small = np.clip((1-radius)/2, 0, 0.5)
    bits = (entr(small) + entr(1-small)) / np.log(2)
    return float(p[keep] @ bits)


def entanglement(rho, states, dims, singles, env_entropy, full_entropy):
    """Pairwise and joint log negativity, plus bounds on spin–bath E_F.

    The lower bound combines concavity of conditional entropy with the
    partial-transpose trace-norm bound, arXiv:quant-ph/0511155. The
    propagated thermal Fock decomposition supplies a feasible upper bound.
    Both apply to the spin versus all modes cut, even for mixed states.
    """
    from reference import reduced

    if dims[0] != 2:
        raise ValueError("the first subsystem must be the spin")
    pairs = []
    for a, b in combinations(range(len(dims)), 2):
        pair = rho if len(dims) == 2 else reduced(rho, dims, (a, b))
        pairs.append(log_negativity(pair, dims[a], dims[b]))
    joint = pairs[0] if len(dims) == 2 else log_negativity(rho, 2, rho.shape[0]//2)
    lo = max(trace_bound(joint), singles[0] - full_entropy, env_entropy - full_entropy)
    hi = max(0.0, min(1.0, singles[0], env_entropy, ensemble_upper(states)))
    if lo > hi + 1e-9:
        raise ArithmeticError("inconsistent formation bounds")
    return dict(ln=pairs, lnAll=joint,
                ef=[resolved(hi if full_entropy == 0 else min(lo, hi)), resolved(hi)])
