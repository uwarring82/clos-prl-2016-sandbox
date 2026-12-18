"""Dense reference for validating the spin–mode explorer against the pinned model.

Run with OPENBLAS_NUM_THREADS=1 for small matrices. Frequencies are ordinary
MHz, times are in microseconds, entropies in bits and currents in inverse
microseconds. The full density matrix is formed for each requested sample.
"""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.special import entr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "numerics"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import clos_ed


def entropy(probabilities):
    """Von Neumann entropy from the spectrum, tolerating roundoff at zero."""
    if abs(probabilities.sum() - 1) > 1e-10 or probabilities.min() < -1e-10:
        raise ArithmeticError("invalid density matrix spectrum")
    return float(entr(np.maximum(probabilities, 0)).sum() / np.log(2))


def reduced(rho, dims, keep):
    """Trace out subsystems outside keep. Subsystem 0 is the spin."""
    tensor = rho.reshape(dims + dims)
    for k in reversed(range(len(dims))):
        if k not in keep:
            tensor = tensor.trace(axis1=k, axis2=k + tensor.ndim // 2)
    d = int(np.prod([dims[k] for k in keep]))
    return tensor.reshape(d, d)


def transition_groups(mode_dims):
    """Bit j is set when zero-based mode j changes in the spin flip."""
    occupations = np.indices(mode_dims).reshape(len(mode_dims), -1)
    groups = np.zeros((occupations.shape[1],) * 2, dtype=np.uint8)
    for j, numbers in enumerate(occupations):
        groups += (numbers[:, None] != numbers[None, :]).astype(np.uint8) << j
    return groups


def reference(config, indices, *, with_entanglement=False):
    """Return exact finite-space values at selected indices of the explorer grid."""
    n = config["N"]
    nc = config["nc"]
    steps = config["steps"]
    spin = config["spin"]
    w = np.asarray(config["omega"], dtype=float)
    eta = np.asarray(config["eta"], dtype=float)
    drive = config["drive"]
    if n not in (1, 2, 3) or nc < 1 or spin not in (-1, 1):
        raise ValueError("invalid mode count, cutoff or spin")
    if w.shape != (n,) or eta.shape != (n,) or np.any(w <= 0):
        raise ValueError("supply one positive frequency and one coupling per mode")
    if drive <= 0 or steps < 2 or any(i < 0 or i >= steps for i in indices):
        raise ValueError("check drive, grid and sample indices")

    # The browser accepts the physical eta_j directly. Undo the pinned solver's
    # frequency scaling by setting eta1 to unity and folding eta_j into b_j.
    h = clos_ed.hamiltonian(n, nc, w, 1.0, drive, config["det"],
                            weights=eta * np.sqrt(w / w[0]))
    p, retained = clos_ed._thermal_weights(n, nc, config["nbar"])
    d = p.size
    dims = (2,) + (nc + 1,) * n
    masks = transition_groups(dims[1:])
    energies, vectors = eigh(h)
    angular = 2 * np.pi * (energies - energies[0])
    initial = vectors[:d] if spin == 1 else vectors[d:]
    # Eq. (5) averages the participation number AFTER inversion for each
    # pure component, using probabilities conditioned on the finite cutoff.
    deff = float(p @ (1 / (np.abs(initial) ** 4).sum(axis=1)))
    weighted = initial.conj().T * np.sqrt(p)
    full_entropy = entropy(p)  # invariant under unitary evolution
    frames = []
    for i in indices:
        t = config["cycles"] * i / ((steps - 1) * drive)
        coeff = np.exp(-1j * angular * t)[:, None] * weighted
        states = vectors @ coeff
        rho = states @ states.conj().T

        def subsystem_entropy(keep):
            return entropy(eigvalsh(reduced(rho, dims, keep)))

        singles = [subsystem_entropy([j]) for j in range(n + 1)]
        mi = [singles[a] + singles[b] - subsystem_entropy([a, b])
              for a, b in combinations(range(n + 1), 2)]
        env_s = subsystem_entropy(range(1, n + 1))
        total = singles[0] + env_s - full_entropy
        z = 2 * float(rho[:d, :d].trace().real) - 1

        # Net gain of P_up from each Fock-to-Fock transition. The transpose
        # pairs H_xy with rho_yx. The conversion from MHz supplies 2 pi.
        rates = 4 * np.pi * (h[:d, d:] * rho[d:, :d].T).imag
        currents = np.bincount(masks.ravel(), weights=rates.ravel(), minlength=1 << n)
        # Differentiate the spectral amplitudes independently of the masks.
        d_up = vectors[:d] @ ((-1j * angular[:, None]) * coeff)
        slope = 2 * np.vdot(states[:d], d_up).real
        if abs(currents.sum() - slope) > 1e-9:
            raise ArithmeticError("current balance failed")
        frame = dict(t=t, z=z, mi=mi, total=total, curr=currents.tolist())
        if with_entanglement:
            from entanglement import entanglement
            frame.update(entanglement(rho, states, dims, singles, env_s, full_entropy))
        frames.append(frame)
    result = dict(deff=deff, retained=retained, frames=frames)
    if np.min(np.diff(energies)) < 1e-10:
        result["degenerate"] = True
    return result


def main():
    parser = argparse.ArgumentParser(
        description="Read explorer configuration JSON from stdin and emit reference samples.")
    parser.add_argument("indices", nargs="+", type=int, help="sample index, zero based")
    args = parser.parse_args()
    print(json.dumps(reference(json.load(sys.stdin), args.indices, with_entanglement=True), allow_nan=False))


if __name__ == "__main__":
    main()
