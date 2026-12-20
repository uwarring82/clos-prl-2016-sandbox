"""Independent solver for the Clos et al. (2016) spin–mode model.

Written for the review of concept/spin-mode-network @ 7309e8d. It does not
import any repository code. Differences from the branch implementation:
  * displacement matrix elements from the closed Laguerre formula (exact
    infinite-space elements, then truncated), not expm on nc+30 levels;
  * own partial trace / partial transpose via einsum;
  * probability currents checked against a central finite difference of P_up;
  * optional polaron frame (spin-conditioned displacement) to test frame
    dependence of the spin|modes split.

Units: frequencies in ordinary MHz, times in microseconds.
H/h = sum_j w_j n_j + wz/2 sz + (Om/2) (s+ D + s- D^dag),  D = prod_j exp(i eta_j (a_j + a_j^dag)).
"""
from itertools import combinations
import numpy as np
from scipy.linalg import eigh
from scipy.special import eval_genlaguerre, gammaln


def disp(nc, alpha):
    """<m|D(alpha)|n>, m,n = 0..nc, exact infinite-space elements."""
    q = nc + 1
    D = np.zeros((q, q), complex)
    x = abs(alpha) ** 2
    for m in range(q):
        for n in range(q):
            if m >= n:
                k = m - n
                D[m, n] = (np.exp(0.5 * (gammaln(n + 1) - gammaln(m + 1)))
                           * alpha ** k * np.exp(-x / 2) * eval_genlaguerre(n, k, x))
            else:
                k = n - m
                D[m, n] = (np.exp(0.5 * (gammaln(m + 1) - gammaln(n + 1)))
                           * (-np.conj(alpha)) ** k * np.exp(-x / 2) * eval_genlaguerre(m, k, x))
    return D


def thermal(nbar, nc, renormalise=True):
    p = (nbar / (1 + nbar)) ** np.arange(nc + 1) / (1 + nbar)
    return p / p.sum() if renormalise else p


class Model:
    def __init__(self, omega, eta, nbar, Om, wz=0.0, nc=10, spin=+1):
        self.omega = np.asarray(omega, float)
        self.eta = np.asarray(eta, float)
        self.nbar = np.asarray(nbar, float)
        self.N = len(self.omega)
        self.nc, self.Om, self.wz, self.spin = nc, Om, wz, spin
        q = nc + 1
        self.dims = (2,) + (q,) * self.N
        d = q ** self.N
        self.d = d
        Dm = np.ones((1, 1), complex)
        E = np.zeros(1)
        for w, e in zip(self.omega, self.eta):
            Dm = np.kron(Dm, disp(nc, 1j * e))
            E = (E[:, None] + w * np.arange(q)[None, :]).ravel()
        self.Dm = Dm
        H = np.zeros((2 * d, 2 * d), complex)
        H[:d, :d] = np.diag(E + wz / 2)
        H[d:, d:] = np.diag(E - wz / 2)
        H[:d, d:] = Om / 2 * Dm          # <up,n| H |down,m>  (s+ D)
        H[d:, :d] = Om / 2 * Dm.conj().T
        self.H = H
        p = np.ones(1)
        for nb in self.nbar:
            p = np.kron(p, thermal(nb, nc))
        self.p = p
        self.E, self.V = eigh(H)

    def states(self, t, keep=1e-14):
        """Columns sqrt(p_k)|psi_k(t)>, propagated thermal Fock ensemble."""
        d = self.d
        idx = np.nonzero(self.p > keep)[0]
        psi0 = np.zeros((2 * d, idx.size), complex)
        off = 0 if self.spin == 1 else d
        psi0[off + idx, np.arange(idx.size)] = np.sqrt(self.p[idx])
        c = self.V.conj().T @ psi0
        ph = np.exp(-2j * np.pi * self.E * t)[:, None]
        return self.V @ (ph * c)

    def rho(self, t):
        S = self.states(t)
        return S @ S.conj().T, S

    # ---- diagnostics -------------------------------------------------
    def reduced(self, rho, keep):
        dims = self.dims
        n = len(dims)
        T = rho.reshape(dims + dims)
        letters = 'abcdefghij'
        upper = 'ABCDEFGHIJ'
        inp = [letters[i] for i in range(n)] + [letters[i] if i not in keep else upper[i] for i in range(n)]
        out = [letters[i] for i in keep] + [upper[i] for i in keep]
        R = np.einsum(''.join(inp) + '->' + ''.join(out), T)
        m = int(np.prod([dims[i] for i in keep]))
        return R.reshape(m, m)

    @staticmethod
    def S(r):
        v = np.linalg.eigvalsh(r)
        v = v[v > 1e-15]
        return float(-(v * np.log2(v)).sum())

    @staticmethod
    def logneg(r, da, db):
        pt = r.reshape(da, db, da, db).transpose(2, 1, 0, 3).reshape(da * db, da * db)
        v = np.linalg.eigvalsh(pt)
        return float(np.log2(np.abs(v).sum()))

    def diagnostics(self, t, frame='lab'):
        r, S = self.rho(t)
        if frame == 'polaron':
            U = self.polaron_U()
            r = U @ r @ U.conj().T
            S = U @ S
        n = self.N + 1
        Ssingle = [self.S(self.reduced(r, [i])) for i in range(n)]
        mi, ln = {}, {}
        for a, b in combinations(range(n), 2):
            rab = self.reduced(r, [a, b])
            mi[(a, b)] = Ssingle[a] + Ssingle[b] - self.S(rab)
            ln[(a, b)] = self.logneg(rab, self.dims[a], self.dims[b])
        Senv = self.S(self.reduced(r, list(range(1, n))))
        Sfull = self.S(r)
        lnall = self.logneg(r, 2, self.d)
        z = 2 * np.trace(r[:self.d, :self.d]).real - 1
        return dict(t=t, z=z, mi=mi, ln=ln, Itot=Ssingle[0] + Senv - Sfull, lnall=lnall,
                    S=Ssingle, Senv=Senv, Sfull=Sfull, ef_upper=self.ef_upper(S))

    def ef_upper(self, S):
        d = self.d
        up, dn = S[:d], S[d:]
        a = (abs(up) ** 2).sum(0); b = (abs(dn) ** 2).sum(0); c = (up.conj() * dn).sum(0)
        p = a + b
        out = 0.0
        for pk, ak, bk, ck in zip(p, a, b, c):
            if pk <= 0:
                continue
            ev = np.linalg.eigvalsh(np.array([[ak, ck], [np.conj(ck), bk]]) / pk)
            ev = ev[ev > 1e-15]
            out += pk * float(-(ev * np.log2(ev)).sum())
        return out

    def currents(self, t):
        """Signed contributions to dP_up/dt in 1/us, grouped by the set of modes whose n changes."""
        r, _ = self.rho(t)
        d = self.d
        q = self.nc + 1
        occ = np.array(np.unravel_index(np.arange(d), (q,) * self.N))  # N x d
        J = 4 * np.pi * np.imag(self.H[:d, d:] * r[d:, :d].T)  # [x,y]: x=up, y=down
        mask = np.zeros((d, d), int)
        for j in range(self.N):
            mask |= (occ[j][:, None] != occ[j][None, :]).astype(int) << j
        out = np.bincount(mask.ravel(), J.ravel(), minlength=1 << self.N)
        # independent check: central difference of P_up
        h = 1e-6
        Pu = lambda s: np.trace(self.rho(s)[0][:d, :d]).real
        fd = (Pu(t + h) - Pu(t - h)) / (2 * h)
        return out, fd

    def currents_by_order(self, t, j):
        """dP_up/dt split by the change Delta n_j = m_j - n_j of mode j (summing over others)."""
        r, _ = self.rho(t)
        d = self.d
        q = self.nc + 1
        occ = np.array(np.unravel_index(np.arange(d), (q,) * self.N))
        J = 4 * np.pi * np.imag(self.H[:d, d:] * r[d:, :d].T)
        dn = occ[j][None, :] - occ[j][:, None]   # down-branch minus up-branch occupation
        out = {}
        for k in np.unique(dn):
            out[int(k)] = float(J[dn == k].sum())
        return out

    def polaron_U(self):
        """U = exp(-i sz/2 sum_j eta_j x_j) maps lab -> polaron frame (spin flip becomes bare sx)."""
        d = self.d
        q = self.nc + 1
        # exp(-i (eta/2) x) on each mode for spin up, exp(+i (eta/2) x) for spin down
        Dup = np.ones((1, 1), complex); Ddn = np.ones((1, 1), complex)
        for e in self.eta:
            Dup = np.kron(Dup, disp(self.nc, -1j * e / 2))
            Ddn = np.kron(Ddn, disp(self.nc, 1j * e / 2))
        U = np.zeros((2 * d, 2 * d), complex)
        U[:d, :d] = Dup
        U[d:, d:] = Ddn
        return U

    def deff(self):
        d = self.d
        off = 0 if self.spin == 1 else d
        A = self.V[off:off + d, :]  # rows: initial Fock states, overlaps with eigenstates
        ipr = 1 / (np.abs(A) ** 4).sum(1)
        return float(self.p @ ipr)


# Parameter helpers --------------------------------------------------------
RATIOS = {1: [1.0], 2: [1.0, np.sqrt(3)], 3: [1.0, np.sqrt(3), np.sqrt(29 / 5)]}
B_END = {1: [1.0], 2: [1 / np.sqrt(2)] * 2, 3: [1 / np.sqrt(3), 1 / np.sqrt(2), 1 / np.sqrt(6)]}
TABLE3 = {1: dict(w1=0.724, Om=0.73, nbar=[0.8]),
          2: dict(w1=0.707, Om=0.95, nbar=[0.3, 1.0]),
          3: dict(w1=0.707, Om=1.28, nbar=[0.6, 1.1, 0.9])}


def params(N, convention='branch', eta1=0.54):
    """'branch': eta_j = eta1 * b_j * sqrt(w1/wj) with b_j end-ion amplitude (sum b^2 = 1);
    'com': eta_j = eta1 * (b_j/b_1) * sqrt(w1/wj), i.e. eta1 is the COM-mode value (M_1 = 1)."""
    r = np.array(RATIOS[N]); b = np.array(B_END[N])
    if convention == 'com':
        b = b / b[0]
    T = TABLE3[N]
    return dict(omega=T['w1'] * r, eta=eta1 * b / np.sqrt(r), nbar=T['nbar'], Om=T['Om'])


def fast_sz(m, times):
    """<sz>(t) by the spectral double sum (O(dim^2) per time)."""
    d = m.d
    S0 = m.states(0.0)
    c = m.V.conj().T @ S0                    # eigen-basis amplitudes, weighted
    Vu = m.V[:d, :]
    G = (c @ c.conj().T) * (Vu.conj().T @ Vu).T   # G_ab = rho_ab * (Vu^dag Vu)_ba
    out = []
    for t in times:
        ph = np.exp(-2j * np.pi * m.E * t)
        out.append(2 * float(np.real(ph @ G @ ph.conj())) - 1)
    return np.array(out)
