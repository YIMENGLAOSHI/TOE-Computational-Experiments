# toe-cx-allow: numpy, scipy
# (numpy: dense algebra; scipy: only the 2D reference solve - absent scipy means the
#  2D channel is INCONCLUSIVE, never silently passed)
"""E02 models: pre-tensioned cable net -> membrane continuum limit.

Discrete operator (M1-consistent): the transverse stiffness of a pre-tensioned bar is
T0/l * (e_v - e_u)(e_v - e_u)^T, i.e. the K_sigma term of the CDSI symbol contract. For
small deflections the assembled out-of-plane operator IS the finite-difference membrane
T0 * Laplace(w) = -p, which is the continuum limit E02 tests convergence against.

Independent assembly paths (pre-registration A4):
  assemble_direct   - bar-by-bar T0/l outer products (the authoritative definition)
  assemble_hessian  - exact second differences of the transverse strain energy

Negative controls (pre-registration A1):
  assemble_diag_only  - off-diagonal couplings dropped: a realistic assembly bug; the
                        convergence test must FAIL on it
  assemble_swapped    - B W B^T (E x E) returned where a dof-sized matrix is required:
                        solving must RAISE; a silent pass means the caller does not check
The tension-only full path (slack-bar active set, plan 2.4) is the independent check of the
linearised membrane reduction on the smallest mesh.

Parametrisation (pre-registration rev2):
  1D chain: bar tension t0 held fixed across refinement - for a string the continuum tension
            IS the bar tension, so a fixed pre-strain would shrink t0 ~ h and the deflection
            would diverge (an artefact masquerading as physics).
  2D net:   membrane tension resultant tau = T_bar/h = k*eps held fixed (eps constant), so
            tau grad^2 w = -p has an h-independent solution.
Load: q(x) = q0 (1 + (x/L)^2). The uniform load gives a quadratic deflection and the linear
load a cubic; both are EXACT for the 3-point stencil because the fourth derivative vanishes
(superconvergence at machine precision), which makes a convergence-order measurement vacuous.
A quartic-deflection load is the first one where the O(h^2) truncation error is observable.

scipy is only needed for the 2D reference solve (sparse LU). If scipy is missing the cell is
reported INCONCLUSIVE with a reason - never silently passed.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

try:
    import numpy as np
except Exception:                                    # pragma: no cover
    np = None

try:
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
except Exception:                                    # pragma: no cover
    sp = spla = None


class ShapeError(ValueError):
    pass


@dataclass
class Net:
    """Structured tension net on an n x n grid inside [0, L]^2, boundary pinned."""
    n: int
    L: float = 1.0
    k: float = 1.0e4
    eps: float = 0.01                     # pre-strain: l0 = h (1 - eps), tau = k eps fixed
    bars: list = field(default=None)
    coords: list = field(default=None)

    def __post_init__(self):
        if np is None:
            raise RuntimeError("E02 requires numpy (declared in the contract environment)")
        self.h = self.L / (self.n - 1)
        if self.coords is None:
            self.coords = [(i * self.h, j * self.h) for i in range(self.n)
                           for j in range(self.n)]
        if self.bars is None:
            bars = []
            for i in range(self.n):
                for j in range(self.n):
                    u = i * self.n + j
                    if i + 1 < self.n:
                        bars.append((u, (i + 1) * self.n + j))
                    if j + 1 < self.n:
                        bars.append((u, i * self.n + (j + 1)))
            self.bars = bars
        self.l0 = self.h * (1.0 - self.eps)
        self.dofs = self.n * self.n
        self.interior = [u for u in range(self.dofs)
                         if 0 < self.coords[u][0] < self.L and 0 < self.coords[u][1] < self.L]

    # ------------------------------------------------------------------ geometry
    def bar_length(self, b) -> float:
        u, v = b
        return math.hypot(self.coords[v][0] - self.coords[u][0],
                          self.coords[v][1] - self.coords[u][1])

    def bar_tension(self, b) -> float:
        return self.k * (self.bar_length(b) - self.l0)

    def tau(self) -> float:
        """Membrane tension resultant tau = T_bar / h = k * eps (h-invariant)."""
        return self.bar_tension(self.bars[0]) / self.h

    def nodal_mass(self, mu: float = 1.0) -> float:
        """Consistent lumping: m = mu * h^2 so mu is invariant under refinement."""
        return mu * self.h ** 2

    # ------------------------------------------------------------- assembly paths
    def assemble_direct(self, bars: list | None = None, diag_only: bool = False):
        """Authoritative path: K = sum_b T0/l (e_v - e_u)(e_v - e_u)^T."""
        K = np.zeros((self.dofs, self.dofs))
        for u, v in (bars or self.bars):
            c = self.bar_tension((u, v)) / self.bar_length((u, v))
            K[u, u] += c
            K[v, v] += c
            K[u, v] -= c
            K[v, u] -= c
        if diag_only:
            K = np.diag(np.diag(K))
        return K

    def assemble_hessian(self, bars: list | None = None, eps_fd: float = 1e-6):
        """Independent path: exact second differences of the transverse strain energy
        E(w) = 1/2 sum_b (T0/l) (w_v - w_u)^2. The energy is quadratic, so the FD Hessian
        reproduces the operator up to float round-off - a genuine cross-check of the
        assembly bookkeeping (index bookkeeping bugs survive in both paths only by luck)."""
        coef = [(u, v, self.bar_tension((u, v)) / self.bar_length((u, v)))
                for u, v in (bars or self.bars)]

        def energy(w) -> float:
            return 0.5 * sum(c * (w[v] - w[u]) ** 2 for u, v, c in coef)

        eye = np.eye(self.dofs)
        E0 = energy(np.zeros(self.dofs))
        K = np.zeros((self.dofs, self.dofs))
        for a in range(self.dofs):
            Ea = energy(eye[a] * eps_fd)
            Eam = energy(-eye[a] * eps_fd)
            K[a, a] = (Ea - 2 * E0 + Eam) / eps_fd ** 2
            for b in range(a + 1, self.dofs):
                Kab = (energy(eye[a] * eps_fd + eye[b] * eps_fd) - Ea
                       - energy(eye[b] * eps_fd) + E0) / (eps_fd * eps_fd)
                K[a, b] = K[b, a] = Kab
        return K

    def assemble_swapped(self, bars: list | None = None):
        """NEGATIVE CONTROL (A1 rev2): the 1/l scaling is forgotten in the assembly,
        K_wrong = B^T diag(T_bar) B instead of B^T diag(T_bar/l) B.

        Same shape as the correct operator, so it solves without complaint; the physics is
        wrong by a factor l, which makes the deflection diverge under refinement. The
        convergence criterion - not a shape check - is what must catch it. A control that
        only checks shapes would be a checker that cannot fail."""
        bars = bars or self.bars
        B = np.zeros((len(bars), self.dofs))
        W = np.zeros((len(bars), len(bars)))
        for i, (u, v) in enumerate(bars):
            B[i, u], B[i, v] = -1.0, 1.0
            W[i, i] = self.bar_tension((u, v))
        return B.T @ W @ B


    # ------------------------------------------------------------------- solvers
    def load(self, p: float) -> "np.ndarray":
        """Uniform out-of-plane load: p per unit area -> p h^2 per interior node."""
        f = np.zeros(self.dofs)
        for u in self.interior:
            f[u] = p * self.h * self.h
        return f

    def load_variable(self, q0: float) -> "np.ndarray":
        """q(x, y) = q0 (1 + (x/L)^2) per unit area. rev2: chosen so the deflection is
        quartic - the first load whose truncation error is observable (see module doc)."""
        f = np.zeros(self.dofs)
        for u in self.interior:
            x = self.coords[u][0]
            f[u] = q0 * (1.0 + (x / self.L) ** 2) * self.h * self.h
        return f

    def solve(self, K, f) -> "np.ndarray":
        if K.shape != (self.dofs, self.dofs):
            raise ShapeError(f"assembled matrix is {K.shape}, dof space is "
                             f"{(self.dofs, self.dofs)}: the negative-control assembly must "
                             "be rejected, not solved")
        w = np.zeros(self.dofs)
        idx = np.array(self.interior)
        w[idx] = np.linalg.solve(K[np.ix_(idx, idx)], f[idx])
        return w

    def solve_full_tension_only(self, f, iterations: int = 3) -> "np.ndarray":
        """Independent path: slack bars leave the active set, then the reduced system is
        re-solved (M1 tension-only discipline, plan 2.1 / 2.4)."""
        active = list(self.bars)
        w = np.zeros(self.dofs)
        for _ in range(iterations):
            w = self.solve(self.assemble_direct(active), f)
            slack = [b for b in active if self.bar_tension(b) <= 0.0]
            if not slack:
                break
            active = [b for b in active if b not in slack]
        return w

    def fundamental_frequency(self, mu: float = 1.0) -> float:
        """Smallest interior eigenvalue of K with consistent lumping (nodal_mass)."""
        K = self.assemble_direct()
        idx = np.array(self.interior)
        vals = np.linalg.eigvalsh(K[np.ix_(idx, idx)])
        return float(math.sqrt(max(vals[0], 1e-18) / self.nodal_mass(mu)))


class Chain1D(Net):
    """1D tensioned chain: N segments, N+1 nodes, ends pinned. Has an analytic solution.

    The BAR TENSION t0 is held fixed across refinement: for a string the continuum tension
    is the bar tension itself, so a fixed pre-strain would shrink t0 ~ h and the deflection
    would diverge (the 2D net is the opposite case - see Net.tau)."""

    def __init__(self, N: int, L: float = 1.0, k: float = 1.0e4, t0: float = 100.0):
        self.n = N + 1
        self.L = L
        self.k = k
        self.t0 = t0
        self.eps = None                      # 1D parametrises by t0, not by pre-strain
        self.h = L / N
        self.coords = [(i * self.h, 0.0) for i in range(self.n)]
        self.bars = [(i, i + 1) for i in range(N)]
        self.l0 = self.h - self.t0 / self.k
        self.dofs = self.n
        self.interior = list(range(1, N))

    def tau(self) -> float:
        raise NotImplementedError("1D string: the invariant is the bar tension t0, not tau")

    def nodal_mass(self, mu: float = 1.0) -> float:
        """Consistent lumping: m = mu * h so mu is invariant under refinement."""
        return mu * self.h

    def load(self, q: float) -> "np.ndarray":
        """Uniform q per unit length -> q*h per node (kept for the exactness ablation)."""
        f = np.zeros(self.dofs)
        for u in self.interior:
            f[u] = q * self.h
        return f

    def load_variable(self, q0: float) -> "np.ndarray":
        """q(x) = q0 (1 + (x/L)^2) per unit length (see module doc for why not uniform)."""
        f = np.zeros(self.dofs)
        for u in self.interior:
            x = self.coords[u][0]
            f[u] = q0 * (1.0 + (x / self.L) ** 2) * self.h
        return f

    def analytic(self, x: float, q: float) -> float:
        return q * x * (self.L - x) / (2.0 * self.t0)

    def analytic_variable(self, x: float, q0: float) -> float:
        """w(x) for t0 w-double-prime = -q0 (1 + (x/L)^2), w(0)=w(L)=0: quartic."""
        return (q0 / self.t0) * (-x * x / 2.0 - x ** 4 / (12.0 * self.L ** 2)
                                 + (7.0 * self.L / 12.0) * x)

    def analytic_frequency(self, mu: float = 1.0) -> float:
        return math.pi / self.L * math.sqrt(self.t0 / mu)


# ------------------------------------------------------------------- reference
def fd_reference(n_ref: int = 257, L: float = 1.0, p: float = 10.0, tau: float = 1.0):
    """Fine-grid FD solve of tau grad^2 w = -p with w = 0 on the boundary.

    Returns (h_ref, w_grid), or None when scipy is unavailable - the caller must mark the
    2D channel INCONCLUSIVE instead of silently comparing against nothing."""
    if sp is None or spla is None:
        return None
    N = n_ref - 1
    h = L / N
    rows, cols, vals = [], [], []
    rhs = np.zeros(n_ref * n_ref)
    for i in range(n_ref):
        for j in range(n_ref):
            k = i * n_ref + j
            if i in (0, n_ref - 1) or j in (0, n_ref - 1):
                rows.append(k); cols.append(k); vals.append(1.0)
            else:
                rhs[k] = -p * h * h / tau
                rows.append(k); cols.append(k); vals.append(-4.0)
                for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    rows.append(k)
                    cols.append((i + di) * n_ref + (j + dj))
                    vals.append(1.0)
    A = sp.csr_matrix((vals, (rows, cols)), shape=(n_ref * n_ref, n_ref * n_ref))
    w = spla.spsolve(A, rhs)
    return h, w.reshape(n_ref, n_ref)


def sample_reference(ref, x: float, y: float) -> float:
    """Bilinear sample of the fine-grid reference; O(h_ref^2) interpolation error."""
    h, w = ref
    n = w.shape[0]
    i = min(max(int(x / h), 0), n - 2)
    j = min(max(int(y / h), 0), n - 2)
    tx, ty = (x - i * h) / h, (y - j * h) / h
    return float((1 - tx) * (1 - ty) * w[i, j] + tx * (1 - ty) * w[i + 1, j]
                 + (1 - tx) * ty * w[i, j + 1] + tx * ty * w[i + 1, j + 1])
