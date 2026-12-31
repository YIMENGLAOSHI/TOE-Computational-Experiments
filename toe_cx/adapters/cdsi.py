"""CDSI adapter (L1/L2 authority for discrete cable-net mechanics).

Plan 三 makes CDSI mechanics the single source of truth for BarNet / B / Km / Ksigma, so this
module does **not** fork those definitions into the orchestration layer: it (a) imports
upstream when cdsi + numpy/scipy are importable, and (b) otherwise provides a small, clearly
named *reference* implementation of the M1 symbol contract so L1 structural conjectures
(PG1 zero-mode partition, PG2 constraint accounting) can be checked without the full solver.

M1 symbols reproduced (docs/M1_SYMBOL_CONTRACT.md):
    B          compatibility matrix, 2N x E
    Km = B^T W B      material stiffness
    Ksigma            geometric stiffness
    T  = max(0, k (l - l0))   tension-only bar force
    K  = Km + Ksigma
Zero threshold 1e-10 (PG1), closure residual < 1e-12 (PG2).

Honest limits (plan 2.1): similarity dimension is not Hausdorff dimension; the square lattice
with z=4 carries sub-extensive soft modes, so a Maxwell count never implies rigidity; periodic
boundaries need MIC. This adapter refuses to launder any of those into a TOE claim.
"""

from __future__ import annotations

import math

UPSTREAM_REPO = "YIMENGLAOSHI/CDSI"
UPSTREAM_FILES = ("cdsi/mechanics.py", "cdsi/geometry.py", "docs/M1_SYMBOL_CONTRACT.md")
# T1: 上游引用必须是**不可变 commit SHA**。此前为 `main@日期` 标签——同名分支会继续前进，
# 于是"已固定快照"只是措辞：同一份适配器声明会随上游新提交指向不同代码，
# 历史实验无法长期复现。日期保留为注释性元数据，不再充当身份。
UPSTREAM_COMMIT = "8b1aec1e0792bc6f1a27ac5e77364055ba701320"
UPSTREAM_COMMIT_DATE = "2026-12-31T04:49:27Z"
UPSTREAM_FILE_BLOBS = {
    "cdsi/geometry.py": "11e89a9a41269102bc3182224dbbd46f5acb72e6",
    "cdsi/mechanics.py": "6f2be5d839559277089cc73a994b3c57790dae3b",
    "docs/M1_SYMBOL_CONTRACT.md": "3d039c76b2747241e404386c91b3fcc00a1d8e62"
}
UPSTREAM_PIN = UPSTREAM_COMMIT
ZERO_TOL = 1e-10
CLOSURE_TOL = 1e-12


def cdsi_provenance() -> dict:
    try:                                            # prefer the authoritative upstream code
        import cdsi  # type: ignore  # noqa: F401
        return {"path": "upstream_import", "upstream_repo": UPSTREAM_REPO,
                "files": list(UPSTREAM_FILES), "pinned": UPSTREAM_PIN, "pin_kind": "immutable_commit",
             "commit_sha": UPSTREAM_COMMIT, "commit_date": UPSTREAM_COMMIT_DATE,
             "file_blob_sha1": dict(UPSTREAM_FILE_BLOBS)}
    except Exception:
        return {"path": "reference_reimplementation", "upstream_repo": UPSTREAM_REPO,
                "files": list(UPSTREAM_FILES), "pinned": UPSTREAM_PIN, "pin_kind": "immutable_commit",
             "commit_sha": UPSTREAM_COMMIT, "commit_date": UPSTREAM_COMMIT_DATE,
             "file_blob_sha1": dict(UPSTREAM_FILE_BLOBS),
                "warning": "upstream not importable in this environment; results carry "
                           "model_id suffix .reference and must not be read as CDSI runs"}


# --------------------------------------------------------------------- linear algebra
def rref(mat, tol=ZERO_TOL):
    """Row-reduced echelon form with an explicit zero threshold (PG1 uses 1e-10)."""
    a = [list(map(float, row)) for row in mat]
    rows, cols = len(a), (len(a[0]) if a else 0)
    piv, pr = [], 0
    for c in range(cols):
        sel = max(range(pr, rows), key=lambda r: abs(a[r][c]), default=None) if pr < rows else None
        if sel is None or abs(a[sel][c]) <= tol:
            continue
        a[pr], a[sel] = a[sel], a[pr]
        p = a[pr][c]
        a[pr] = [v / p for v in a[pr]]
        for r in range(rows):
            if r != pr and abs(a[r][c]) > tol:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[pr])]
        piv.append(c)
        pr += 1
    return a, piv


def nullity(mat, tol=ZERO_TOL) -> tuple[int, list[list[float]]]:
    a, piv = rref(mat, tol)
    cols = len(a[0]) if a else 0
    free = [c for c in range(cols) if c not in piv]
    basis = []
    for f in free:
        v = [0.0] * cols
        v[f] = 1.0
        for i, pc in enumerate(piv):
            v[pc] = -a[i][f]
        basis.append(v)
    return len(free), basis


def matmul(x, y):
    n, k, m = len(x), len(y), len(y[0])
    out = [[0.0] * m for _ in range(n)]
    for i in range(n):
        ri = x[i]
        for j in range(k):
            v = ri[j]
            if v:
                yr = y[j]
                out[i] = [a + v * b for a, b in zip(out[i], yr)]
    return out


def transpose(x):
    return [list(r) for r in zip(*x)]


# --------------------------------------------------------------------- BarNet reference
class BarNetReference:
    """Small-N tension-only bar network: the M1 object model, standard library only."""

    model_id = "cdsi.barnet.reference"

    def __init__(self, nodes: list[tuple[float, float]], edges: list[tuple[int, int]],
                 k: float = 1.0, area: float = 1.0, l0: float | None = None):
        self.nodes = [tuple(map(float, n)) for n in nodes]
        self.edges = [tuple(e) for e in edges]
        self.k, self.area = float(k), float(area)
        self.l0 = self.lengths() if l0 is None else [float(l0)] * len(self.edges)

    def lengths(self) -> list[float]:
        return [math.dist(self.nodes[u], self.nodes[v]) for u, v in self.edges]

    def tensions(self, disp: list[tuple[float, float]] | None = None) -> list[float]:
        pos = [(n[0] + (d[0] if d else 0.0), n[1] + (d[1] if d else 0.0))
               for n, d in zip(self.nodes, disp or [None] * len(self.nodes))]
        out = []
        for (u, v), l0 in zip(self.edges, self.l0):
            l = math.dist(pos[u], pos[v])
            out.append(max(0.0, self.k * (l - l0)))          # tension-only
        return out

    def compatibility(self):
        """Linearised compatibility matrix B (E x 2N) with bar extensions e = B u, matching the
        M1 symbol contract; Km = B^T W B is then (2N x 2N)."""
        n, e = len(self.nodes), len(self.edges)
        B = [[0.0] * (2 * n) for _ in range(e)]
        for j, (u, v) in enumerate(self.edges):
            dx, dy = self.nodes[v][0] - self.nodes[u][0], self.nodes[v][1] - self.nodes[u][1]
            l = math.hypot(dx, dy) or 1.0
            cx, cy = dx / l, dy / l
            B[j][2 * u], B[j][2 * u + 1] = -cx, -cy
            B[j][2 * v], B[j][2 * v + 1] = cx, cy
        return B

    def material_stiffness(self):
        B = self.compatibility()
        W = [[self.k * self.area * (self.l0[j] / max(self.lengths()[j], 1e-12)) if j == i else 0.0
              for i in range(len(self.edges))] for j in range(len(self.edges))]
        return matmul(matmul(transpose(B), W), B)

    def geometric_stiffness(self):
        """Ksigma from the tension state of the reference configuration (M1 planar form)."""
        n = len(self.nodes)
        K = [[0.0] * (2 * n) for _ in range(2 * n)]
        T = self.tensions()
        for j, (u, v) in enumerate(self.edges):
            l = self.lengths()[j] or 1.0
            cx, cy = (self.nodes[v][0] - self.nodes[u][0]) / l, (self.nodes[v][1] - self.nodes[u][0]) / l
            c = [[cx * cx, cx * cy], [cy * cx, cy * cy]]
            for a in range(2):
                for b in range(2):
                    val = T[j] / l * c[a][b]
                    K[2 * u + a][2 * u + b] += val
                    K[2 * v + a][2 * v + b] += val
                    K[2 * u + a][2 * v + b] -= val
                    K[2 * v + a][2 * u + b] -= val
        return K

    def total_stiffness(self):
        Km, Ks = self.material_stiffness(), self.geometric_stiffness()
        return [[a + b for a, b in zip(ra, rb)] for ra, rb in zip(Km, Ks)]

    # ---- PG1 / PG2 style structural accounting
    def mode_decomposition(self):
        """Null space of K split into rigid-body motions and internal soft modes.

        Counted as nullity - rank(rigid modes projected into the null space). Projecting each
        RREF basis vector separately would over-count, because RREF returns a *mixed* basis:
        a vector can be rigid + mechanism at once, so per-vector residuals are not a dimension.

        Plan 四 forbids calling these zero modes gauge freedom; counts and residuals only.
        """
        K = self.total_stiffness()
        dim, basis = nullity(K)
        rb = rigid_body_basis(self.nodes)
        ons = _gram_schmidt(basis)
        coords = []
        for rv in rb:
            coords.append([_dot(rv, q) for q in ons])
        rank_rigid_in_null = _rank(coords)
        internal = dim - rank_rigid_in_null
        res = _closure_residual(K, basis)
        return {"dof": len(K), "bars": len(self.edges), "nodes": len(self.nodes),
                "rank_K": len(K) - dim, "nullity_K": dim,
                "maxwell_count": len(K) - len(self.edges) - _rigid_dim(len(self.nodes)),
                "rigid_candidates": len(rb), "rigid_in_null_rank": rank_rigid_in_null,
                "internal_soft_modes": internal,
                "closure_residual_max": res, "closure_ok": res < CLOSURE_TOL,
                "notes": ["planar nets: rigid dim = 3 (2 translations + 1 rotation)",
                           "square z=4 nets carry sub-extensive soft modes; a Maxwell count "
                           "does not establish rigidity (M1 contract)"],
                "provenance": cdsi_provenance()}


def _rigid_dim(n_nodes: int, dim: int = 2) -> int:
    return dim + (1 if dim == 2 else 3) if n_nodes > 1 else 0


def rigid_body_basis(nodes: list[tuple[float, float]], dim: int = 2) -> list[list[float]]:
    """Infinitesimal rigid motions of the net: 2 (or 3) translations plus the rotation about
    the centroid, expressed in the 2N-dimensional displacement space."""
    n = len(nodes)
    out = []
    for d in range(dim):
        v = [0.0] * (dim * n)
        for i in range(n):
            v[dim * i + d] = 1.0
        out.append(v)
    if n > 1 and dim == 2:
        cx = sum(pt[0] for pt in nodes) / n
        cy = sum(pt[1] for pt in nodes) / n
        v = [0.0] * (2 * n)
        for i, (x, y) in enumerate(nodes):
            v[2 * i], v[2 * i + 1] = -(y - cy), (x - cx)
        out.append(v)
    return out


def _norm(v):
    return math.sqrt(sum(x * x for x in v))


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _gram_schmidt(vecs, tol=ZERO_TOL) -> list[list[float]]:
    out = []
    for v in vecs:
        w = list(v)
        for q in out:
            f = _dot(w, q)
            w = [a - f * b for a, b in zip(w, q)]
        nw = _norm(w)
        if nw > tol:
            out.append([x / nw for x in w])
    return out


def _rank(rows, tol=1e-8) -> int:
    _, piv = rref([list(r) for r in rows], tol)
    return len(piv)


def _closure_residual(K, basis):
    """max_i |sum_j K_ij b_j| / |b|: the closure check demanded by PG2 (< 1e-12)."""
    worst = 0.0
    for b in basis:
        nb = _norm(b)
        if nb < 1e-12:
            continue
        for i in range(len(K)):
            worst = max(worst, abs(_dot(K[i], b)) / nb)
    return worst


# --------------------------------------------------------------------- PG1 / PG2 fixtures
def pg1_four_node_net() -> BarNetReference:
    """4 nodes, 8x8 stiffness, diagonals included: the minimal early-stop singleton PG1 asks for."""
    nodes = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    edges = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3)]
    return BarNetReference(nodes, edges)


def pg1_square_unbraced() -> BarNetReference:
    nodes = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
    return BarNetReference(nodes, edges)


def pg2_triangle_net() -> BarNetReference:
    """Triangular 4-node net (6 bars), PG2's constraint-algebra singleton."""
    nodes = [(0.0, 0.0), (1.0, 0.0), (0.5, math.sqrt(3) / 2), (1.5, math.sqrt(3) / 2)]
    edges = [(0, 1), (1, 2), (2, 0), (1, 3), (2, 3), (3, 0)]
    return BarNetReference(nodes, edges)


def run_l1_fixture(which: str = "all") -> dict:
    """Deterministic structural accounting for the PG1/PG2 singletons (no solver needed)."""
    cases = {"pg1_four_node_braced": pg1_four_node_net,
             "pg1_square_unbraced": pg1_square_unbraced,
             "pg2_triangle_net": pg2_triangle_net}
    out = {}
    for name, factory in cases.items():
        if which not in ("all", name):
            continue
        net = factory()
        out[name] = net.mode_decomposition()
    return out
