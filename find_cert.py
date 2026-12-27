"""Search for integer separation certificates.

Usage: python find_cert.py 11,445,2,0,100
The arguments give n, excluded rank K, maximal degree h+l, low, high.
Endpoints are in ten-thousandths. Further rows may follow.
Run with --all to search the eighteen intervals of the paper.

The proof uses only the stored integers with certcheck.py. Solver
output can vary across machines. Newly recovered certificates go
in a separate directory and must pass integer verification.
"""

import gzip
import json
import os
import pathlib

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"
os.environ.setdefault("RAYON_NUM_THREADS", "1")
import math
import sys
from functools import lru_cache
from itertools import combinations_with_replacement as cwr
from itertools import permutations
from math import comb
from math import factorial as fac

import clarabel as cl
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp


def C(n, k):
    return comb(n, k) if n >= k >= 0 else 0


@lru_cache(None)
def kw(j, t, n):
    return sum(
        C(n - t, j - z) * 3 ** (j - z) * C(t, z) * (-1) ** z for z in range(j + 1)
    )


@lru_cache(None)
def g(h, l, a, b, c, d, e):
    if c + d < h or e < 0:
        return 0
    p = sum(C(c, z) * 2**z * C(d, h - z) * (-1) ** (h - z) for z in range(h + 1))
    q = sum(
        C(c + d - h, l - j)
        * C(e, l - j)
        * fac(l - j)
        * C(a, j)
        * C(b, j)
        * fac(j)
        * (-1) ** j
        for j in range(l + 1)
    )
    return p * q


class Exam:
    def __init__(self, n, K, pure=True, sigma=0.0, full=2):
        D = 2**n
        s = 4 * K / D
        c0 = 1 - s
        self.n = n
        self.K = K
        self.pure = pure
        types = self.types = []
        cols = {}
        for d in range(0, n + 1, 2):
            for a, b, c in cwr(range(n + 1 - d), 3):
                e = n - a - b - c - d
                if e < 0 or pure and 1 in (a + b + d, a + c + d, b + c + d):
                    continue
                m = len(cols)
                cols[(a, b, c, d)] = m
                for aa, bb, cc in set(permutations((a, b, c))):
                    types.append(
                        (aa, bb, cc, d, e, bb + cc + d, aa + cc + d, aa + bb + d, m)
                    )
        self.cols = cols
        nn = self.size = len(cols)
        self.eq = {}
        self.ineq = {}
        self.psd = {}
        units = np.eye(nn + 1)[:-1]
        z = self.z = lambda a, b, c, d=0: (
            units[cols[(*sorted((a, b, c)), d)]]
            if (*sorted((a, b, c)), d) in cols
            else np.zeros(nn + 1)
        )
        u = np.array([z(0, 0, t) for t in range(n + 1)])
        self.u = u
        self.eq["one"] = u[0].copy()
        self.eq["one"][-1] = -1
        self.eq["KL"] = sum((3 * n - 4 * t) * s * u[t] for t in range(n + 1)) - 4 * u[1]

        def adj(k):
            return z(1, k - 1, 0)

        for k in range(n + 1):
            v = [t for t in types if t[7] == k]
            self.eq["idem" + str(k)] = sum((s * units[m] for *_, m in v), -4 * u[k])
            self.eq["ins" + str(k)] = sum(
                (s * (k - 2 * d) * units[m] for a, b, c, d, e, i, j, k1, m in v),
                -4 * adj(k),
            )
            self.eq["out" + str(k)] = sum(
                (
                    s * (3 * (n - k) - 4 * c) * units[m]
                    for a, b, c, d, e, i, j, k1, m in v
                ),
                -4 * adj(k + 1),
            )
            self.ineq["u" + str(k)] = u[k]
            self.ineq["flip" + str(k)] = sum(
                (-1) ** t * kw(k, t, n) * u[t] for t in range(n + 1)
            )
            self.ineq["B" + str(k)] = (
                sum(s * kw(k, t, n) * u[t] for t in range(n + 1)) - 4 * u[k]
            )
        if sigma > 0 and not pure:
            self.ineq["sigma"] = n * sigma**2 * u[0] - u[1]
        for f in [0, 1]:
            for j in range(n):
                A = lambda t: (-1) ** (f * t) * kw(j, t, n - 1)
                row = A(0) * (n * c0 * c0 * u[0] + (4 * s - 1) * u[1])
                row += s * s * sum((n - t) * A(t) * u[t] for t in range(1, n))
                row -= 2 * s * s * sum(A(t) * z(1, t, 0) for t in range(n))
                self.ineq[f"R{f}{j}"] = row
        for omit in [0, 1]:
            N = n - omit
            for h in range(N + 1):
                for l in range((N - h) // 2 + 1):
                    if full < 8 and h + l > full:
                        continue
                    w0 = h + l
                    size = N - w0 - l + 1
                    for f in [0, 1]:
                        for b0 in [0, 1]:
                            mat = np.zeros((size, size, nn + 1))
                            for a, b, c, d, e, i, j, k, m in types:
                                if e < omit or not (
                                    w0 <= i <= N - l and w0 <= j <= N - l
                                ):
                                    continue
                                elem = g(h, l, a, b, c, d, e - omit)
                                if not elem:
                                    continue
                                v = (s if omit else s / 4) * (-1) ** (f * k)
                                if b0:
                                    v = (
                                        (1.0 + (sigma if omit else 0.0))
                                        if k == 0
                                        else 0.0
                                    ) - v
                                mat[i - w0, j - w0, m] += elem * (e if omit else 1) * v
                            label = (omit, h, l, f, b0)
                            use = np.where(np.linalg.norm(mat, axis=(1, 2)) > 0)[0]
                            mat = mat[use][:, use]
                            if len(mat) == 0:
                                continue
                            if len(mat) == 1:
                                self.ineq[label] = mat[0, 0]
                            else:
                                self.psd[label] = mat

    def prepare(self):
        # Normalize by row scales, eliminate equalities.
        self.En = list(self.eq)
        self.Ln = list(self.ineq)
        E = np.array(list(self.eq.values()))
        I = np.array(list(self.ineq.values()))
        scale = np.linalg.norm(E, axis=1)
        scale[scale < 1e-10] = 1
        E = E / scale[:, None]
        self.E = E
        self.x0 = la.lstsq(E[:, :-1], -E[:, -1], cond=1e-10)[0]
        assert np.linalg.norm(E[:, :-1] @ self.x0 + E[:, -1]) < 1e-5
        self.Z = la.null_space(E[:, :-1], rcond=1e-10)
        L = self.Z.shape[1]
        X = np.zeros((self.size + 1, L + 1))
        X[:-1, :-1] = self.Z
        X[:-1, -1] = self.x0
        X[-1, -1] = 1
        self.X = X
        A = []
        self.parts = []

        def add(label, vs, scale, cone):
            self.parts.append((label, vs, scale, cone))
            A.append((vs @ X) / scale)

        scale = np.linalg.norm(I @ X, axis=1, keepdims=True)
        scale[scale < 1e-9] = 1
        add("ineq", I, scale, cl.NonnegativeConeT(len(I)))
        for t, mat in self.psd.items():
            r, c = np.tril_indices(len(mat))
            v = mat[c, r].copy()
            v[r != c] *= math.sqrt(2)
            z = np.linalg.norm(v @ X)
            if z < 1e-10:
                continue
            add(t, v, z / len(mat), cl.PSDTriangleConeT(len(mat)))
        self.A = np.concatenate(A)
        self.cones = [z[-1] for z in self.parts]


def data(n, k, b, f, low=0, mask=None):
    m = Exam(n, k, False, b, f)
    m.b = b
    m.low = low
    if low:
        m.ineq["low"] = m.u[1] - n * low**2 * m.u[0]
    if mask is not None:
        m.psd = {t: z for t, z in m.psd.items() if mask(t)}
    return m


def dense_test(m, verbose=False, tol=1e-9):
    m.prepare()
    L = m.Z.shape[1]
    M = m.A[:, :-1]
    q = m.A[:, -1]
    weights = []
    for t, V, scale, cone in m.parts:
        if t == "ineq":
            weights += list(np.ones(len(V)))
        else:
            f = len(m.psd[t])
            weights += list(
                (np.tril_indices(f)[0] == np.tril_indices(f)[1]).astype(float)
            )
    W = np.array(weights)
    A = sp.csc_matrix(np.column_stack((-M, W)))
    c = np.zeros(L + 1)
    c[-1] = -1
    opts = cl.DefaultSettings()
    opts.verbose = verbose
    opts.max_iter = 120
    opts.max_threads = 1
    opts.chordal_decomposition_enable = False
    opts.tol_gap_abs = opts.tol_gap_rel = opts.tol_feas = tol
    opts.reduced_tol_gap_abs = tol * 50
    opt = cl.DefaultSolver(sp.csc_matrix((L + 1, L + 1)), c, A, q, m.cones, opts)
    sol = m.sol = opt.solve()
    u = np.array(sol.z)
    m.solution = m.x0 + m.Z @ np.array(sol.x[:-1])
    print(
        m.n,
        m.K,
        m.low,
        m.b,
        sol.status,
        "margin",
        f"{sol.x[-1]:.7g}",
        f"{u @ q:.7g}",
        "res",
        f"{np.max(abs(u @ M)):.4g}",
        f"{sol.r_prim:.5g}",
        flush=True,
    )
    return u @ q


def dense_analyze(m):
    u = np.array(m.sol.z)
    m.D = {}
    for t, V, scale, cone in m.parts:
        y = u[: len(V)].copy()
        u = u[len(V) :]
        if t == "ineq":
            m.D[t] = np.maximum(y, 0) / scale.ravel()
        else:
            a = np.zeros(m.psd[t].shape[:2])
            ix = np.tril_indices(len(a))
            y[ix[0] != ix[1]] /= math.sqrt(2)
            a[ix] = y / scale
            a = a + np.tril(a, -1).T
            ev, U = la.eigh(a)
            m.D[t] = U * np.sqrt(np.maximum(0, ev))
    d = [(np.sum(mat**2), t) for t, mat in m.D.items() if t != "ineq"]
    d.sort(reverse=True)
    print(
        "trace",
        [(str(t).replace(", ", "").strip("()"), float("%.1g" % z)) for z, t in d[:10]],
    )
    return d


def sparse_test(m, verbose=False, tol=1e-9):
    m.prepare()
    L = m.size
    ME = m.E
    M = np.vstack([v / s for t, v, s, c in m.parts])
    M = np.vstack([ME, M])
    q = M[:, -1]
    M = M[:, :-1]
    weights = [0.0] * len(m.En)
    for t, V, scale, cone in m.parts:
        if t == "ineq":
            weights += list(np.ones(len(V)))
        else:
            f = len(m.psd[t])
            weights += list(
                (np.tril_indices(f)[0] == np.tril_indices(f)[1]).astype(float)
            )
    W = np.array(weights)
    A = sp.csc_matrix(np.column_stack((-M, W)))
    c = np.zeros(L + 1)
    c[-1] = -1
    opts = cl.DefaultSettings()
    opts.verbose = verbose
    opts.max_iter = 120
    opts.max_threads = 1
    opts.chordal_decomposition_enable = False
    opts.tol_gap_abs = opts.tol_gap_rel = opts.tol_feas = tol
    opts.reduced_tol_gap_abs = tol * 50
    opt = cl.DefaultSolver(
        sp.csc_matrix((L + 1, L + 1)),
        c,
        A,
        q,
        [cl.ZeroConeT(len(m.En))] + m.cones,
        opts,
    )
    sol = m.sol = opt.solve()
    u = np.array(sol.z)
    m.solution = np.array(sol.x[:-1])
    print(
        m.n,
        m.K,
        m.low,
        m.b,
        sol.status,
        "margin",
        f"{sol.x[-1]:.7g}",
        f"{u @ q:.7g}",
        "res",
        f"{np.max(abs(u @ M)):.4g}",
        f"{sol.r_prim:.5g}",
        flush=True,
    )
    return u @ q


def sparse_analyze(m):
    u = np.array(m.sol.z)[len(m.En) :]
    m.D = {}
    for t, V, scale, cone in m.parts:
        y = u[: len(V)].copy()
        u = u[len(V) :]
        if t == "ineq":
            m.D[t] = np.maximum(y, 0) / scale.ravel()
        else:
            a = np.zeros(m.psd[t].shape[:2])
            ix = np.tril_indices(len(a))
            y[ix[0] != ix[1]] /= math.sqrt(2)
            a[ix] = y / scale
            a = a + np.tril(a, -1).T
            ev, U = la.eigh(a)
            m.D[t] = U * np.sqrt(np.maximum(0, ev))
    d = [(np.sum(mat**2), t) for t, mat in m.D.items() if t != "ineq"]
    d.sort(reverse=True)
    print(
        "trace",
        [(str(t).replace(", ", "").strip("()"), float("%.1g" % z)) for z, t in d[:10]],
    )
    return d


def packedlabel(k):
    return k if isinstance(k, str) else "".join(map(str, k))


def qr_refine(m, drop=0, steps=4):
    keys = list(m.D)[1:]
    G = np.array(list(m.ineq.values()))[:, :-1]
    E0 = np.array(list(m.eq.values()))[1:, :-1]
    En = [np.linalg.norm(x) for x in E0]
    E = E0 / np.maximum(1e-20, En)[:, None]
    V = {t: m.psd[t][:, :, :-1].reshape(-1, m.size) for t in keys}
    # Use columns of Gram factors as coordinates throughout.
    d = m.D
    lam = np.sqrt(d["ineq"])
    d["ineq"] = lam
    if drop > 0:
        for h in keys:
            H = d[h]
            sc = np.linalg.norm(V[h]) * np.linalg.norm(H, axis=0) ** 2
            H[:, sc <= drop] = 0
        lam[np.linalg.norm(G, axis=1) * lam**2 <= drop] = 0.0

    def coef():
        x = d["ineq"] ** 2 @ G
        for t, v in V.items():
            x += (d[t] @ d[t].T).ravel() @ v
        return x

    for rep in range(steps + 1):
        x = coef()
        eq = la.lstsq(E[:, 1:].T, -x[1:], cond=1e-11)[0]
        y = x + eq @ E
        test = y[0] + 12 * (1 << m.n) * np.max(abs(y[1:]))
        print(
            "res",
            rep,
            f"{y[0]:.6g}",
            f"{np.max(abs(y[1:])):.4g}",
            f"{test:.6g}",
            flush=True,
        )
        if rep == steps or (rep >= 1 and y[0] < 0 and test < 0.97 * y[0]):
            break
        vs = [(2 * d["ineq"])[:, None] * G]
        for t, v in V.items():
            H = d[t]
            p = len(H)
            vs.append((2 * H.T @ v.reshape(p, -1)).reshape(p * p, -1))
        J = np.vstack(vs)
        W = np.linalg.norm(J, axis=1)
        W = np.maximum(W, 1e-4)
        J = J / W[:, None]
        active0 = np.max(abs(J), axis=1) > 1e-16
        M = J[active0] @ m.Z
        # min-norm correction in projected space using QR
        L = la.lstsq(M.T, -x @ m.Z, cond=1e-10, lapack_driver="gelsy")[0]
        D = np.zeros(len(W))
        D[active0] = L
        D = D / W
        d["ineq"] += D[: len(G)]
        D = D[len(G) :]
        for t, v in V.items():
            H = d[t]
            p = len(H)
            H.T[:] += D[: p * p].reshape(p, p)
            D = D[p * p :]
    return eq / np.maximum(1e-20, En), test


def regularized_refine(m, drop=0, steps=4):
    keys = list(m.D)[1:]
    G = np.array(list(m.ineq.values()))[:, :-1]
    E0 = np.array(list(m.eq.values()))[1:, :-1]
    En = [np.linalg.norm(x) for x in E0]
    E = E0 / np.maximum(1e-20, En)[:, None]
    V = {t: m.psd[t][:, :, :-1].reshape(-1, m.size) for t in keys}
    # Use columns of Gram factors as coordinates throughout.
    d = m.D
    lam = np.sqrt(d["ineq"])
    d["ineq"] = lam
    if drop > 0:
        for h in keys:
            H = d[h]
            sc = np.linalg.norm(V[h]) * np.linalg.norm(H, axis=0) ** 2
            H[:, sc <= drop] = 0
        lam[np.linalg.norm(G, axis=1) * lam**2 <= drop] = 0.0

    def coef():
        x = d["ineq"] ** 2 @ G
        for t, v in V.items():
            x += (d[t] @ d[t].T).ravel() @ v
        return x

    W = np.concatenate(
        [np.linalg.norm(G, axis=1)]
        + [np.full(len(v), np.max(np.linalg.norm(v, axis=1))) for v in V.values()]
    )
    W = np.sqrt(np.maximum(1e-12, W))
    for rep in range(steps + 1):
        x = coef()
        eq = la.lstsq(E[:, 1:].T, -x[1:], cond=1e-11)[0]
        y = x + eq @ E
        test = y[0] + 12 * (1 << m.n) * np.max(abs(y[1:]))
        print(
            "res",
            rep,
            f"{y[0]:.6g}",
            f"{np.max(abs(y[1:])):.4g}",
            f"{test:.6g}",
            flush=True,
        )
        if (
            rep == steps
            or (rep >= 1 and y[0] < 0 and test < 0.7 * y[0])
            or (rep >= 2 and y[0] > 0 and test < 2 * y[0])
        ):
            break
        vs = [(2 * d["ineq"])[:, None] * G]
        for t, v in V.items():
            H = d[t]
            p = len(H)
            vs.append((2 * H.T @ v.reshape(p, -1)).reshape(p * p, -1))
        J = np.vstack(vs)
        J /= W[:, None]
        np.max(abs(J), axis=1) > 1e-16
        M = J @ m.Z
        B = M.T @ M
        B.flat[:: len(B) + 1] += max(2e-16, np.max(abs(y[1:])) * 0.1)
        L = M @ la.solve(B, -x @ m.Z, assume_a="pos", check_finite=False)
        print("deltasq", L @ L, flush=True)
        D = L / W
        d["ineq"] += D[: len(G)]
        D = D[len(G) :]
        for t, v in V.items():
            H = d[t]
            p = len(H)
            H.T[:] += D[: p * p].reshape(p, p)
            D = D[p * p :]
    return eq / np.maximum(1e-20, En), test


def quant(m, coeff):
    R = 10 ** (17 if m.n in (11, 13) else 23)
    p = 2 ** (m.n - 2)
    Q = 10000
    ans = {}

    def rn(x):
        return int(round(x))

    for tag, vv in [(k, v) for k, v in zip(m.En[1:], coeff)] + [
        (k, v**2) for k, v in zip(m.Ln, m.D["ineq"])
    ]:
        if isinstance(tag, tuple):
            sc = 4 * p * Q
        elif tag.startswith(("KL", "idem", "out", "ins", "B")):
            sc = p
        elif tag in ["sigma", "low"]:
            sc = Q**2
        elif tag.startswith("R"):
            sc = p**2
        else:
            sc = 1
        a = rn(vv * R**2 / sc)
        if a:
            ans[packedlabel(tag)] = a
    for tag, H in m.D.items():
        if tag == "ineq":
            continue
        mat = [[rn(u * (R / math.sqrt(4 * p * Q))) for u in a] for a in H.T]
        mat = [a for a in mat if any(a)]
        if mat:
            ans[packedlabel(tag)] = mat
    return [m.n, m.K, rn(m.low * Q), rn(m.b * Q), ans]


def run(row, save=True):
    n, k, f, lo, hi = row.split(",")
    m = data(int(n), int(k), int(hi) * 0.0001, int(f), int(lo) * 0.0001)
    dense = m.n in (11, 13)
    test, analyze = (
        (dense_test, dense_analyze) if dense else (sparse_test, sparse_analyze)
    )
    val = test(m, tol=1e-9)
    if val >= -1e-8:
        raise ValueError("No separation found at this tolerance")
    analyze(m)
    if dense or m.n == 15 and int(lo) > 0:
        coeff, sgn = qr_refine(m, steps=5 if dense else 7)
    else:
        coeff, sgn = regularized_refine(m, steps=13)
    if sgn >= 0:
        raise ValueError("Correction failed to separate")
    if save and sgn < 0:
        q = quant(m, coeff)
        import certcheck

        certcheck.test(q)
        p = pathlib.Path("recovered")
        p.mkdir(exist_ok=True)
        with gzip.open(
            p / (row.replace(",", "-") + ".json.gz"), "wt", encoding="utf8"
        ) as fd:
            json.dump(q, fd, separators=(",", ":"))
        print("saved", row, flush=True)
    return m


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    rows = sys.argv[1:]
    if rows == ["--all"]:
        rows = [
            f"{n},{k},2,{a},{b}"
            for n, k, pts in [
                (11, 445, [0, 100, 200, 650]),
                (13, 1816, [0, 40, 80, 120, 200, 600]),
                (15, 7380, [0, 40, 90, 150, 520]),
                (17, 29880, [0, 50, 110, 445]),
                (19, 120670, [0, 45, 90, 440]),
            ]
            for a, b in zip(pts, pts[1:])
        ]
    if not rows:
        raise SystemExit(__doc__)
    for row in rows:
        import gc

        run(row)
        gc.collect()
