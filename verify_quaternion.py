"""Portable pure-stdlib verifier for the R41, R49, D2.R41.14.15, and D2.R49.13.15 mechanism closures.

Mathematical claims verified:
  Claim Q1 (Parent Quaternion Orders & Centralizer Annihilation — R41 and R49):
    Independently verifies quaternion-order axioms on evidence/ORDERS.json, rebuilds all 171 (R41)
    and 231 (R49) connecting ideal products and normalized Gram forms from evidence/IDEAL_R41.json
    and evidence/IDEAL_R49.json, recounts all unit weights and good-prime Brandt operators, verifies
    two-sided primary radical ideals and involutions (including W2), binds all native slots to the
    literal census members in data/census75.json, confirms non-isometry, and verifies exact
    square-free annihilating polynomials and divided-difference centralizer annihilations across
    all native slot pairs (confirming good-prime obstruction and W2 annihilation -> all-degree theta
    equality). Also cross-checks evidence/BRANDT_PAIRS.json non-isometric functional collisions.

  Claim Q2 (R41 Archive Join — 171 Profiles & Both Eight-Slot Member Sets):
    Validates the 18-ideal bijection in evidence/QUATERNION_JOINS.json against the archived
    Eichler (7, 22) table (evidence/QUATERNION_ARCHIVE_REFS.json): all 171 connecting-ideal theta
    profiles through norm 40 (raw 80), all three normalizer involutions (W2, W7, W11), and both
    eight-slot member sets for native IDs 82 and 83.

  Claim Q3 (R49 Oriented Edge Diagram, W83 Action, 84 Translates at 3 & Order Reversal):
    Exhaustively enumerates all 15 nonzero binary vectors to confirm exactly 2 index-2 maximal
    overorders (disc 83), verifies all 8 vertex ideal classes and unit counts, verifies BOTH source
    and target endpoints of all 21 oriented edges directly, checks the W83 action on both all 21
    edges and all 8 vertices, validates all 84 (21 x 4) translates at 3, and verifies the exact
    reversal of archive member order (archive ((0,5),(12,18)) -> native (99,98), plus OUT_FPC_83
    Hessian bindings).

  Claim Q4 (Odd-Child Maps & Unique-Shadow Closure — D2.R41.14.15 and D2.R49.13.15):
    Verifies explicit index-2 even-sublattice bases and unimodular parent maps in
    data/audit58_witnesses.json binding D2.R41.14.15 (1301,1302) -> R41 (82,83) and
    D2.R49.13.15 (1305,1306) -> R49 (98,99), verifies elementary abelian 2-primary discriminant
    groups D_2 and exhaustive 15-vector unique-shadow count r = 1 on all four parent members, and
    explicitly reconstructs each unique odd overlattice P + Z(v/2) to confirm integral isometry
    with the literal child Gram.

Usage:
  python -I -S -B verify_quaternion.py [--data-dir DIR] [--allow-basis-change] [--out REPORT.json]

Zero external dependencies (Python 3.10+ standard library only). Author pseudonym: bigjokker.
"""
from __future__ import annotations

import argparse
import json
import math
import platform
import sys
import time
from collections import Counter
from datetime import datetime, timezone
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


def console_hwnd() -> int | None:
    if platform.system() != "Windows":
        return None
    try:
        import ctypes
        return int(ctypes.windll.kernel32.GetConsoleWindow())
    except Exception:
        return -1


def need(ok: bool, msg: str) -> None:
    if not ok:
        raise ValueError(msg)


# ---- Exact integer / rational linear algebra, Column-HNF, LLL, Poly GCD, Ellipsoid ----

def mat_mul(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
    m, k, n = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)] for i in range(m)]


def mat_T(A: list[list[int]]) -> list[list[int]]:
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def mat_add(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_scale(c: int, A: list[list[int]]) -> list[list[int]]:
    return [[c * x for x in row] for row in A]


def eye(n: int) -> list[list[int]]:
    return [[int(i == j) for j in range(n)] for i in range(n)]


def zeros(m: int, n: int) -> list[list[int]]:
    return [[0] * n for _ in range(m)]


def congr(G: list[list[int]], U: list[list[int]]) -> list[list[int]]:
    return mat_mul(mat_T(U), mat_mul(G, U))


def det4(M: list[list[int]]) -> int:
    need(len(M) == 4 and all(len(r) == 4 and all(type(x) is int for x in r) for r in M), "expected 4x4 int matrix")
    r0, r1, r2, r3 = M
    m01 = r0[0] * r1[1] - r0[1] * r1[0]
    m02 = r0[0] * r1[2] - r0[2] * r1[0]
    m03 = r0[0] * r1[3] - r0[3] * r1[0]
    m12 = r0[1] * r1[2] - r0[2] * r1[1]
    m13 = r0[1] * r1[3] - r0[3] * r1[1]
    m23 = r0[2] * r1[3] - r0[3] * r1[2]
    n23 = r2[2] * r3[3] - r2[3] * r3[2]
    n13 = r2[1] * r3[3] - r2[3] * r3[1]
    n12 = r2[1] * r3[2] - r2[2] * r3[1]
    n03 = r2[0] * r3[3] - r2[3] * r3[0]
    n02 = r2[0] * r3[2] - r2[2] * r3[0]
    n01 = r2[0] * r3[1] - r2[1] * r3[0]
    return m01 * n23 - m02 * n13 + m03 * n12 + m12 * n03 - m13 * n02 + m23 * n01


def inv_unimodular4(U: list[list[int]]) -> list[list[int]]:
    d = det4(U)
    need(abs(d) == 1, "expected unimodular 4x4")

    def det3(m):
        return (
            m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
        )

    inv = [[0] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            sub = [[U[r][c] for c in range(4) if c != j] for r in range(4) if r != i]
            inv[j][i] = ((-1 if (i + j) % 2 else 1) * det3(sub)) // d
    need(mat_mul(U, inv) == eye(4), "unimodular inverse check")
    return inv


def mat_inv_frac(M: list[list[int]]) -> list[list[Fraction]]:
    n = len(M)
    aug = [[Fraction(M[i][j]) for j in range(n)] + [Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if aug[r][col] != 0), None)
        need(piv is not None, "singular matrix")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [x / pv for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(2 * n)]
    return [row[n:] for row in aug]


def egcd(a: int, b: int) -> tuple[int, int, int]:
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        return -old_r, -old_s, -old_t
    return old_r, old_s, old_t


def col_hnf_fullrank(M: list[list[int]]) -> list[list[int]]:
    """Exact integer column Hermite Normal Form of a full-row-rank m x k integer matrix."""
    m = len(M)
    k = len(M[0])
    A = [row[:] for row in M]
    pcol = k - 1
    for r in range(m - 1, -1, -1):
        nz = [c for c in range(pcol + 1) if A[r][c] != 0]
        need(bool(nz), "matrix does not have full row rank")
        best = min(nz, key=lambda c: abs(A[r][c]))
        if best != pcol:
            for i in range(m):
                A[i][best], A[i][pcol] = A[i][pcol], A[i][best]
        for c in range(pcol):
            if A[r][c] != 0:
                g, u, v = egcd(A[r][pcol], A[r][c])
                a0 = A[r][pcol] // g
                b0 = A[r][c] // g
                for i in range(m):
                    xp, xc = A[i][pcol], A[i][c]
                    A[i][pcol] = u * xp + v * xc
                    A[i][c] = -b0 * xp + a0 * xc
        if A[r][pcol] < 0:
            for i in range(m):
                A[i][pcol] = -A[i][pcol]
        piv = A[r][pcol]
        for c in range(pcol + 1, k):
            q = A[r][c] // piv
            if q != 0:
                for i in range(m):
                    A[i][c] -= q * A[i][pcol]
        pcol -= 1
    res = [row[k - m:] for row in A]
    for i in range(m):
        need(res[i][i] > 0, "HNF positive pivot")
        for j in range(i):
            need(res[i][j] == 0, "HNF upper triangular")
        for j in range(i + 1, m):
            need(0 <= res[i][j] < res[i][i], "HNF reduced off-diagonal")
    return res


def exact_udut(G: list[list[int]]) -> tuple[list[Fraction], list[list[Fraction]]]:
    n = len(G)
    A = [[Fraction(int(G[i][j])) for j in range(n)] for i in range(n)]
    d = [Fraction(0)] * n
    u = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for i in range(n):
        piv = A[i][i]
        need(piv > 0, "Gram not positive definite")
        d[i] = piv
        for j in range(i + 1, n):
            u[i][j] = A[i][j] / piv
        for r in range(i + 1, n):
            for c in range(r, n):
                val = A[r][c] - piv * u[i][r] * u[i][c]
                A[r][c] = A[c][r] = val
    return d, u


def lll_reduce_gram(G: list[list[int]]) -> tuple[list[list[int]], list[list[int]]]:
    n = len(G)
    B_g = [row[:] for row in G]
    U = eye(n)

    def gso(M):
        mu = [[Fraction(0)] * n for _ in range(n)]
        B = [Fraction(0)] * n
        for i in range(n):
            for j in range(i):
                s = Fraction(M[i][j]) - sum(mu[i][k] * mu[j][k] * B[k] for k in range(j))
                mu[i][j] = s / B[j]
            B[i] = Fraction(M[i][i]) - sum(mu[i][k] ** 2 * B[k] for k in range(i))
            need(B[i] > 0, "Gram not positive definite in LLL")
        return mu, B

    def nearest_int(fr: Fraction) -> int:
        num, den = fr.numerator, fr.denominator
        if num >= 0:
            return (2 * num + den) // (2 * den)
        return -((2 * (-num) + den) // (2 * den))

    k = 1
    while k < n:
        mu, B = gso(B_g)
        for j in range(k - 1, -1, -1):
            q = nearest_int(mu[k][j])
            if q != 0:
                for r in range(n):
                    U[r][k] -= q * U[r][j]
                B_g = congr(G, U)
                mu, B = gso(B_g)
        if B[k] >= (Fraction(3, 4) - mu[k][k - 1] ** 2) * B[k - 1]:
            k += 1
        else:
            for r in range(n):
                U[r][k], U[r][k - 1] = U[r][k - 1], U[r][k]
            B_g = congr(G, U)
            k = max(k - 1, 1)
    need(abs(det4(U)) == 1 and congr(G, U) == B_g, "LLL unimodular check")
    return B_g, U


def theta_counts(G: list[list[int]], max_norm: int) -> dict[int, int]:
    d, u = exact_udut(G)
    den = [math.lcm(*(u[i][j].denominator for j in range(i, 4))) for i in range(4)]
    M = math.lcm(*((d[i] / (den[i] * den[i])).denominator for i in range(4)))
    ws = [int(M * d[i] / (den[i] * den[i])) for i in range(4)]
    rows = [[int(den[i] * u[i][j]) for j in range(4)] for i in range(4)]
    hist = [0] * (max_norm + 1)
    v = [0, 0, 0, 0]

    def go(i: int, rem: int, nz: bool):
        row = rows[i]
        b = row[i]
        shift = sum(row[j] * v[j] for j in range(i + 1, 4))
        rad = math.isqrt(rem // ws[i])
        lo = -((rad + shift) // b)
        hi = (rad - shift) // b
        if not nz and lo < 0:
            lo = 0
        if i == 0:
            w0 = ws[0]
            for z in range(lo, hi + 1):
                if not nz and z == 0:
                    continue
                r0 = rem - w0 * (b * z + shift) ** 2
                hist[max_norm - r0 // M] += 2
            return
        wi = ws[i]
        for z in range(lo, hi + 1):
            v[i] = z
            go(i - 1, rem - wi * (b * z + shift) ** 2, nz or (z != 0))

    hist[0] = 1
    go(3, M * max_norm, False)
    return {k: c for k, c in enumerate(hist) if c}


def short_vectors_targets(G: list[list[int]], max_norm: int, targets: set[int]) -> dict[int, list[tuple[int, ...]]]:
    d, u = exact_udut(G)
    den = [math.lcm(*(u[i][j].denominator for j in range(i, 4))) for i in range(4)]
    M = math.lcm(*((d[i] / (den[i] * den[i])).denominator for i in range(4)))
    ws = [int(M * d[i] / (den[i] * den[i])) for i in range(4)]
    rows = [[int(den[i] * u[i][j]) for j in range(4)] for i in range(4)]
    pts = {t: [] for t in targets}
    v = [0, 0, 0, 0]

    def go(i: int, rem: int):
        row = rows[i]
        b = row[i]
        shift = sum(row[j] * v[j] for j in range(i + 1, 4))
        rad = math.isqrt(rem // ws[i])
        lo = -((rad + shift) // b)
        hi = (rad - shift) // b
        if i == 0:
            w0 = ws[0]
            for z in range(lo, hi + 1):
                r0 = rem - w0 * (b * z + shift) ** 2
                q = max_norm - r0 // M
                if q in pts:
                    pts[q].append((z, v[1], v[2], v[3]))
            return
        wi = ws[i]
        for z in range(lo, hi + 1):
            v[i] = z
            go(i - 1, rem - wi * (b * z + shift) ** 2)

    go(3, M * max_norm)
    return pts


def find_isometry(G1: list[list[int]], G2: list[list[int]]) -> list[list[int]] | None:
    if det4(G1) != det4(G2):
        return None
    G1r, U1 = lll_reduce_gram(G1)
    G2r, U2 = lll_reduce_gram(G2)
    diag2 = [G2r[i][i] for i in range(4)]
    by_norm = short_vectors_targets(G1r, max(diag2), set(diag2))
    cands = [by_norm[m] for m in diag2]
    if any(not c for c in cands):
        return None
    order = sorted(range(4), key=lambda i: len(cands[i]))
    gv_cache = {
        v: tuple(sum(G1r[r][c] * v[c] for c in range(4)) for r in range(4))
        for vecs in by_norm.values()
        for v in vecs
    }
    chosen: list[tuple[int, ...] | None] = [None] * 4
    found: list[list[list[int]]] = []

    def bt(pos: int):
        if found:
            return
        if pos == 4:
            W = [[chosen[c][r] for c in range(4)] for r in range(4)]
            if abs(det4(W)) == 1:
                found.append(W)
            return
        col = order[pos]
        prev = order[:pos]
        for v in cands[col]:
            if all(sum(gv_cache[chosen[pc]][r] * v[r] for r in range(4)) == G2r[pc][col] for pc in prev):
                chosen[col] = v
                bt(pos + 1)
                if found:
                    return
        chosen[col] = None

    bt(0)
    if not found:
        return None
    U = mat_mul(mat_mul(U1, found[0]), inv_unimodular4(U2))
    need(abs(det4(U)) == 1 and congr(G1, U) == G2, "isometry composition check")
    return U


def poly_trim(p: list[Fraction]) -> list[Fraction]:
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_is_squarefree(coeffs_low_to_high: list[int]) -> bool:
    need(len(coeffs_low_to_high) >= 2 and coeffs_low_to_high[-1] == 1, "monic polynomial required")
    need(all(type(c) is int for c in coeffs_low_to_high), "integer polynomial coefficients required")
    a = poly_trim([Fraction(c) for c in coeffs_low_to_high])
    b = poly_trim([Fraction(i * c) for i, c in enumerate(coeffs_low_to_high) if i > 0])
    while b:
        r = a[:]
        db = len(b) - 1
        lb = b[-1]
        while len(r) - 1 >= db and r:
            shift = len(r) - 1 - db
            fac = r[-1] / lb
            for i in range(db + 1):
                r[shift + i] -= fac * b[i]
            r = poly_trim(r)
        a, b = b, r
    return len(a) == 1


def prepare_divided_diff(S: list[list[int]], co: list[int]) -> tuple[list[list[list[int]]], list[list[list[int]]]]:
    """Precompute powers P_a = S^a and Horner quotients Q_r once per operator S, verifying
    that co is monic, square-free over Q, and annihilates S (m(S) == 0).
    Then H_m(S, V) = sum_{r=0}^{d-1} P_{d-1-r} V Q_r for any matrix V!
    """
    h = len(S)
    d = len(co) - 1
    need(poly_is_squarefree(co), "polynomial is not monic square-free")
    ident = eye(h)
    # Build Q_0 = I, Q_1 = S + c_{d-1} I, ..., Q_{d-1}, and verify Q_d = m(S) == 0
    Qs = [ident]
    q = ident
    for c in reversed(co[:-1]):
        q = mat_add(mat_mul(S, q), mat_scale(c, ident))
        Qs.append(q)
    need(all(v == 0 for row in Qs[-1] for v in row), "polynomial does not annihilate S")
    Qs.pop()  # keep Q_0 .. Q_{d-1}
    # Build P_0 = I, P_1 = S, ..., P_{d-1} = S^{d-1}
    Ps = [ident]
    for _ in range(1, d):
        Ps.append(mat_mul(Ps[-1], S))
    return Ps, Qs


def slot_functional_matrix(Ps: list[list[list[int]]], Qs: list[list[list[int]]], i: int, j: int, e_j: int) -> list[list[int]]:
    """Exact H_m(S, e_j E_{j,i}) = e_j * sum_{r=0}^{d-1} col_j(P_{d-1-r}) outer row_i(Q_r)."""
    d = len(Ps)
    h = len(Ps[0])
    out = [[0] * h for _ in range(h)]
    for r in range(d):
        P = Ps[d - 1 - r]
        q_row = Qs[r][i]
        for u in range(h):
            p_uj = P[u][j]
            if p_uj:
                out_u = out[u]
                for v in range(h):
                    out_u[v] += p_uj * q_row[v]
    if e_j != 1:
        for u in range(h):
            out[u] = [e_j * x for x in out[u]]
    return out


# ---- Order, Ideal, Archive Join, and Odd-Child Verification ----

def make_order_ops(order_rec: dict):
    o = order_rec["order"]
    H = o["gram"]
    M = o["products"]
    one = [x[0] for x in o["one"]]
    disc = o["discriminant"]
    L = [[row[4 * i: 4 * i + 4] for row in M] for i in range(4)]
    need(H == mat_T(H) and det4(H) == disc * disc, "order gram symmetry/det")
    need(sum(one[i] * H[i][j] * one[j] for i in range(4) for j in range(4)) == 2, "order unit norm")

    def left(v: list[int]) -> list[list[int]]:
        out = zeros(4, 4)
        for c, A in zip(v, L):
            if c:
                for r in range(4):
                    for k in range(4):
                        out[r][k] += c * A[r][k]
        return out

    need(left(one) == eye(4), "left identity")
    for i, a in enumerate(L):
        col_i = [int(r == i) for r in range(4)]
        a_one = [sum(a[r][k] * one[k] for k in range(4)) for r in range(4)]
        need(a_one == col_i, "right identity")
        for j, b in enumerate(L):
            a_col_j = [a[r][j] for r in range(4)]
            need(left(a_col_j) == mat_mul(a, b), "associativity")
            lhs = mat_add(mat_mul(mat_T(a), mat_mul(H, b)), mat_mul(mat_T(b), mat_mul(H, a)))
            need(lhs == mat_scale(H[i][j], H), "norm composition law")

    one_T_H = [sum(one[k] * H[k][j] for k in range(4)) for j in range(4)]
    bar = [[one[i] * one_T_H[j] - int(i == j) for j in range(4)] for i in range(4)]
    need(mat_mul(bar, bar) == eye(4) and congr(H, bar) == H, "conjugation axioms")

    def product_ideals(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
        blocks = [mat_mul(left([A[r][c] for r in range(4)]), B) for c in range(4)]
        stacked = [[blocks[b][r][c] for b in range(4) for c in range(4)] for r in range(4)]
        return col_hnf_fullrank(stacked)

    def hom_order(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
        dmat = product_ideals(mat_mul(bar, A), B)
        prod_det = abs(det4(A) * det4(B))
        n = math.isqrt(prod_det)
        need(n * n == prod_det, "ideal index square")
        raw = congr(H, dmat)
        need(all(x % n == 0 for row in raw for x in row), "normalized integral metric")
        g = [[x // n for x in row] for row in raw]
        need(all(g[i][i] % 2 == 0 for i in range(4)), "even connecting metric")
        return lll_reduce_gram(g)[0]

    def hom_overorder(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
        dmat = product_ideals(mat_mul(bar, A), B)
        aa = 2 * abs(det4(A))
        bb = 2 * abs(det4(B))
        na, nb = math.isqrt(aa), math.isqrt(bb)
        need(na * na == aa and nb * nb == bb, "overorder ideal index")
        den = na * nb
        raw = congr(H, dmat)
        need(all(x % den == 0 for row in raw for x in row), "overorder normalized integral metric")
        g = [[x // den for x in row] for row in raw]
        need(all(g[i][i] % 2 == 0 for i in range(4)), "overorder even metric")
        return lll_reduce_gram(g)[0]

    return H, bar, product_ideals, hom_order, hom_overorder


def verify_parent_ideal_cert(
    key: str,
    order_rec: dict,
    ideal_rec: dict,
    census_members: list[list[list[int]]],
    brandt_pairs_rec: list[dict],
    allow_basis_change: bool = False,
) -> dict:
    t0 = time.perf_counter()
    need(ideal_rec["key"] == key, f"{key} key mismatch")
    if not allow_basis_change:
        need(order_rec["members"] == census_members, f"{key} ORDERS members differ from census75 literal members")
    else:
        for om, cm in zip(order_rec["members"], census_members):
            need(find_isometry(om, cm) is not None, f"{key} ORDERS member not isometric to census75 member")

    H, bar, mul, hom, hom_over = make_order_ops(order_rec)
    units = ideal_rec["units"]
    h = len(units)
    need(all(type(u) is int and u > 0 and u % 2 == 0 for u in units), f"{key} invalid unit weights")
    D = [[units[i] if i == j else 0 for j in range(h)] for i in range(h)]
    ops = ideal_rec["operators"]
    ps = sorted(int(k) for k in ops if k.isdigit())
    need(len(ps) >= 1, f"{key} missing good-prime operators")
    disc = ideal_rec["native_order_disc"]
    need(disc == order_rec["order"]["discriminant"], f"{key} discriminant mismatch")
    need(all(math.gcd(p, disc) == 1 for p in ps), f"{key} non-coprime good prime")
    for k_op, A in ops.items():
        need(len(A) == h and all(len(r) == h for r in A), f"{key} operator {k_op} shape")
        need(mat_mul(A, D) == mat_mul(D, mat_T(A)), f"{key} weighted symmetry failed on {k_op}")
    for (k1, A), (k2, B) in combinations(ops.items(), 2):
        need(mat_mul(A, B) == mat_mul(B, A), f"{key} non-commuting operators {k1},{k2}")
    for p in ps:
        need([sum(row) for row in ops[str(p)]] == [p + 1] * h, f"{key} incomplete row sums at {p}")

    # Left ideals supported at p0 and BFS adjacency
    reps = ideal_rec["ideals"]
    need(len(reps) == h and len(ideal_rec["adjacency"]) == h, f"{key} ideal/adjacency count")
    p0 = ps[0]
    for i, A in enumerate(reps):
        need(mul(eye(4), A) == col_hnf_fullrank(A) == A, f"{key} ideal {i} not left O-ideal in HNF")
        n = abs(det4(A))
        while n % p0 == 0:
            n //= p0
        need(n == 1, f"{key} ideal {i} not supported at {p0}")
        want_adj = Counter({j: ops[str(p0)][i][j] for j in range(h) if ops[str(p0)][i][j]})
        need(Counter(ideal_rec["adjacency"][i]) == want_adj, f"{key} adjacency mismatch at {i}")

    # Primary ideals & permutations (must include q=2 for W2!)
    need("2" in ideal_rec["primary"] and "W2" in ops, f"{key} missing dyadic primary ideal W2")
    ident_h = eye(h)
    primary_summary = {}
    for q_str, prec in ideal_rec["primary"].items():
        q = int(q_str)
        need(prec["invertible_radical"] is True, f"{key} primary {q} not invertible radical")
        J = prec["basis"]
        need(J == order_rec["primary"][q_str], f"{key} primary {q} differs from ORDERS.json")
        need(abs(det4(J)) == q * q, f"{key} primary {q} index != q^2")
        need(mul(J, eye(4)) == mul(eye(4), J) == col_hnf_fullrank(J) == J, f"{key} primary {q} not two-sided")
        need(mul(J, J) == mat_scale(q, eye(4)), f"{key} primary {q} J^2 != qO")
        perm = prec["permutation"]
        need(len(perm) == h and sorted(perm) == list(range(h)), f"{key} primary {q} permutation not bijection")
        W_q = [ident_h[j][:] for j in perm]
        need(ops["W" + q_str] == W_q and mat_mul(W_q, W_q) == ident_h, f"{key} W{q} not matching involution")
        for i, j in enumerate(perm):
            need(units[i] == units[j], f"{key} W{q} changed unit weight at {i}->{j}")
            c2 = theta_counts(hom(mul(J, reps[i]), reps[j]), 2).get(2, 0)
            need(c2 == units[i] and c2 > 0, f"{key} W{q} ideal transport mismatch at {i}->{j}")
        primary_summary[q_str] = {"index": q * q, "fixed_points": sum(i == j for i, j in enumerate(perm))}

    # Rebuild ALL h(h+1)/2 connecting forms, verify unimodular isometry & recount weights + good primes
    slot_grams = ideal_rec["slot_grams_upper_row_order"]
    expected_slots = h * (h + 1) // 2
    need(len(slot_grams) == expected_slots, f"{key} slot_grams count mismatch")
    matrices = {}
    idx = 0
    max_2p = 2 * max(ps)
    for i in range(h):
        for j in range(i, h):
            g = slot_grams[idx]
            idx += 1
            actual = hom(reps[i], reps[j])
            need(find_isometry(actual, g) is not None, f"{key} rebuilt connecting Gram ({i},{j}) not isometric")
            tc = theta_counts(g, max_2p)
            if i == j:
                need(tc.get(2, 0) == units[i], f"{key} unit weight mismatch at ({i},{i}): {tc.get(2, 0)} != {units[i]}")
            else:
                need(tc.get(2, 0) == 0, f"{key} non-distinct ideal classes ({i},{j})")
            for p in ps:
                need(tc.get(2 * p, 0) == ops[str(p)][i][j] * units[j], f"{key} Brandt count mismatch p={p} ({i},{j})")
            matrices[i, j] = g

    # Native member slots & pairwise non-isometry
    need(len(ideal_rec["slots"]) == 2, f"{key} must have 2 native sides")
    for side, slotlist in enumerate(ideal_rec["slots"]):
        target = census_members[side]
        need(len(slotlist) > 0, f"{key} empty slot list for side {side}")
        for i, j, U in slotlist:
            need(0 <= i <= j < h and abs(det4(U)) == 1, f"{key} invalid slot ({i},{j}) or non-unimodular U")
            if congr(matrices[i, j], U) != target:
                need(allow_basis_change and find_isometry(matrices[i, j], target) is not None,
                     f"{key} native slot ({i},{j}) U^T G U != census member {side}")
    need(find_isometry(census_members[0], census_members[1]) is None, f"{key} native members are isometric!")

    # Specific entry annihilations across ALL native slot pairs (side 0 x side 1)
    tests = ideal_rec["tests"]
    need(len(tests) >= 2, f"{key} missing required good-prime and +W2 annihilation test branches")
    test_results = []
    has_good_only_obstruction = False
    has_w2_annihilation = False
    for t_idx, t in enumerate(tests):
        op_list = t["operators"]
        co_list = t["coefficients"]
        need(len(op_list) == len(co_list) and len(op_list) > 0, f"{key} test {t_idx} empty operators")
        S = zeros(h, h)
        for op_name, coeff in zip(op_list, co_list):
            need(op_name in ops, f"{key} test {t_idx} unknown operator {op_name}")
            S = mat_add(S, mat_scale(coeff, ops[op_name]))
        Ps, Qs = prepare_divided_diff(S, t["minpoly"])
        # Compute functional matrix once per unique slot appearing in side 0 or side 1
        side0_mats = [slot_functional_matrix(Ps, Qs, i, j, units[j]) for i, j, _ in ideal_rec["slots"][0]]
        side1_mats = [slot_functional_matrix(Ps, Qs, k, l, units[l]) for k, l, _ in ideal_rec["slots"][1]]
        pair_count = 0
        for m0 in side0_mats:
            for m1 in side1_mats:
                ann = (m0 == m1)
                need(ann == t["annihilated"], f"{key} test {t_idx} annihilation verdict mismatch")
                pair_count += 1
        if all(o.isdigit() for o in op_list) and not t["annihilated"]:
            has_good_only_obstruction = True
        if "W2" in op_list and t["annihilated"]:
            has_w2_annihilation = True
        test_results.append({
            "operators": op_list,
            "coefficients": co_list,
            "minpoly_degree": len(t["minpoly"]) - 1,
            "annihilated": t["annihilated"],
            "slot_pairs_checked": pair_count,
        })
    need(has_good_only_obstruction, f"{key} missing good-prime-only obstruction test branch")
    need(has_w2_annihilation, f"{key} missing W2 annihilation test branch")

    # Cross-check BRANDT_PAIRS.json consistency
    need(len(brandt_pairs_rec) == 2, f"{key} BRANDT_PAIRS must have good-only and +W2 entries")
    bp_good, bp_w2 = brandt_pairs_rec
    need(bp_good["slots"] == expected_slots and bp_w2["slots"] == expected_slots, f"{key} BRANDT_PAIRS slot count")
    need(bp_good["nonisometric"] == [], f"{key} BRANDT_PAIRS good-only expected no non-isometric collision")
    need(len(bp_w2["nonisometric"]) == 1, f"{key} BRANDT_PAIRS +W2 expected unique non-isometric collision")
    want_pair_sets = [{(i, j) for i, j, _ in s} for s in ideal_rec["slots"]]
    got_pair_sets = [{tuple(x) for x in grp} for grp in bp_w2["nonisometric"][0]]
    need(got_pair_sets == want_pair_sets or got_pair_sets == want_pair_sets[::-1],
         f"{key} BRANDT_PAIRS +W2 collision slots do not match native slots")

    return {
        "key": key,
        "discriminant": disc,
        "ideal_classes": h,
        "connecting_forms_rebuilt": expected_slots,
        "good_primes_recounted": ps,
        "primary_ideals": primary_summary,
        "native_slots_per_side": [len(s) for s in ideal_rec["slots"]],
        "annihilation_tests": test_results,
        "brandt_pairs_checked": {
            "good_only_functional_classes": bp_good["functional_classes"],
            "with_W2_functional_classes": bp_w2["functional_classes"],
            "with_W2_nonisometric_collisions": len(bp_w2["nonisometric"]),
        },
        "elapsed_seconds": round(time.perf_counter() - t0, 4),
        "matrices": matrices,
        "ops_handle": (H, bar, mul, hom, hom_over),
    }


def verify_r41_archive_join(ideal_r41: dict, qjoin_r41: dict, ref_r41: dict, matrices: dict) -> dict:
    t0 = time.perf_counter()
    h = 18
    p = qjoin_r41["native_to_archive_zero_based"]
    need(len(p) == h and sorted(p) == list(range(h)), "R41 archive permutation not a bijection")
    need(ref_r41["h"] == h and ref_r41["NMAX"] == 40, "R41 archive ref header")
    for i in range(h):
        need(ideal_r41["units"][i] == ref_r41["units"][p[i]], f"R41 archive unit mismatch at {i}")
    profiles_checked = 0
    for i in range(h):
        for j in range(i, h):
            tc = theta_counts(matrices[i, j], 80)
            prof = [tc.get(2 * n, 0) for n in range(41)]
            a, b = sorted((p[i] + 1, p[j] + 1))
            want = ref_r41["r"][f"{a},{b}"]
            need(prof == want, f"R41 archive profile mismatch native ({i},{j}) -> archive ({a},{b})")
            profiles_checked += 1
    need(profiles_checked == 171 == qjoin_r41["all_profiles"], "R41 171 archive profiles")
    sig_matched = {}
    for q_str in ("2", "7", "11"):
        perm = ideal_r41["primary"][q_str]["permutation"]
        ref_sig = [x - 1 for x in ref_r41["sig"][q_str]]
        ok_sig = all(p[perm[i]] == ref_sig[p[i]] for i in range(h))
        need(ok_sig, f"R41 normalizer W{q_str} does not conjugate to archived sig[{q_str}]")
        sig_matched[q_str] = ok_sig
    sets = [sorted({tuple(sorted((p[i], p[j]))) for i, j, _ in s}) for s in ideal_r41["slots"]]
    need([list(map(list, s)) for s in sets] == qjoin_r41["slot_sets"], "R41 slot_sets mismatch")
    need(len(sets[0]) == 8 and len(sets[1]) == 8, "R41 eight-slot member sets")
    got_archived = {f"{a + 1},{b + 1}" for s in sets for a, b in s}
    need(got_archived == set(ref_r41["archived_slots"]), "R41 16 archived slots mismatch")
    g1_ref = {(a - 1, b - 1) for grp, a, b in ref_r41["targets"] if grp == 1}
    g2_ref = {(a - 1, b - 1) for grp, a, b in ref_r41["targets"] if grp == 2}
    need(set(sets[0]) == g1_ref and set(sets[1]) == g2_ref, "R41 group-1/group-2 8-slot partition mismatch")
    return {
        "profiles_validated": profiles_checked,
        "last_norm": 40,
        "normalizer_sig_match": sig_matched,
        "side0_native_id_82_archive_slots_1based": [f"{a + 1},{b + 1}" for a, b in sets[0]],
        "side1_native_id_83_archive_slots_1based": [f"{a + 1},{b + 1}" for a, b in sets[1]],
        "elapsed_seconds": round(time.perf_counter() - t0, 4),
    }


def verify_r49_archive_join(
    ideal_r49: dict,
    qjoin_r49: dict,
    ref_r49: dict,
    ops_handle,
    census_members: list[list[list[int]]],
) -> dict:
    t0 = time.perf_counter()
    H, bar, mul, hom, hom_over = ops_handle
    h = 21
    # 1. Exhaustively find all index-2 maximal overorders among the 15 nonzero binary vectors
    over = []
    two_I = mat_scale(2, eye(4))
    for v in product((0, 1), repeat=4):
        if not any(v):
            continue
        aug = [two_I[r] + [v[r]] for r in range(4)]
        A = col_hnf_fullrank(aug)
        if mul(A, A) == mat_scale(2, A):
            over.append(A)
    need(len(over) == 2 and over == qjoin_r49["overorders_doubled"], "R49 index-2 maximal overorders mismatch")
    O_chosen = qjoin_r49["chosen_overorder_doubled"]
    need(O_chosen in over, "R49 chosen overorder invalid")
    O_other = over[1] if O_chosen == over[0] else over[0]

    # 2. Verify all 8 vertex ideal classes & units
    v_reps = qjoin_r49["vertex_ideals_scaled"]
    v_units = qjoin_r49["vertex_units"]
    need(len(v_reps) == 8 and len(v_units) == 8, "R49 8 vertex classes")
    for u_idx, R in enumerate(v_reps):
        need(mul(O_chosen, R) == mat_scale(2, R), f"R49 vertex ideal {u_idx} not left M-ideal")
        c2 = theta_counts(hom_over(R, R), 2).get(2, 0)
        need(c2 == v_units[u_idx], f"R49 vertex unit count mismatch at {u_idx}: {c2} != {v_units[u_idx]}")
        for w_idx in range(u_idx + 1, 8):
            need(theta_counts(hom_over(R, v_reps[w_idx]), 2).get(2, 0) == 0, f"R49 vertices {u_idx},{w_idx} not distinct")

    # 3. Verify BOTH endpoints (source and target) of all 21 oriented edges
    ideals = ideal_r49["ideals"]
    J2 = ideal_r49["primary"]["2"]["basis"]
    J83 = ideal_r49["primary"]["83"]["basis"]
    rev = ideal_r49["primary"]["2"]["permutation"]
    w83 = ideal_r49["primary"]["83"]["permutation"]
    src = qjoin_r49["source"]
    tgt = qjoin_r49["target"]
    need(len(src) == h and len(tgt) == h, "R49 source/target length")
    need(mul(J2, O_other) == mul(O_chosen, J2), "R49 J2 does not conjugate the two maximal overorders")
    for e in range(h):
        ext_src = mul(O_chosen, ideals[e])
        need(theta_counts(hom_over(ext_src, v_reps[src[e]]), 2).get(2, 0) == v_units[src[e]], f"R49 source mismatch edge {e}")
        need(tgt[e] == src[rev[e]], f"R49 target != source[rev] at edge {e}")
        ext_tgt = mul(O_chosen, mul(J2, ideals[e]))
        need(theta_counts(hom_over(ext_tgt, v_reps[tgt[e]]), 2).get(2, 0) == v_units[tgt[e]], f"R49 direct target mismatch edge {e}")

    # 4. Verify W83 action on the 8 vertex classes
    need(mul(J83, O_chosen) == mul(O_chosen, J83), "R49 J83 does not normalize chosen maximal overorder")
    w83_vertex = []
    for v in range(8):
        img = mul(J83, v_reps[v])
        hits = [u for u in range(8) if theta_counts(hom_over(img, v_reps[u]), 2).get(2, 0) > 0]
        need(len(hits) == 1, f"R49 W83 vertex image not unique at {v}")
        w83_vertex.append(hits[0])

    # 5. Validate simultaneous edge & vertex relabellings against archived OUT_PAIRDIAG_83 / OUT_FPC_83
    pe = qjoin_r49["native_to_archive_edges"]
    pv = qjoin_r49["native_to_archive_vertices"]
    need(len(pe) == h and sorted(pe) == list(range(h)), "R49 edge map not bijection")
    need(len(pv) == 8 and sorted(pv) == list(range(8)), "R49 vertex map not bijection")
    et = ref_r49["edge_table"]
    cls = ref_r49["classes"]
    for v in range(8):
        av = pv[v]
        need(v_units[v] == cls[av]["units"], f"R49 vertex unit archive mismatch {v}->{av}")
        need(pv[w83_vertex[v]] == cls[av]["w"], f"R49 W83 vertex action mismatch {v}->{av}")
    B3 = ideal_r49["operators"]["3"]
    translates_checked = 0
    for e in range(h):
        ae = pe[e]
        need(ideal_r49["units"][e] == (4 if ae == 1 else 2), f"R49 edge unit mismatch {e}->{ae}")
        need(pv[src[e]] == et["source"][ae], f"R49 archive source mismatch {e}->{ae}")
        need(pv[tgt[e]] == et["target"][ae], f"R49 archive target mismatch {e}->{ae}")
        need(pe[rev[e]] == et["rev"][ae], f"R49 archive W2 reversal mismatch {e}->{ae}")
        need(pe[w83[e]] == et["w"][ae], f"R49 archive W83 edge action mismatch {e}->{ae}")
        native_t3 = Counter({pe[k]: B3[e][k] for k in range(h) if B3[e][k]})
        adj_t3 = Counter(pe[k] for k in ideal_r49["adjacency"][e])
        arch_t3 = Counter(et["translates_3"][ae])
        need(native_t3 == adj_t3 == arch_t3 and sum(arch_t3.values()) == 4, f"R49 translates_3 mismatch {e}->{ae}")
        translates_checked += sum(arch_t3.values())
    need(translates_checked == 84 == qjoin_r49["independent_translates_3"], "R49 84 translates at 3")

    # 6. Validate reversal of archive order for the two members
    arch_pair = ref_r49["archive_pair"]
    need(arch_pair == [[0, 5], [12, 18]], "R49 archived pair order")
    sets = [sorted({tuple(sorted((pe[i], pe[j]))) for i, j, _ in s}) for s in ideal_r49["slots"]]
    need([list(map(list, s)) for s in sets] == qjoin_r49["all_edge_slots"], "R49 all_edge_slots mismatch")
    need(qjoin_r49["matched_archive_slots"] == [[[12, 18]], [[0, 5]]], "R49 matched_archive_slots reversal")
    need((12, 18) in sets[0] and (0, 5) in sets[1], "R49 archive order reversal failed")
    hess = ref_r49["archive_hessians"]
    need(find_isometry(hess[0], census_members[1]) is not None, "OUT_FPC_83 Hessian 0 -> native id 99 failed")
    need(find_isometry(hess[1], census_members[0]) is not None, "OUT_FPC_83 Hessian 1 -> native id 98 failed")
    need(find_isometry(hess[0], census_members[0]) is None and find_isometry(hess[1], census_members[1]) is None,
         "OUT_FPC_83 non-reversed match impossible")

    return {
        "maximal_overorders_found": len(over),
        "vertex_classes": 8,
        "vertex_units_native": v_units,
        "w83_vertex_action_native": w83_vertex,
        "oriented_edges_both_endpoints_checked": h,
        "translates_at_3_validated": translates_checked,
        "archive_pair_order": arch_pair,
        "native_98_archive_slot": [12, 18],
        "native_99_archive_slot": [0, 5],
        "archive_order_reversed": True,
        "elapsed_seconds": round(time.perf_counter() - t0, 4),
    }


def canonical_even_sublattice_basis(G: list[list[int]]) -> tuple[list[list[int]], list[list[int]]]:
    par = [G[i][i] % 2 for i in range(4)]
    need(any(par), "expected odd Gram for index-2 even sublattice")
    piv = next(i for i in range(4) if par[i] == 1)
    cols = []
    vp = [0, 0, 0, 0]
    vp[piv] = 2
    cols.append(vp)
    for j in range(4):
        if j == piv:
            continue
        v = [0, 0, 0, 0]
        v[j] = 1
        if par[j] == 1:
            v[piv] = 1
        cols.append(v)
    B = [[cols[c][r] for c in range(4)] for r in range(4)]
    need(abs(det4(B)) == 2, "even sublattice basis det != +-2")
    E = congr(G, B)
    need(all(E[i][i] % 2 == 0 for i in range(4)), "extracted even sublattice is not even")
    return E, B


def verify_odd_child(
    child_key: str,
    parent_key: str,
    rows_by_key: dict,
    witness: dict,
    allow_basis_change: bool = False,
) -> dict:
    t0 = time.perf_counter()
    crow = rows_by_key[child_key]
    prow = rows_by_key[parent_key]
    need(witness["kind"] == "DERIVED" and witness["parent"] == parent_key, f"{child_key} wrong parent")
    need(witness["register_ids"] == crow["register_ids"] and witness["parent_register_ids"] == prow["register_ids"],
         f"{child_key} register_ids mismatch")
    c_by_id = {m["id"]: m["gram"] for m in crow["members"]}
    p_by_id = {m["id"]: m["gram"] for m in prow["members"]}
    links = witness["even_sublattice_links"]
    need(len(links) == 2 and {lk["child_id"] for lk in links} == set(c_by_id) and {lk["parent_id"] for lk in links} == set(p_by_id),
         f"{child_key} even_sublattice_links must bijectively bind child to parent")

    # Non-isometry of child members
    c_grams = [m["gram"] for m in crow["members"]]
    need(find_isometry(c_grams[0], c_grams[1]) is None, f"{child_key} child members are isometric!")

    link_reports = []
    for lk in links:
        cid, pid = lk["child_id"], lk["parent_id"]
        Gc, Gp = c_by_id[cid], p_by_id[pid]
        need(det4(Gp) == 4 * det4(Gc), f"{child_key} det(parent) != 4*det(child)")
        # 1. Even sublattice extraction & explicit child map verification
        E_c, B_can = canonical_even_sublattice_basis(Gc)
        U = lk["U_to_parent"]
        need(abs(det4(U)) == 1 and lk["det_U_to_parent"] == det4(U), f"{child_key} invalid U_to_parent determinant")
        # lead R179: a stored B_even is basis-specific; under an accepted change of basis recompute the even sublattice
        if "B_even" in lk and not allow_basis_change:
            B_stored = lk["B_even"]
            need(abs(det4(B_stored)) == 2 and lk["det_B_even"] == det4(B_stored), f"{child_key} invalid B_even determinant")
            # Verify every column of B_stored lies in ker(x -> x^T Gc x mod 2)
            for c_idx in range(4):
                col = [B_stored[r][c_idx] for r in range(4)]
                need(sum(col[i] * Gc[i][j] * col[j] for i in range(4) for j in range(4)) % 2 == 0,
                     f"{child_key} B_even column not in parity kernel")
            E_stored = congr(Gc, B_stored)
            need(all(E_stored[i][i] % 2 == 0 for i in range(4)), f"{child_key} B_even^T Gc B_even not even")
            if not allow_basis_change:
                need(congr(E_stored, U) == Gp, f"{child_key} U^T (B_even^T Gc B_even) U != G_parent")
            else:
                need(find_isometry(E_stored, Gp) is not None, f"{child_key} even sublattice not isometric to parent")
        else:
            if not allow_basis_change:
                need(congr(E_c, U) == Gp, f"{child_key} U_to_parent^T E_c U_to_parent != G_parent")
            else:
                need(find_isometry(E_c, Gp) is not None, f"{child_key} even sublattice not isometric to parent")

        # 2. Unique-shadow argument on parent Gram Gp:
        #    (a) Elementary abelian 2-primary discriminant group D_2 (max v_2(denom(Gp^{-1})) <= 1)
        Gp_inv = mat_inv_frac(Gp)
        max_v2 = 0
        for i in range(4):
            for j in range(4):
                den = Gp_inv[i][j].denominator
                v2 = 0
                while den % 2 == 0:
                    den //= 2
                    v2 += 1
                if v2 > max_v2:
                    max_v2 = v2
        need(max_v2 <= 1, f"{child_key} parent id {pid} D_2 not elementary abelian (max_v2={max_v2})")
        #    (b) Exhaustively enumerate all 15 nonzero binary vectors v in (Z/2Z)^4 \ {0}
        marks = []
        for v in product((0, 1), repeat=4):
            if not any(v):
                continue
            Pv = [sum(Gp[i][j] * v[j] for j in range(4)) for i in range(4)]
            if all(x % 2 == 0 for x in Pv) and sum(v[i] * Pv[i] for i in range(4)) % 8 == 4:
                marks.append(list(v))
        need(len(marks) == 1, f"{child_key} parent id {pid} expected unique shadow r=1, got {len(marks)}")
        #    (c) Explicitly construct unique odd overlattice L_odd = P + Z(v/2) and confirm isometry to Gc!
        v = marks[0]
        piv = next(i for i in range(4) if v[i] == 1)
        # Basis of 2*L_odd inside Z^4: columns = 2*e_j for j != piv, and v for piv -> scale by 1/4 for Gram!
        M_cols = []
        for j in range(4):
            if j == piv:
                M_cols.append(v[:])
            else:
                ej = [0, 0, 0, 0]
                ej[j] = 2
                M_cols.append(ej)
        M_mat = [[M_cols[c][r] for c in range(4)] for r in range(4)]
        need(abs(det4(M_mat)) == 8, f"{child_key} odd overlattice index check")
        raw_odd = congr(Gp, M_mat)
        need(all(x % 4 == 0 for row in raw_odd for x in row), f"{child_key} odd overlattice not integral")
        G_odd = [[x // 4 for x in row] for row in raw_odd]
        need(any(G_odd[i][i] % 2 == 1 for i in range(4)), f"{child_key} reconstructed overlattice not odd")
        need(find_isometry(G_odd, Gc) is not None, f"{child_key} unique odd extension of {pid} not isometric to child {cid}")

        link_reports.append({
            "child_id": cid,
            "parent_id": pid,
            "elementary_D2_max_v2": max_v2,
            "admissible_odd_marks_r": len(marks),
            "unique_mark_mod2": v,
            "unique_odd_extension_isometric_to_child": True,
        })

    return {
        "key": child_key,
        "parent": parent_key,
        "child_register_ids": crow["register_ids"],
        "parent_register_ids": prow["register_ids"],
        "links": link_reports,
        "elapsed_seconds": round(time.perf_counter() - t0, 4),
    }


def verify_quaternion_all(base_dir: Path, allow_basis_change: bool = False) -> dict:
    if not __debug__:
        raise ValueError("run with Python assertions enabled")
    t0 = time.perf_counter()
    c75 = json.loads((base_dir / "data/census75.json").read_bytes())
    rows_by_key = {r["key"]: r for r in c75["rows"]}
    wit = json.loads((base_dir / "data/audit58_witnesses.json").read_bytes())["witnesses"]

    orders = json.loads((base_dir / "evidence/ORDERS.json").read_bytes())
    ideal_r41 = json.loads((base_dir / "evidence/IDEAL_R41.json").read_bytes())
    ideal_r49 = json.loads((base_dir / "evidence/IDEAL_R49.json").read_bytes())
    qjoins = json.loads((base_dir / "evidence/QUATERNION_JOINS.json").read_bytes())
    qrefs = json.loads((base_dir / "evidence/QUATERNION_ARCHIVE_REFS.json").read_bytes())
    bpairs = json.loads((base_dir / "evidence/BRANDT_PAIRS.json").read_bytes())

    r41_members = [m["gram"] for m in rows_by_key["R41"]["members"]]
    r49_members = [m["gram"] for m in rows_by_key["R49"]["members"]]

    res_r41 = verify_parent_ideal_cert("R41", orders["R41"], ideal_r41, r41_members, bpairs["R41"], allow_basis_change)
    join_r41 = verify_r41_archive_join(ideal_r41, qjoins["R41"], qrefs["R41"], res_r41.pop("matrices"))
    res_r41.pop("ops_handle")
    res_r41["archive_join"] = join_r41

    res_r49 = verify_parent_ideal_cert("R49", orders["R49"], ideal_r49, r49_members, bpairs["R49"], allow_basis_change)
    res_r49.pop("matrices")
    ops_handle_r49 = res_r49.pop("ops_handle")
    join_r49 = verify_r49_archive_join(ideal_r49, qjoins["R49"], qrefs["R49"], ops_handle_r49, r49_members)
    res_r49["archive_join"] = join_r49

    child_r41 = verify_odd_child("D2.R41.14.15", "R41", rows_by_key, wit["D2.R41.14.15"], allow_basis_change)
    child_r49 = verify_odd_child("D2.R49.13.15", "R49", rows_by_key, wit["D2.R49.13.15"], allow_basis_change)

    return {
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "platform": platform.system(),
        "python_version": platform.python_version(),
        "console_hwnd": console_hwnd(),
        "allow_basis_change": allow_basis_change,
        "claims_verified": [
            "Claim Q1: R41 (disc 154, 18 ideals, 171 connecting forms) and R49 (disc 166, 21 ideals, 231 connecting forms) native quaternion orders, Brandt counts, W2 involutions, and all-slot centralizer annihilations prove all-degree theta equality.",
            "Claim Q2: R41 18-ideal bijection validates all 171 archived (7,22) norm profiles through q^40, normalizers W2/W7/W11, and both 8-slot member sets.",
            "Claim Q3: R49 2 maximal overorders, 8 vertex classes, 21 oriented edges (both source and target endpoints), W83 action on edges and vertices, 84 translates at 3, and reversed archive order ((12,18),(0,5)) for native (98,99).",
            "Claim Q4: D2.R41.14.15 and D2.R49.13.15 explicit even-sublattice maps, elementary D_2, unique-shadow count r=1, and explicit unique odd-extension reconstructions close all four historical PARTIAL mechanism rows.",
        ],
        "pass": True,
        "elapsed_seconds": round(time.perf_counter() - t0, 4),
        "R41": res_r41,
        "R49": res_r49,
        "D2.R41.14.15": child_r41,
        "D2.R49.13.15": child_r49,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Pure-stdlib verifier for R41/R49 quaternion and odd-child mechanism closures.")
    ap.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent, help="Edition root directory.")
    ap.add_argument("--allow-basis-change", action="store_true", help="Accept unimodular basis changes on census Grams.")
    ap.add_argument("--out", type=Path, default=None, help="Optional JSON report output path.")
    args = ap.parse_args()
    try:
        rep = verify_quaternion_all(args.data_dir, allow_basis_change=args.allow_basis_change)
    except (ValueError, KeyError, IndexError, TypeError) as exc:
        print(f"FAIL Claims Q1-Q4 invalid quaternion/child evidence: {exc}", file=sys.stderr)
        return 1
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_bytes((json.dumps(rep, indent=2) + "\n").encode("utf-8"))
    print(
        f"PASS Claims Q1-Q4 R41=(18 ideals, 171 forms, 171 archive profiles, 8+8 slots, W2 annihilated) "
        f"R49=(21 ideals, 231 forms, 2 overorders, 8 vertices, 21x2 endpoints, W83 edge+vertex, 84 translates, reversed=True) "
        f"children=(D2.R41.14.15, D2.R49.13.15 r=1 unique shadow) elapsed={rep['elapsed_seconds']}s hwnd={rep['console_hwnd']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
