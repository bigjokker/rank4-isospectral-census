"""Portable pure-stdlib verifier for exact fibre size 2 on all 75 registered census spectra.

Mathematical claim verified:
  Claim F1 (Exact Ordinary Integral Isometry Fibre Size = 2 for All 75 Registered Spectra,
            Separate from Verifying Equality of Two Submitted Theta Series):
    For each of the 75 registered primitive quaternary spectra of determinant <= 35,000
    (68 R159/R166 cohort + 7 R174 cohort, preserving both determinant-34,048 keys
    N174.34048.4973_4974 and N174.34048.4975_4976), this verifier takes a single input Gram
    G_0 (at even scale; G_1 strictly withheld from candidate generation), live-replays the
    complete exact blind Minkowski-prefix inverse traversal, confirms that the live prefix
    branch counts (nodes at depths 0..3) and complete terminal leaf set exactly match the
    recorded certificate evidence/FIBRE_EVIDENCE_75.json (preventing omission of any leaf or
    proof branch), verifies every surviving leaf isometry and every rejected leaf first theta
    difference, confirms exact Sturm-bound equality and non-isometry of the 2 recovered classes,
    binds both literal native census members bijectively to those 2 classes, verifies all 11
    embedded Lead W4096 ledger bindings, and cross-checks evidence/SEVEN_FIBRES.json (both
    independent R174 traversals: 133 Astra terminal leaves and 43 Lead W4096 candidates).

    Note on global completeness scope: exact fibre size = 2 is proved here for each of the 75
    named spectra; exhaustive determinant-by-determinant all-lattice completeness remains
    through determinant 2,000 only (R0 at 961, R1 at 1,729).

Usage:
  python -I -S -B verify_fibres.py [--data-dir DIR] [--allow-basis-change] [--out REPORT.json]

Zero external dependencies (Python 3.10+ standard library only). Author pseudonym: bigjokker.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import sys
import time
from collections import Counter
from datetime import datetime, timezone
from fractions import Fraction
from itertools import product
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


def mat_mul(A, B):
    m, k, n = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)] for i in range(m)]


def mat_T(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def congr(G, U):
    return mat_mul(mat_T(U), mat_mul(G, U))


def eye(n: int):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def det_small(M) -> int:
    k = len(M)
    if k == 0:
        return 1
    if k == 1:
        return int(M[0][0])
    if k == 2:
        return int(M[0][0]) * int(M[1][1]) - int(M[0][1]) * int(M[1][0])
    if k == 3:
        (a, b, c), (d, e, f), (h, i, j) = M
        return a * (e * j - f * i) - b * (d * j - f * h) + c * (d * i - e * h)
    need(k == 4 and all(len(r) == 4 and all(type(x) is int for x in r) for r in M), "expected 4x4 int matrix")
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


def adj_small(M):
    n = len(M)
    out = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            sub = [[M[r][c] for c in range(n) if c != j] for r in range(n) if r != i]
            out[j][i] = (-1 if (i + j) % 2 else 1) * det_small(sub)
    return out


def inv_unimodular4(U):
    d = det_small(U)
    need(abs(d) == 1, "expected unimodular 4x4")
    a = adj_small(U)
    return [[x // d for x in row] for row in a]


def exact_udut(G):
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


def lll_reduce_gram(G):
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
            need(B[i] > 0, "not positive definite in LLL")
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
    need(abs(det_small(U)) == 1 and congr(G, U) == B_g, "LLL unimodular check")
    return B_g, U


def half_histogram(G, cap: int) -> Counter[int]:
    n = len(G)
    if n == 0:
        return Counter({0: 1}) if cap >= 0 else Counter()
    d, u = exact_udut(G)
    den = [math.lcm(*(u[i][j].denominator for j in range(i, n))) for i in range(n)]
    M = math.lcm(*((d[i] / (den[i] * den[i])).denominator for i in range(n)))
    ws = [int(M * d[i] / (den[i] * den[i])) for i in range(n)]
    rows = [[int(den[i] * u[i][j]) for j in range(n)] for i in range(n)]
    hist = [0] * (cap + 1)
    v = [0] * n

    def go(i: int, rem: int, nz: bool):
        row = rows[i]
        b = row[i]
        shift = 0
        for j in range(i + 1, n):
            shift += row[j] * v[j]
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
                hist[cap - r0 // M] += 1
            return
        wi = ws[i]
        for z in range(lo, hi + 1):
            v[i] = z
            go(i - 1, rem - wi * (b * z + shift) ** 2, nz or (z != 0))

    hist[0] = 1
    go(n - 1, M * cap, False)
    return Counter({k: c for k, c in enumerate(hist) if c})


def short_vectors_targets(G, max_norm: int, targets: set[int]):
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


def find_isometry(G1, G2):
    if det_small(G1) != det_small(G2):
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
    found = []

    def bt(pos: int):
        if found:
            return
        if pos == 4:
            W = [[chosen[c][r] for c in range(4)] for r in range(4)]
            if abs(det_small(W)) == 1:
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
    need(abs(det_small(U)) == 1 and congr(G1, U) == G2, "isometry composition")
    return U


def level_even(G) -> int:
    need(all(G[i][i] % 2 == 0 for i in range(4)), "expected even Gram")
    d = det_small(G)
    a = adj_small(G)
    return math.lcm(*(Fraction(a[i][j], d * (1 + int(i == j))).denominator for i in range(4) for j in range(4)))


def sturm_raw(G1, G2) -> tuple[int, int]:
    n = math.lcm(level_even(G1), level_even(G2))
    index, rem, p = n, n, 2
    while p * p <= rem:
        if rem % p == 0:
            index = index // p * (p + 1)
            while rem % p == 0:
                rem //= p
        p += 1
    if rem > 1:
        index = index // rem * (rem + 1)
    return n, 2 * (index // 6)


def extend(g, col, diag):
    return tuple(row + (x,) for row, x in zip(g, col)) + (tuple(col) + (diag,),)


def determinant_columns(g, diag, choices, determinant):
    a = adj_small(g)
    rhs = diag * det_small(g) - determinant
    if rhs < 0:
        return
    k = max(range(3), key=lambda j: len(choices[j]))
    i, j = [h for h in range(3) if h != k]
    last = set(choices[k])
    akk = a[k][k]
    for x, y in product(choices[i], choices[j]):
        linear = a[k][i] * x + a[k][j] * y
        constant = a[i][i] * x * x + 2 * a[i][j] * x * y + a[j][j] * y * y
        disc = linear * linear + akk * (rhs - constant)
        if disc < 0:
            continue
        r = math.isqrt(disc)
        if r * r != disc:
            continue
        for z in (-linear - r, -linear + r) if r else (-linear,):
            v, rem = divmod(z, akk)
            if not rem and v in last:
                col = [0, 0, 0]
                col[i], col[j], col[k] = x, y, v
                yield col


def blind_inverse_candidates(target):
    determinant = det_small(target)
    window = 3 * max(target[i][i] for i in range(4))
    table = half_histogram(target, window)
    nodes = Counter()
    leaves = set()

    def grow(cap: int):
        nonlocal table, window
        window = cap
        table = half_histogram(target, window)

    def visit(prefix):
        k = len(prefix)
        nodes[str(k)] += 1
        while True:
            counted = half_histogram(prefix, window)
            if any(c > table[n] for n, c in counted.items()):
                return
            need_n = min((n for n, c in table.items() if c > counted[n]), default=None)
            if need_n is not None:
                break
            grow(2 * window)
        if k and need_n < prefix[-1][-1]:
            return
        if k and need_n + 2 * prefix[-1][-1] > window:
            grow(need_n + 2 * prefix[-1][-1])
        choices = []
        for i in range(k):
            d = prefix[i][i]
            m = d + need_n
            lo = m if i == 0 else m - d
            choices.append(sorted(
                (n - m) // 2
                for n in table
                if lo <= n <= m + d and (n - m) % 2 == 0 and (2 * m - n) in table
            ))
        if k == 3:
            for col in determinant_columns(prefix, need_n, choices, determinant):
                leaves.add(extend(prefix, col, need_n))
        else:
            for col in product(*choices):
                larger = extend(prefix, col, need_n)
                if det_small(larger) > 0:
                    visit(larger)

    visit(())
    return [list(map(list, g)) for g in sorted(leaves)], window, dict(sorted(nodes.items()))


def frozen(G):
    return tuple(tuple(r) for r in G)


def verify_fibres_all(base_dir: Path, allow_basis_change: bool = False) -> dict:
    if not __debug__:
        raise ValueError("run with Python assertions enabled")
    t0 = time.perf_counter()
    c75 = json.loads((base_dir / "data/census75.json").read_bytes())
    f75 = json.loads((base_dir / "evidence/FIBRE_EVIDENCE_75.json").read_bytes())
    seven = json.loads((base_dir / "evidence/SEVEN_FIBRES.json").read_bytes())

    rows_by_key = {r["key"]: r for r in c75["rows"]}
    need(len(rows_by_key) == 75, "census75 must contain 75 distinct keys")
    need(len(f75["rows"]) == 75, "FIBRE_EVIDENCE_75 must contain 75 rows")
    f75_keys = [e["key"] for e in f75["rows"]]
    need(len(set(f75_keys)) == 75 and set(f75_keys) == set(rows_by_key), "FIBRE_EVIDENCE_75 key set mismatch")
    need("N174.34048.4973_4974" in rows_by_key and "N174.34048.4975_4976" in rows_by_key, "both 34,048 keys required")

    # Historical maps are written in the archived register bases. A caller may
    # change the input basis, but this cannot repair an invalid archived map.
    register = []
    chain = json.loads((base_dir / "data/source_manifest.json").read_bytes())
    for piece in chain["register_delta_chain"]:
        block = json.loads((base_dir / piece["file"]).read_bytes())
        need(block["first_id"] == len(register), "register delta offset")
        register.extend(block["grams"])
    archives = base_dir / "evidence/r174_fibres"
    w4096 = json.loads((archives / "window4096.json").read_bytes())
    source_rows = {tuple(r["ids"]): r for r in w4096["rows"]}
    need(len(source_rows) == len(w4096["rows"]) == 11, "W4096 selected rows")

    cohort_counts = Counter()
    total_leaves_live = 0
    total_nodes3_live = 0
    lead_bindings_verified = 0
    lead_by_key = {}

    for entry in f75["rows"]:
        key = entry["key"]
        crow = rows_by_key[key]
        need(entry["register_ids"] == crow["register_ids"], f"{key} register_ids mismatch")
        need(entry["det_primitive"] == crow["det_primitive"], f"{key} det_primitive mismatch")
        need(entry["parity"] == crow["parity"], f"{key} parity mismatch")
        need(entry["level_even_form"] == crow["level_even_form"], f"{key} level_even_form mismatch")
        need(entry["exact_fibre_size"] == 2, f"{key} expected exact_fibre_size == 2")
        even_scale = 1 if crow["parity"] == "even" else 2
        need(entry["even_scale"] == even_scale, f"{key} even_scale mismatch")

        cohort = entry["provenance"]["cohort"]
        want_cohort = "R174_7" if key.startswith("N174.") else "R159_R166_68"
        need(cohort == want_cohort, f"{key} cohort mismatch")
        need(len(entry["provenance"]["archives"]) >= 1, f"{key} missing archive provenance")
        cohort_counts[cohort] += 1

        g0, g1 = [
            [[even_scale * x for x in row] for row in register[i]] for i in crow["register_ids"]
        ]

        for member, canonical in zip(crow["members"], (g0, g1)):
            supplied = [[even_scale * x for x in row] for row in member["gram"]]
            need(supplied == canonical or
                 (allow_basis_change and find_isometry(supplied, canonical) is not None),
                 f"{key} supplied member differs from register")

        bi = entry["blind_inverse"]
        ref = bi["ref_even_gram"]
        U_in = bi["input_to_ref_U"]
        need(abs(det_small(U_in)) == 1, f"{key} input_to_ref_U not unimodular")
        need(congr(g0, U_in) == ref, f"{key} input-to-reference map failed")

        # LIVE blind Minkowski-prefix inverse from ref alone (g1 strictly withheld!)
        live_leaves, live_window, live_nodes = blind_inverse_candidates(ref)
        need(live_window == bi["window"], f"{key} blind inverse window mismatch: live={live_window} cert={bi['window']}")
        need(live_nodes == bi["nodes"], f"{key} blind inverse proof-branch nodes mismatch: live={live_nodes} cert={bi['nodes']}")
        need(len(live_leaves) == bi["leaves_count"], f"{key} blind inverse leaf count mismatch: live={len(live_leaves)} cert={bi['leaves_count']}")

        surv = bi["surviving_leaves"]
        rej = bi["rejected_leaves"]
        need(len(surv) + len(rej) == len(live_leaves), f"{key} surviving + rejected != live leaves")
        cert_leaf_set = [frozen(s["leaf"]) for s in surv] + [frozen(r["leaf"]) for r in rej]
        live_leaf_set = [frozen(lf) for lf in live_leaves]
        need(Counter(cert_leaf_set) == Counter(live_leaf_set), f"{key} recorded leaf set differs from live complete enumeration")

        # Verify classes_even_scale (exact fibre size 2, non-isometric, Sturm-bound theta equal)
        classes = bi["classes_even_scale"]
        need(len(classes) == 2, f"{key} expected 2 classes")
        need(find_isometry(classes[0], classes[1]) is None, f"{key} recovered classes are isometric!")
        _, sb = sturm_raw(classes[0], classes[1])
        need(half_histogram(classes[0], sb) == half_histogram(classes[1], sb), f"{key} recovered classes differ within Sturm bound")

        # Verify every surviving leaf unimodular isometry & class coverage
        ref_hist = half_histogram(ref, live_window)
        hit_classes = set()
        for s in surv:
            c_idx = s["class_idx"]
            need(c_idx in (0, 1), f"{key} invalid surviving class_idx")
            U_lf = s["U"]
            need(abs(det_small(U_lf)) == 1 and congr(classes[c_idx], U_lf) == s["leaf"],
                 f"{key} surviving leaf isometry check failed")
            hit_classes.add(c_idx)
        need(hit_classes == {0, 1}, f"{key} surviving leaves must cover both classes")

        # Verify every rejected leaf's authentic first theta difference!
        for r_rec in rej:
            lf = r_rec["leaf"]
            diff_n, c_ref_want, c_lf_want = r_rec["first_diff"]
            need(type(diff_n) is int and diff_n > 0 and c_ref_want != c_lf_want, f"{key} invalid rejection witness")
            ref_counts = ref_hist if diff_n <= live_window else half_histogram(ref, diff_n)
            leaf_counts = half_histogram(lf, diff_n)
            need(all(ref_counts[n] == leaf_counts[n] for n in range(1, diff_n)),
                 f"{key} reported rejection norm {diff_n} is not the first difference")
            need(2 * ref_counts[diff_n] == c_ref_want and 2 * leaf_counts[diff_n] == c_lf_want,
                 f"{key} rejection counts at norm {diff_n}")

        # Bind BOTH literal native census members [g0, g1] bijectively to classes[0], classes[1]
        mmaps = bi["member_maps_even_scale"]
        need(len(mmaps) == 2 and {mmaps[0][0], mmaps[1][0]} == {0, 1}, f"{key} member_maps must bijectively hit both classes")
        for m_gram, (c_idx, U_m) in zip((g0, g1), mmaps):
            need(abs(det_small(U_m)) == 1, f"{key} member map not unimodular")
            need(congr(m_gram, U_m) == classes[c_idx], f"{key} literal member map failed for class {c_idx}")

        # Verify Lead W4096 binding if present (11 rows: all 7 N174.* + R19, R35, R54, R55)
        lb = entry["lead_w4096_binding"]
        if lb is not None:
            need(lb["window"] == 4096 and lb["fibre"] == 2 and len(lb["classes_even_scale"]) == 2,
                 f"{key} invalid lead W4096 binding header")
            lc0, lc1 = lb["classes_even_scale"]
            need(find_isometry(lc0, lc1) is None, f"{key} lead W4096 classes are isometric")
            lmaps = lb["member_maps_even_scale"]
            need(len(lmaps) == 2 and {lmaps[0][0], lmaps[1][0]} == {0, 1}, f"{key} lead member maps")
            for m_gram, (c_idx, U_m) in zip((g0, g1), lmaps):
                need(abs(det_small(U_m)) == 1, f"{key} lead member map not unimodular")
                need(congr(m_gram, U_m) == lb["classes_even_scale"][c_idx],
                     f"{key} lead W4096 member map failed")
            source = source_rows[tuple(crow["register_ids"])]
            need(lb["ledger_sha256"] == w4096["archive_sha256"] and
                 source["primitive_det"] == crow["det_primitive"] and source["even_scale"] == even_scale,
                 f"{key} W4096 source identity")
            for field in ("window", "nodes", "candidates", "survivors", "fibre", "classes_even_scale"):
                need(lb[field] == source[field], f"{key} W4096 source {field}")
            by_id = dict(zip(source["input_member_ids"], source["member_class"]))
            need(source["both_members"] and sorted(by_id) == sorted(source["ids"]) and
                 [by_id[i] for i in crow["register_ids"]] == [a for a, _ in lmaps],
                 f"{key} W4096 source member classes")
            lead_bindings_verified += 1
            lead_by_key[key] = lb

        total_leaves_live += len(live_leaves)
        total_nodes3_live += live_nodes.get("3", 0)

    # Verify summary counters in FIBRE_EVIDENCE_75.json
    summ = f75["summary"]
    need(dict(cohort_counts) == {"R159_R166_68": 68, "R174_7": 7}, f"cohort mismatch: {dict(cohort_counts)}")
    need(summ["total_spectra"] == 75 and summ["exact_fibre_size_distribution"] == {"2": 75}, "FIBRE_EVIDENCE_75 summary counts")
    need(summ["provenance_cohorts"] == {"R159_R166_68": 68, "R174_7": 7}, "FIBRE_EVIDENCE_75 summary cohorts")
    need(summ["lead_w4096_ledger_bindings"] == lead_bindings_verified == 11, "lead_w4096_ledger_bindings mismatch")
    need(summ["blind_inverse_total_leaves_all_75"] == total_leaves_live, "summary total leaves mismatch")
    need(summ["blind_inverse_total_depth3_nodes_all_75"] == total_nodes3_live, "summary total depth-3 nodes mismatch")

    # Cross-check evidence/SEVEN_FIBRES.json (both independent R174 traversals!)
    need(len(seven) == 7, "SEVEN_FIBRES.json must contain 7 rows")
    seven_keys = {r["key"] for r in seven}
    want_seven_keys = {k for k in rows_by_key if k.startswith("N174.")}
    need(seven_keys == want_seven_keys, "SEVEN_FIBRES key set mismatch")
    need("N174.34048.4973_4974" in seven_keys and "N174.34048.4975_4976" in seven_keys, "SEVEN_FIBRES missing 34,048 key")

    seven_leaves_total = 0
    seven_lead_total = 0
    for sf in seven:
        k = sf["key"]
        crow = rows_by_key[k]
        lb = lead_by_key[k]
        need(sf["ids"] == crow["register_ids"] and sf["det_primitive"] == crow["det_primitive"], f"SEVEN_FIBRES {k} ids/det")
        need(len(sf["classes"]) == 2 and find_isometry(sf["classes"][0], sf["classes"][1]) is None, f"SEVEN_FIBRES {k} classes")
        need(len(sf["surviving_leaves"]) + len(sf["rejections"]) == sf["leaves"], f"SEVEN_FIBRES {k} leaf partition mismatch")
        need(set(sf["surviving_leaves"]) == {0, 1}, f"SEVEN_FIBRES {k} surviving leaves must cover both classes")
        need(sf["lead_window"] == 4096 and sf["lead_candidates"] == lb["candidates"], f"SEVEN_FIBRES {k} lead_candidates mismatch")
        # Live blind-inverse cross-check of SEVEN_FIBRES nodes & leaves using the recorded reduced input class!
        even_scale = 1 if crow["parity"] == "even" else 2
        g0, g1 = [
            [[even_scale * x for x in row] for row in register[i]] for i in crow["register_ids"]
        ]
        i, j = sf["ids"]
        original = (archives / f"{i}_{j}.json").read_bytes()
        need(hashlib.sha256(original).hexdigest() == sf["old_sha256"], f"{k} R174 source hash")
        old = json.loads(original)
        need(old["ids"] == sf["ids"] and old["primitive_det"] == sf["det_primitive"]
             and old["even_scale"] == even_scale and old["window"] == sf["old_window"], f"{k} R174 identity")
        need(old["submitted_to_class"] == [idx for idx, _ in sf["member_maps"]["old"]],
             f"{k} R174 source member classes")
        targets = {"new": sf["classes"], "old": old["complete_classes_even_scale"],
                   "lead": lb["classes_even_scale"]}
        for tag in ("new", "old", "lead"):
            mm = sf["member_maps"][tag]
            need(len(mm) == 2 and {mm[0][0], mm[1][0]} == {0, 1}, f"SEVEN_FIBRES {k} member_maps[{tag}] bijection")
            for idx_m, (c_idx, U_m) in enumerate(mm):
                need(abs(det_small(U_m)) == 1, f"SEVEN_FIBRES {k} member_maps[{tag}] unimodular")
                mg = g0 if idx_m == 0 else g1
                need(congr(mg, U_m) == targets[tag][c_idx], f"{k} {tag} member map failed")
        # Replay blind inverse directly on SEVEN_FIBRES's own class matching member 0 to guard against deleted leaves/branches in SEVEN_FIBRES.json!
        ref_sf = sf["classes"][sf["member_maps"]["new"][0][0]]
        sf_live_leaves, sf_live_win, sf_live_nodes = blind_inverse_candidates(ref_sf)
        need(sf_live_win == sf["new_window"], f"SEVEN_FIBRES {k} window mismatch vs live traversal")
        need(sf_live_nodes == sf["nodes"], f"SEVEN_FIBRES {k} nodes mismatch vs live traversal (deleted branch?)")
        need(len(sf_live_leaves) == sf["leaves"], f"SEVEN_FIBRES {k} leaves count mismatch vs live traversal (deleted leaf?)")
        new_bins = []
        new_gaps = []
        ref_counts = half_histogram(ref_sf, sf_live_win)
        for leaf in sf_live_leaves:
            counts = half_histogram(leaf, sf_live_win)
            n = next((n for n in range(1, sf_live_win + 1) if ref_counts[n] != counts[n]), None)
            if n is None:
                c = next((i for i, G in enumerate(sf["classes"]) if find_isometry(leaf, G) is not None), None)
                if c is not None:
                    new_bins.append(c)
                    continue
                _, bound = sturm_raw(ref_sf, leaf)
                a, b = half_histogram(ref_sf, bound), half_histogram(leaf, bound)
                n = next((n for n in range(sf_live_win + 1, bound + 1) if a[n] != b[n]), None)
                need(n is not None, f"{k} additional isometry class")
                new_gaps.append((n, 2*a[n], 2*b[n]))
            else:
                new_gaps.append((n, 2*ref_counts[n], 2*counts[n]))
        need(Counter(new_bins) == Counter(sf["surviving_leaves"]) and
             Counter(new_gaps) == Counter(map(tuple, sf["rejections"])), f"{k} R179 leaf decisions")
        new_to_old = {n: o for (n, _), (o, _) in zip(sf["member_maps"]["new"], sf["member_maps"]["old"])}
        need(old["nodes"] == sf_live_nodes and old["leaf_count"] == len(sf_live_leaves)
             and Counter(old["survivor_class_indices"]) == Counter(new_to_old[n] for n in new_bins)
             and Counter(map(tuple, old["first_differences"])) == Counter(new_gaps), f"{k} R174 leaf decisions")
        seven_leaves_total += sf["leaves"]
        seven_lead_total += sf["lead_candidates"]

    need(seven_leaves_total == 133 and seven_lead_total == 43,
         f"SEVEN_FIBRES totals mismatch: astra={seven_leaves_total} (want 133), lead={seven_lead_total} (want 43)")

    return {
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "platform": platform.system(),
        "python_version": platform.python_version(),
        "console_hwnd": console_hwnd(),
        "allow_basis_change": allow_basis_change,
        "claim_verified": (
            "Claim F1: Exact ordinary integral isometry fibre size = 2 for all 75 registered primitive "
            "spectra through determinant 35,000 (68 R159/R166 + 7 R174, preserving both 34,048 keys), "
            "verified live from single-member blind Minkowski-prefix enumeration and bound to both "
            "independent R174 traversals (133 Astra leaves, 43 Lead W4096 candidates)."
        ),
        "pass": True,
        "elapsed_seconds": round(time.perf_counter() - t0, 4),
        "spectra_verified": 75,
        "cohorts": dict(cohort_counts),
        "blind_inverse_total_leaves_all_75": total_leaves_live,
        "blind_inverse_total_depth3_nodes_all_75": total_nodes3_live,
        "lead_w4096_bindings_verified": lead_bindings_verified,
        "seven_fibres_astra_leaves": seven_leaves_total,
        "seven_fibres_lead_w4096_candidates": seven_lead_total,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Pure-stdlib verifier for exact fibre size 2 across all 75 census spectra.")
    ap.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent, help="Edition root directory.")
    ap.add_argument("--allow-basis-change", action="store_true", help="Accept unimodular basis changes on census Grams.")
    ap.add_argument("--out", type=Path, default=None, help="Optional JSON report output path.")
    args = ap.parse_args()
    try:
        rep = verify_fibres_all(args.data_dir, allow_basis_change=args.allow_basis_change)
    except (ValueError, KeyError, IndexError, TypeError) as exc:
        print(f"FAIL Claim F1 invalid fibre evidence: {exc}", file=sys.stderr)
        return 1
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_bytes((json.dumps(rep, indent=2) + "\n").encode("utf-8"))
    print(
        f"PASS Claim F1 spectra=75/75 exact_fibre_size=2 cohorts=68+7 "
        f"live_leaves={rep['blind_inverse_total_leaves_all_75']} live_nodes3={rep['blind_inverse_total_depth3_nodes_all_75']} "
        f"seven_fibres=(astra={rep['seven_fibres_astra_leaves']}, lead_w4096={rep['seven_fibres_lead_w4096_candidates']}) "
        f"w4096_bindings={rep['lead_w4096_bindings_verified']} elapsed={rep['elapsed_seconds']}s hwnd={rep['console_hwnd']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
