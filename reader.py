"""Portable, standard-library-only verifier for the Rank-4 Isospectral Lattice Census Edition (R179).

Mathematical claim verified:
  Claim R1 (Register Integrity, 75-Row Primitive Window, Separations, Original Triples,
            58 Inherited Witness Transfers, and Table/Checksum Cross-Checks):
    - Verifies raw-byte SHA-256 CHECKSUMS.sha256 completeness and exactness across every bundled file.
    - Reconstructs all 5,189 positive-definite primitive quaternary classes, 3,310 edges, and
      2,356 spectra (clique sizes {2: 1879, 3: 477}) from the ordered 10-piece delta chain.
    - Verifies the 75-row registered primitive window (det <= 35,000; exhaustive all-lattice
      completeness holds through det 2,000 only: R0 at 961, R1 at 1,729), matching parity,
      even-form level, non-isometry, and short theta consistency + reference CENSUS_STURM.json
      coefficient agreement (catching equal-determinant full-spectrum interchanges).
    - Verifies the det-32,805 trio separation, R41 vs historical det-23,716 separation, and
      both original rigid triples T886 ([459,460,461]) and T682 ([424,423,422]) via 6 unimodular
      isometries.
    - Replays Conway-Sloane Theorem 1 (144-coset bijection) and all 58 inherited witness transfers
      (including exact integral division, multi-presentation family branches, explicit DERIVED
      even-sublattice bases B_even and unimodular child maps U_to_parent, and unique-shadow r=1).
    - Cross-checks all outcome summary counts, embedded IDs, proof paths, and JSON<->CSV parity.

Usage:
  python -I -S -B reader.py                          # Full strict verification
  python -I -S -B reader.py --control basis-change   # Harmless unimodular basis change (MUST PASS)
  python -I -S -B reader.py --control damaged        # Damaged Gram entry (MUST FAIL)
  python -I -S -B reader.py --control swapped        # Swapped det-32,805 single member (MUST FAIL)
  python -I -S -B reader.py --out REPORT.json        # Write structured JSON receipt

Zero external dependencies (Python 3.10+ standard library only). Author pseudonym: bigjokker.
"""
from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import json
import math
import platform
import sys
import time
from collections import Counter
from datetime import datetime, timezone
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path


def console_hwnd() -> int | None:
    if platform.system() != "Windows":
        return None
    try:
        import ctypes
        return int(ctypes.windll.kernel32.GetConsoleWindow())
    except Exception:
        return -1


# ---- Exact integer / rational linear algebra & lattice primitives ----

def det_int(M: list[list[int]]) -> int:
    n = len(M)
    if n == 1:
        return int(M[0][0])
    if n == 2:
        return int(M[0][0]) * int(M[1][1]) - int(M[0][1]) * int(M[1][0])
    if n == 3:
        a, b, c = M[0]
        d, e, f = M[1]
        g, h, i = M[2]
        return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    if n == 4:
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
    raise ValueError(f"Unsupported matrix dimension {n}")


def mat_mul(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
    m, k, n = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)] for i in range(m)]


def mat_T(A: list[list[int]]) -> list[list[int]]:
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def congr(G: list[list[int]], U: list[list[int]]) -> list[list[int]]:
    return mat_mul(mat_T(U), mat_mul(G, U))


def mat_inv_frac(M) -> list[list[Fraction]]:
    n = len(M)
    aug = [[Fraction(M[i][j]) for j in range(n)] + [Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if aug[r][col] != 0), None)
        if piv is None:
            raise ValueError("Singular matrix")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [x / pv for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(2 * n)]
    return [row[n:] for row in aug]


def is_posdef_int(G: list[list[int]]) -> bool:
    if len(G) != 4 or any(len(r) != 4 for r in G):
        return False
    if any(G[i][j] != G[j][i] for i in range(4) for j in range(i)):
        return False
    return all(det_int([row[:k] for row in G[:k]]) > 0 for k in (1, 2, 3, 4))


def gram_content(G: list[list[int]]) -> int:
    return math.gcd(*(abs(int(x)) for row in G for x in row))


def gram_parity(G: list[list[int]]) -> str:
    return "even" if all(G[i][i] % 2 == 0 for i in range(4)) else "odd"


def even_form_level(G: list[list[int]]) -> int:
    Ge = G if gram_parity(G) == "even" else [[2 * x for x in row] for row in G]
    inv = mat_inv_frac(Ge)
    L = 1
    for i in range(4):
        for j in range(4):
            f = inv[i][j] / 2 if i == j else inv[i][j]
            L = math.lcm(L, f.denominator)
    return L


def exact_udut(G: list[list[int]]) -> tuple[list[Fraction], list[list[Fraction]]]:
    n = len(G)
    A = [[Fraction(int(G[i][j])) for j in range(n)] for i in range(n)]
    d = [Fraction(0)] * n
    u = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for i in range(n):
        piv = A[i][i]
        if piv <= 0:
            raise ValueError("Not positive definite")
        d[i] = piv
        for j in range(i + 1, n):
            u[i][j] = A[i][j] / piv
        for r in range(i + 1, n):
            for c in range(r, n):
                val = A[r][c] - piv * u[i][r] * u[i][c]
                A[r][c] = A[c][r] = val
    return d, u


def _exact_interval(rem: Fraction, di: Fraction, shift: Fraction) -> tuple[int, int]:
    if rem < 0:
        return (1, 0)
    q = rem / di
    a, b = shift.numerator, shift.denominator
    p, r = q.numerator, q.denominator
    M = math.isqrt((p * b * b) // r)
    return ((-M - a + b - 1) // b, (M - a) // b)


def short_vectors_exact(G: list[list[int]], max_norm: int) -> list[tuple[tuple[int, ...], int]]:
    d, u = exact_udut(G)
    out: list[tuple[tuple[int, ...], int]] = []
    x = [0, 0, 0, 0]

    def rec(idx: int, rem: Fraction):
        shift = sum(u[idx][j] * x[j] for j in range(idx + 1, 4))
        lo, hi = _exact_interval(rem, d[idx], shift)
        if idx == 0:
            for val in range(lo, hi + 1):
                x[0] = val
                nrm = int(max_norm - (rem - d[0] * (val + shift) ** 2))
                if nrm > 0:
                    out.append((tuple(x), nrm))
            return
        for val in range(lo, hi + 1):
            x[idx] = val
            rec(idx - 1, rem - d[idx] * (val + shift) ** 2)

    rec(3, Fraction(max_norm))
    return out


def theta_counts(G: list[list[int]], max_norm: int) -> dict[int, int]:
    d, u = exact_udut(G)
    counts: Counter[int] = Counter({0: 1})
    x = [0, 0, 0, 0]

    def rec(idx: int, rem: Fraction, nz: bool):
        shift = sum(u[idx][j] * x[j] for j in range(idx + 1, 4))
        lo, hi = _exact_interval(rem, d[idx], shift)
        if not nz and lo < 0:
            lo = 0
        if idx == 0:
            for val in range(lo, hi + 1):
                if not nz and val == 0:
                    continue
                x[0] = val
                nrm = int(max_norm - (rem - d[0] * (val + shift) ** 2))
                counts[nrm] += 2
            return
        for val in range(lo, hi + 1):
            x[idx] = val
            rec(idx - 1, rem - d[idx] * (val + shift) ** 2, nz or (val != 0))

    rec(3, Fraction(max_norm), False)
    return dict(sorted(counts.items()))


def find_isometries(G1: list[list[int]], G2: list[list[int]], limit: int | None = 1) -> list[list[list[int]]]:
    if det_int(G1) != det_int(G2):
        return []
    diag2 = [G2[i][i] for i in range(4)]
    by_norm: dict[int, list[tuple[int, ...]]] = {m: [] for m in set(diag2)}
    for v, nrm in short_vectors_exact(G1, max(diag2)):
        if nrm in by_norm:
            by_norm[nrm].append(v)
    cands = [by_norm[m] for m in diag2]
    if any(not c for c in cands):
        return []
    order = sorted(range(4), key=lambda i: len(cands[i]))
    gv_cache = {
        v: tuple(sum(G1[r][c] * v[c] for c in range(4)) for r in range(4))
        for vecs in by_norm.values()
        for v in vecs
    }
    chosen: list[tuple[int, ...] | None] = [None] * 4
    res: list[list[list[int]]] = []

    def bt(pos: int):
        if limit is not None and len(res) >= limit:
            return
        if pos == 4:
            U = [[chosen[c][r] for c in range(4)] for r in range(4)]
            if abs(det_int(U)) == 1:
                res.append(U)
            return
        col = order[pos]
        prev = order[:pos]
        for v in cands[col]:
            if all(sum(gv_cache[chosen[pc]][r] * v[r] for r in range(4)) == G2[pc][col] for pc in prev):
                chosen[col] = v
                bt(pos + 1)
                if limit is not None and len(res) >= limit:
                    return
        chosen[col] = None

    bt(0)
    return res


def first_theta_diff(G1: list[list[int]], G2: list[list[int]], max_bound: int = 80) -> tuple[int, int, int] | None:
    b = 30
    while True:
        t1, t2 = theta_counts(G1, b), theta_counts(G2, b)
        diffs = sorted(m for m in (t1.keys() | t2.keys()) if t1.get(m, 0) != t2.get(m, 0))
        if diffs:
            m = diffs[0]
            return (m, t1.get(m, 0), t2.get(m, 0))
        if b >= max_bound:
            return None
        b = min(b * 2, max_bound)


def even_sublattice_gram(G: list[list[int]]) -> list[list[int]]:
    par = [G[i][i] % 2 for i in range(4)]
    if not any(par):
        raise ValueError("Expected odd Gram")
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
    assert abs(det_int(B)) == 2
    return congr(G, B)


def check_unique_shadow(P: list[list[int]]) -> tuple[bool, int]:
    if gram_parity(P) != "even":
        return (False, 0)
    P_inv = mat_inv_frac(P)
    max_v2 = 0
    for i in range(4):
        for j in range(4):
            den = P_inv[i][j].denominator
            v2 = 0
            while den % 2 == 0:
                den //= 2
                v2 += 1
            if v2 > max_v2:
                max_v2 = v2
    cnt = 0
    for n in product((0, 1), repeat=4):
        if not any(n):
            continue
        Pn = [sum(P[i][j] * n[j] for j in range(4)) for i in range(4)]
        if all(x % 2 == 0 for x in Pn) and sum(n[i] * Pn[i] for i in range(4)) % 8 == 4:
            cnt += 1
    return (max_v2 <= 1, cnt)


def tgens(i: int) -> list[list[list[int]]]:
    phi = [[[0, 1], [-1, 0]], [[1, 1], [1, 0]], [[-1, 1], [1, 0]]][i]
    b = [[1, 0, 0, 0], [0, 1, 0, 0], phi[0] + [3, 0], phi[1] + [0, 3]]
    A = [[2, 1], [1, 2]]
    out = []
    for M in ([[1, 0], [0, 0]], [[0, 1], [1, 0]], [[0, 0], [0, 1]]):
        K = [[M[r // 2][c // 2] * A[r % 2][c % 2] for c in range(4)] for r in range(4)]
        out.append(congr(K, b))
    return out


def verify_cs_theorem1() -> bool:
    S = [[0, -1, -1, -1], [1, 0, 1, -1], [1, -1, 0, 1], [1, 1, -1, 0]]
    Bp = [[S[i][j] + (3 if i == j else 0) for j in range(4)] for i in range(4)]
    Bm = [[S[i][j] - (3 if i == j else 0) for j in range(4)] for i in range(4)]
    cp = [u for u in product(range(12), repeat=4) if all(sum(Bp[i][j] * u[j] for j in range(4)) % 12 == 0 for i in range(4))]
    cm = [u for u in product(range(12), repeat=4) if all(sum(Bm[i][j] * u[j] for j in range(4)) % 12 == 0 for i in range(4))]
    if len(cp) != 144 or len(cm) != 144:
        return False
    pp = Counter(tuple(min(a, 12 - a) for a in u) for u in cp)
    pm = Counter(tuple(min(a, 12 - a) for a in u) for u in cm)
    return pp == pm


# ---- Structural placement contract (hardened for R179) ----

def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


def exact_div(a: int, b: int) -> int:
    require(type(b) is int and b > 0 and a % b == 0, "invalid integral Gram division")
    return a // b


def determinant4(a: list[list[int]]) -> int:
    require(len(a) == 4 and all(len(row) == 4 and all(type(x) is int for x in row) for row in a), "expected integral 4 by 4 map")
    result = 0
    for p in permutations(range(4)):
        sign = (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1:])
        term = sign
        for i, j in enumerate(p):
            term *= a[i][j]
        result += term
    return result


def check_maps(key: str, maps: list[dict], target_field: str, targets, source_field: str, sources) -> None:
    require(len(maps) == 2 and {m[target_field] for m in maps} == set(targets), f"{key} must bind both registered members")
    require({m[source_field] for m in maps} == set(sources), f"{key} must bind both source members")
    require(all(abs(determinant4(m["U"])) == 1 for m in maps), f"{key} requires unimodular maps")


def validate(census: dict, audit: dict, bundle: dict, base_dir: Path) -> None:
    window = {r["key"]: r for r in census["rows"]}
    require(len(census["rows"]) == len(window) == 75, "missing or repeated census key")
    require("N174.34048.4973_4974" in window and "N174.34048.4975_4976" in window, "both det-34048 keys must be preserved")

    # Cross-check census75 summary counters
    for field, summary in [
        ("kind", "counts_by_kind"),
        ("review_tier", "counts_by_review_tier"),
        ("verdict_code", "counts_by_verdict_code"),
        ("r178_import_verdict_code", "counts_by_r178_import_verdict_code"),
        ("fibre_cohort", "counts_by_fibre_cohort"),
    ]:
        if summary in census:
            require(Counter(r[field] for r in census["rows"]) == census[summary], f"census75 inconsistent {summary}")

    # Cross-check embedded proof/evidence paths resolve to existing files in the edition
    for r in census["rows"]:
        require(r.get("exact_fibre_size") == 2, f"{r['key']} missing exact_fibre_size=2")
        for pfield in ("fibre_evidence_path", "theta_reference_path", "mechanism_evidence_path"):
            val = r.get(pfield)
            if val:
                for piece in val.split(";"):
                    rel = piece.strip()
                    require(rel and not rel.startswith("/") and ".." not in rel and ":" not in rel,
                            f"{r['key']} invalid portable path {rel}")
                    require((base_dir / rel).is_file(), f"{r['key']} missing referenced proof file {rel}")

    table = {r["key"]: r for r in audit["rows"]}
    data = bundle["witnesses"]
    require(len(table) == len(audit["rows"]) == 58 and set(table) == set(data) and set(table) <= set(window), "audit key set mismatch")
    for field, summary in [
        ("proof_type", "counts_by_proof_type"),
        ("verdict_code", "counts_by_verdict_code"),
        ("r178_import_verdict_code", "r178_import_counts_by_verdict_code"),
    ]:
        if summary in audit:
            require(Counter(r[field] for r in table.values()) == audit[summary], f"audit58 inconsistent {field} summary")

    for key, row in table.items():
        w = data[key]
        ids = window[key]["register_ids"]
        require(len(ids) == len(set(ids)) == 2 and ids == row["register_ids"] == w["register_ids"], f"{key} member IDs disagree")
        require(w["kind"] == row["proof_type"] and row["verdict_code"] == window[key]["verdict_code"], f"{key} audit classification disagrees")
        if "verdict_code" in w:
            require(w["verdict_code"] == row["verdict_code"], f"{key} witness verdict_code disagrees with audit58")
        kind = w["kind"]
        if kind == "FAMILY":
            require(bool(w["placements"]), f"{key} has no family placement")
            seen_fams = set()
            for p in w["placements"]:
                fam = p["family"]
                seen_fams.add(fam)
                if fam in ("CS_printed_direct", "CS_printed_printedpy", "CS_printed_frame"):
                    check_maps(key, p["maps"], "native_id", ids, "cs_sign", ("+", "-"))
                    if fam == "CS_printed_frame":
                        require(sorted(p["axis_order"]) == list(range(4)), f"{key} axis order")
                elif fam == "pencil":
                    require(p["pencil_name"] in bundle["pencil_templates"] and p["content_scale"] > 0, f"{key} pencil")
                    check_maps(key, p["maps"], "native_id", ids, "template_side", (0, 1))
                    if "r178_r11_join" in p:
                        rj = p["r178_r11_join"]
                        require(len(rj["source_grams"]) == 2, f"{key} r178_r11_join source_grams")
                        check_maps(key, rj["bindings"], "native_id", ids, "source_member", (0, 1))
                elif fam == "tensor_triple":
                    require(len(set(p["members"])) == 2 and set(p["members"]) <= {0, 1, 2}, f"{key} tensor sides")
                    check_maps(key, p["maps"], "native_id", ids, "tensor_member", p["members"])
                else:
                    raise ValueError(f"{key} unrecognized family {fam}")
            # Require multi-presentation family proof branches to stay intact
            if key == "R11":
                require(any("r178_r11_join" in p for p in w["placements"]), "R11 missing R178 level-4 join branch")
            elif key == "R27":
                require("CS_printed_frame" in seen_fams and "pencil" in seen_fams, "R27 missing one of its two family branches")
            elif key == "R37":
                require("CS_printed_frame" in seen_fams and "tensor_triple" in seen_fams, "R37 missing one of its two family branches")
            elif key == "R47":
                pnames = {p.get("pencil_name") for p in w["placements"]}
                require({"CS90p", "2-11"} <= pnames, "R47 missing one of its two pencil branches")
        elif kind == "PAIR-PROOF":
            require(len(w["source_grams"]) == 2 and w["scale_num"] > 0 and w["scale_den"] > 0, f"{key} invalid pair model")
            check_maps(key, w["bindings"], "native_slot", (0, 1), "source_idx", (0, 1))
        elif kind == "DERIVED":
            pids = w["parent_register_ids"]
            require(len(pids) == len(set(pids)) == 2, f"{key} lost a parent")
            if w["parent"] in window:
                require(pids == window[w["parent"]]["register_ids"], f"{key} wrong parent")
            links = w["even_sublattice_links"]
            require(
                len(links) == 2 and {m["parent_id"] for m in links} == set(pids) and {m["child_id"] for m in links} == set(ids),
                f"{key} lost a child or parent",
            )
            for lk in links:
                require("U_to_parent" in lk and abs(determinant4(lk["U_to_parent"])) == 1, f"{key} invalid child U_to_parent map")
                if "det_U_to_parent" in lk:
                    require(determinant4(lk["U_to_parent"]) == lk["det_U_to_parent"], f"{key} det_U_to_parent mismatch")
                if "B_even" in lk:
                    require(abs(determinant4(lk["B_even"])) == 2, f"{key} invalid B_even determinant")
                    if "det_B_even" in lk:
                        require(determinant4(lk["B_even"]) == lk["det_B_even"], f"{key} det_B_even mismatch")
            cp = w["child_pencil"]
            if cp:
                require(cp["target_family"] in bundle["pencil_templates"], f"{key} unknown child pencil")
                check_maps(key, cp["child_maps"], "child_id", ids, "template_side", (0, 1))
        else:
            raise ValueError(f"{key} unrecognized evidence kind {kind}")


def cross_check_csvs(base_dir: Path, census75: dict, audit58: dict) -> None:
    with (base_dir / "data/census75.csv").open("r", encoding="utf-8", newline="") as f:
        c_rows = list(csv.DictReader(f))
    require(len(c_rows) == len(census75["rows"]) == 75, "census75.csv row count mismatch")
    for jrow, crow in zip(census75["rows"], c_rows):
        require(crow["key"] == jrow["key"], f"census75.csv key mismatch {crow['key']} != {jrow['key']}")
        require(crow["register_ids"] == ",".join(map(str, jrow["register_ids"])), f"census75.csv register_ids mismatch on {jrow['key']}")
        require(int(crow["det_primitive"]) == jrow["det_primitive"], f"census75.csv det mismatch on {jrow['key']}")
        require(crow["parity"] == jrow["parity"], f"census75.csv parity mismatch on {jrow['key']}")
        require(int(crow["level_even_form"]) == jrow["level_even_form"], f"census75.csv level mismatch on {jrow['key']}")
        require(crow["kind"] == jrow["kind"], f"census75.csv kind mismatch on {jrow['key']}")
        require(crow["verdict_code"] == jrow["verdict_code"], f"census75.csv verdict mismatch on {jrow['key']}")
        if "r178_import_verdict_code" in crow:
            require(crow["r178_import_verdict_code"] == jrow["r178_import_verdict_code"], f"census75.csv r178 verdict mismatch on {jrow['key']}")
        if "exact_fibre_size" in crow:
            require(int(crow["exact_fibre_size"]) == jrow["exact_fibre_size"], f"census75.csv fibre size mismatch on {jrow['key']}")

    with (base_dir / "data/audit58.csv").open("r", encoding="utf-8", newline="") as f:
        a_rows = list(csv.DictReader(f))
    require(len(a_rows) == len(audit58["rows"]) == 58, "audit58.csv row count mismatch")
    for jrow, arow in zip(audit58["rows"], a_rows):
        require(arow["key"] == jrow["key"], f"audit58.csv key mismatch {arow['key']} != {jrow['key']}")
        require(arow["register_ids"] == ",".join(map(str, jrow["register_ids"])), f"audit58.csv ids mismatch on {jrow['key']}")
        require(arow["proof_type"] == jrow["proof_type"], f"audit58.csv proof_type mismatch on {jrow['key']}")
        require(arow["verdict_code"] == jrow["verdict_code"], f"audit58.csv verdict mismatch on {jrow['key']}")
        if "r178_import_verdict_code" in arow:
            require(arow["r178_import_verdict_code"] == jrow["r178_import_verdict_code"], f"audit58.csv r178 verdict mismatch on {jrow['key']}")


# ---- Main Verification Engine ----

def verify_dataset(base_dir: Path, control: str | None = None, theta_bound: int = 50,
                   accept_member_basis_change: bool = False) -> tuple[bool, dict]:
    t_start = time.perf_counter()
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    errors: list[str] = []

    def fail(msg: str):
        errors.append(msg)

    if not __debug__:
        raise ValueError("run with Python assertions enabled")

    data_dir = base_dir / "data"
    manifest = json.loads((data_dir / "source_manifest.json").read_bytes())
    census75 = json.loads((data_dir / "census75.json").read_bytes())
    triples_data = json.loads((data_dir / "triples.json").read_bytes())
    sep_data = json.loads((data_dir / "separations.json").read_bytes())
    audit58 = json.loads((data_dir / "audit58.json").read_bytes())
    wit_bundle = json.loads((data_dir / "audit58_witnesses.json").read_bytes())
    sturm_ref = json.loads((base_dir / "evidence/CENSUS_STURM.json").read_bytes())

    validate(census75, audit58, wit_bundle, base_dir)
    cross_check_csvs(base_dir, census75, audit58)

    # Strict CHECKSUMS.sha256 check in clean mode (including completeness over the edition folder)
    checksum_status = "skipped_for_control"
    csum_file = base_dir / "CHECKSUMS.sha256"
    if control is None and csum_file.exists():
        listed: dict[str, str] = {}
        for line in csum_file.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line:
                continue
            want_hex, rel_path = line.split(None, 1)
            rel_path = rel_path.lstrip("*")
            require(rel_path not in listed, f"Duplicate entry in CHECKSUMS.sha256: {rel_path}")
            listed[rel_path] = want_hex
            fp = base_dir / rel_path
            if not fp.exists():
                fail(f"Checksum missing file: {rel_path}")
                continue
            got_hex = hashlib.sha256(fp.read_bytes()).hexdigest()
            if got_hex != want_hex:
                fail(f"Checksum mismatch: {rel_path}")
        # Verify no unchecksummed files exist (ignoring .git, __pycache__, *.pyc, transient theta-results.json)
        actual_files = {
            p.relative_to(base_dir).as_posix()
            for p in base_dir.rglob("*")
            if p.is_file()
            and ".git" not in p.relative_to(base_dir).parts
            and "__pycache__" not in p.relative_to(base_dir).parts
            and p.suffix != ".pyc"
            and p.name not in ("CHECKSUMS.sha256", "theta-results.json")
        }
        extra = sorted(actual_files - set(listed))
        if extra:
            fail(f"Unchecksummed files in edition: {extra[:5]}")
        checksum_status = f"verified_{len(listed)}_files"

    # 1. Reconstruct full 5,189-class register from the 10 ordered delta pieces
    grams: list[list[list[int]]] = []
    edges: set[tuple[int, int]] = set()
    edge_labels: dict[tuple[int, int], str] = {}
    for piece_meta in manifest["register_delta_chain"]:
        p_obj = json.loads((base_dir / piece_meta["file"]).read_bytes())
        if p_obj["first_id"] != len(grams):
            fail(f"Delta piece {piece_meta['file']} start mismatch: {p_obj['first_id']} != {len(grams)}")
        grams.extend(p_obj["grams"])
        for a, b, lbl in p_obj["edges"]:
            e = (min(a, b), max(a, b))
            edges.add(e)
            if lbl:
                edge_labels[e] = lbl
        if p_obj["expected_cumulative_edges"] is not None and len(edges) != p_obj["expected_cumulative_edges"]:
            fail(f"Cumulative edge count mismatch at {piece_meta['file']}: {len(edges)} != {p_obj['expected_cumulative_edges']}")

    for row in census75["rows"]:
        ids = row["register_ids"]
        require(len(ids) == len(row["members"]) == 2 and set(ids) == {m["id"] for m in row["members"]}, "member list mismatch")
        # lead R179: with accept_member_basis_change a member may be presented in another integral basis,
        # provided an explicit unimodular isometry to its register Gram exists
        require(all(0 <= m["id"] < len(grams) and (m["gram"] == grams[m["id"]] or (accept_member_basis_change and
                    find_isometries(m["gram"], grams[m["id"]], limit=1))) for m in row["members"]),
                "literal member differs from register")
    for key, w in wit_bundle["witnesses"].items():
        if w["kind"] == "DERIVED":
            pair = tuple(sorted(w["parent_register_ids"]))
            require(edge_labels.get(pair) == w["parent"], f"{key} wrong parent edge")

    # Apply requested control mutation in-memory AFTER loading canonical files
    control_desc = None
    allow_basis_change = False
    if control == "basis-change":
        allow_basis_change = True
        V = [[1, 1, 0, 0], [1, 2, 1, 0], [0, 1, 2, 1], [0, 0, 0, -1]]
        assert abs(det_int(V)) == 1
        mutated_ids = [0, 22, 82, 459]
        for cid in mutated_ids:
            grams[cid] = congr(grams[cid], V)
        for row in census75["rows"]:
            for m in row["members"]:
                if m["id"] in mutated_ids:
                    m["gram"] = congr(m["gram"], V)
        control_desc = {
            "kind": "harmless_basis_change",
            "expected_outcome": "PASS",
            "V": V,
            "det_V": det_int(V),
            "mutated_register_ids": mutated_ids,
        }
    elif control == "damaged":
        allow_basis_change = True
        grams[26][0][1] += 1
        grams[26][1][0] += 1
        for row in census75["rows"]:
            for m in row["members"]:
                if m["id"] == 26:
                    m["gram"][0][1] += 1
                    m["gram"][1][0] += 1
        control_desc = {
            "kind": "damaged_row",
            "expected_outcome": "FAIL",
            "damaged_register_id": 26,
            "key": "R13",
            "perturbation": "G[0][1] += 1, G[1][0] += 1",
        }
    elif control == "swapped":
        allow_basis_change = True
        grams[108], grams[110] = grams[110], grams[108]
        for row in census75["rows"]:
            for m in row["members"]:
                if m["id"] == 108:
                    m["gram"] = copy.deepcopy(grams[108])
                elif m["id"] == 110:
                    m["gram"] = copy.deepcopy(grams[110])
        control_desc = {
            "kind": "swapped_same_det_rows",
            "expected_outcome": "FAIL",
            "swapped_register_ids": [108, 110],
            "keys": ["R54", "R55"],
        }
    elif control is not None:
        raise ValueError(f"Unknown control mode: {control}")

    # Verify register graph & clique sizes
    adj = [set() for _ in grams]
    for i, j in edges:
        if not (0 <= i < j < len(grams)):
            fail(f"Edge out of range: {(i, j)}")
        else:
            adj[i].add(j)
            adj[j].add(i)
    components = sorted({tuple(sorted({i} | s)) for i, s in enumerate(adj)})
    for grp in components:
        for i in grp:
            if ({i} | adj[i]) != set(grp):
                fail(f"Component not a clique: {grp}")
                break
    sizes = {str(k): v for k, v in sorted(Counter(map(len, components)).items())}
    if (len(grams), len(edges), len(components), sizes) != (5189, 3310, 2356, {"2": 1879, "3": 477}):
        fail(f"Register counts mismatch: classes={len(grams)} edges={len(edges)} spectra={len(components)} sizes={sizes}")

    # Verify all 5,189 Grams are positive definite, primitive (content=1), and constant det per clique
    prim_dets = []
    for idx, g in enumerate(grams):
        if not is_posdef_int(g):
            fail(f"Class {idx} not positive-definite symmetric 4x4 integer Gram")
            prim_dets.append(-1)
            continue
        c = gram_content(g)
        if c != 1:
            fail(f"Class {idx} not primitive (content={c})")
        prim_dets.append(det_int(g) // (c ** 4))
    for grp in components:
        if len({prim_dets[i] for i in grp}) != 1:
            fail(f"Non-constant determinant in clique {grp}: {[prim_dets[i] for i in grp]}")

    grams_sha = hashlib.sha256(json.dumps(grams, separators=(",", ":")).encode()).hexdigest()
    if not allow_basis_change and grams_sha != manifest["grams_sha256"]:
        fail(f"Canonical grams_sha256 mismatch: {grams_sha} != {manifest['grams_sha256']}")

    # 2. Verify 75-row primitive window through det 35,000 + cross-check reference CENSUS_STURM.json!
    win_groups = {grp for grp in components if 0 < prim_dets[grp[0]] <= 35000}
    c75_groups = {tuple(sorted(r["register_ids"])) for r in census75["rows"]}
    if len(census75["rows"]) != 75 or win_groups != c75_groups:
        fail(f"75-row window mismatch: census75={len(census75['rows'])}, win_groups={len(win_groups)}")

    sturm_by_key = {r["key"]: r for r in sturm_ref["rows"]}
    require(len(sturm_ref["rows"]) == len(sturm_by_key) == 75 and set(sturm_by_key) == {r["key"] for r in census75["rows"]},
            "evidence/CENSUS_STURM.json key set mismatch")

    for row in census75["rows"]:
        key = row["key"]
        id0, id1 = row["register_ids"]
        g0, g1 = grams[id0], grams[id1]
        for m in row["members"]:
            cid = m["id"]
            if grams[cid] != m["gram"] and not (accept_member_basis_change and find_isometries(m["gram"], grams[cid], limit=1)):
                fail(f"Window row {key} member {cid} Gram disagrees with register")
            if det_int(grams[cid]) != row["det_primitive"]:
                fail(f"Window row {key} member {cid} det {det_int(grams[cid])} != {row['det_primitive']}")
            if gram_parity(grams[cid]) != m["primitive_parity"]:
                fail(f"Window row {key} member {cid} parity mismatch")
            if even_form_level(grams[cid]) != m["level_even_form"]:
                fail(f"Window row {key} member {cid} level mismatch")
        # Cross-check CENSUS_STURM.json metadata & theta prefix (catches equal-det full-spectrum swaps!)
        sr = sturm_by_key[key]
        if sr["ids"] != row["register_ids"] or sr["det"] != row["det_primitive"] or sr["level"] != row["level_even_form"] or sr["even"] != (row["parity"] == "even"):
            fail(f"Window row {key} metadata disagrees with evidence/CENSUS_STURM.json")
        if "sturm_bound" in row and row["sturm_bound"] != sr["bound"]:
            fail(f"Window row {key} sturm_bound disagrees with evidence/CENSUS_STURM.json")
        if is_posdef_int(g0) and is_posdef_int(g1):
            if find_isometries(g0, g1, limit=1):
                fail(f"Window row {key} members {id0},{id1} are isometric!")
            t0 = theta_counts(g0, theta_bound)
            t1 = theta_counts(g1, theta_bound)
            if t0 != t1:
                fail(f"Window row {key} members {id0},{id1} have DIFFERENT theta series within norm {theta_bound}!")
            rawscale = 2 if sr["even"] else 1
            max_exp = min(theta_bound // rawscale, sr["bound"])
            for exp in range(max_exp + 1):
                if t0.get(exp * rawscale, 0) != sr["coefficients"][exp]:
                    fail(f"Window row {key} theta differs from reference CENSUS_STURM.json at exponent {exp} (possible spectrum swap!)")
                    break

    # 3. Verify 32,805 trio distinctness
    trio = sep_data["det_32805_trio"]
    trio_ids = trio["register_ids"]
    for i in range(3):
        for j in range(i + 1, 3):
            ga, gb = grams[trio_ids[i][0]], grams[trio_ids[j][0]]
            diff = first_theta_diff(ga, gb, max_bound=80)
            if diff is None:
                fail(f"det 32,805 spectra {trio['keys'][i]} and {trio['keys'][j]} not separated through norm 80")
            for a in trio_ids[i]:
                for b in trio_ids[j]:
                    if find_isometries(grams[a], grams[b], limit=1):
                        fail(f"det 32,805 cross-isometry between {a} and {b}")

    # 4. Verify R41 vs historical det-23,716 parent & isometric derived members
    r41s = sep_data["r41_vs_historical_23716"]
    hp = r41s["historical_parent_gram"]
    hm0, hm1 = r41s["historical_derived_member_grams"]
    Uh = r41s["historical_members_isometry_U"]
    if abs(det_int(Uh)) != 1 or congr(hm0, Uh) != hm1:
        fail("Historical det-23,716 derived pair isometry witness failed")
    for cid in r41s["r41_register_ids"]:
        if find_isometries(hp, grams[cid], limit=1) or find_isometries(hm0, grams[cid], limit=1):
            fail(f"R41 class {cid} matches historical det-23,716 lattice!")
    if first_theta_diff(hp, grams[82], max_bound=60) is None:
        fail("R41 and historical det-23,716 parent not separated in theta!")

    # 5. Verify T886 and T682 triples in archived order (all 6 integral isometries)
    triples_verified = 0
    for tr in triples_data["triples"]:
        ids = tr["in_archive_order"]
        if tuple(sorted(ids)) not in components:
            fail(f"Triple {tr['key']} component {sorted(ids)} missing from register")
        for iso_rec, g_src in zip(tr["isometries_src_to_reg"], tr["source_grams"]):
            cid = iso_rec["register_id"]
            U = iso_rec["U"]
            if abs(det_int(U)) != 1:
                fail(f"Triple {tr['key']} witness det(U) != +-1")
            if congr(g_src, U) == grams[cid]:
                triples_verified += 1
            elif allow_basis_change and find_isometries(g_src, grams[cid], limit=1):
                triples_verified += 1
            else:
                fail(f"Triple {tr['key']} source member {iso_rec['source_member']} failed isometry to register id {cid}")
        for a in range(3):
            for b in range(a + 1, 3):
                if find_isometries(grams[ids[a]], grams[ids[b]], limit=1):
                    fail(f"Triple {tr['key']} members {ids[a]}, {ids[b]} are isometric!")
        for a, b, lbl in tr["register_edges"]:
            if edge_labels.get((min(a, b), max(a, b))) != lbl:
                fail(f"Triple {tr['key']} register edge {(a, b)} label mismatch (want {lbl})")

    # 6. Replay all 58 inherited row transfers & scales directly against reconstructed register Grams
    if not verify_cs_theorem1():
        fail("Conway-Sloane Theorem 1 144-coset bijection failed")

    W_cs = [[3, -1, -1, -1], [1, 3, 1, -1], [1, -1, 3, 1], [1, 1, -1, 3]]
    V_cs = [[v if i != j else -3 for j, v in enumerate(r)] for i, r in enumerate(W_cs)]
    cs_frames = [mat_T(W_cs), mat_T(V_cs)]
    templates = wit_bundle["pencil_templates"]
    witnesses = wit_bundle["witnesses"]
    assert len(audit58["rows"]) == 58 and len(witnesses) == 58

    def verify_map(G_model: list[list[int]], G_target: list[list[int]], U: list[list[int]], label: str):
        if abs(det_int(U)) != 1:
            fail(f"{label}: det(U) != +-1")
            return
        if congr(G_model, U) == G_target:
            return
        if allow_basis_change and find_isometries(G_model, G_target, limit=1):
            return
        fail(f"{label}: transfer U^T G_model U != G_target (and no unimodular isometry)")

    replayed_58 = 0
    for arow in audit58["rows"]:
        key = arow["key"]
        w = witnesses[key]
        kind = w["kind"]
        if kind == "FAMILY":
            for pl in w["placements"]:
                pfam = pl["family"]
                if pfam == "CS_printed_direct":
                    ws = pl["weights_int"]
                    div = pl["divisor"]
                    for mrec in pl["maps"]:
                        ref = cs_frames[0 if mrec["cs_sign"] == "+" else 1]
                        Gm = [
                            [exact_div(sum(ws[a] * ref[a][i] * ref[a][j] for a in range(4)), div) for j in range(4)]
                            for i in range(4)
                        ]
                        verify_map(Gm, grams[mrec["native_id"]], mrec["U"], f"{key}:CS_direct")
                elif pfam == "CS_printed_printedpy":
                    xv = pl["x"]
                    div = pl["divisor"]
                    for mrec in pl["maps"]:
                        B = W_cs if mrec["cs_sign"] == "+" else V_cs
                        Gm = [
                            [exact_div(sum(B[p][t] * B[q][t] * xv[t] for t in range(4)), div) for q in range(4)]
                            for p in range(4)
                        ]
                        verify_map(Gm, grams[mrec["native_id"]], mrec["U"], f"{key}:CS_printedpy")
                elif pfam == "CS_printed_frame":
                    wq = [Fraction(s) for s in pl["weights_rational"]]
                    p_ord = pl["axis_order"]
                    for mrec in pl["maps"]:
                        ref = cs_frames[0 if mrec["cs_sign"] == "+" else 1]
                        frame = [ref[j] for j in p_ord]
                        U = mrec["U"]
                        X = mat_mul(frame, U)
                        recon = [
                            [sum(wq[a] * X[a][i] * X[a][j] for a in range(4)) for j in range(4)]
                            for i in range(4)
                        ]
                        if not all(val.denominator == 1 for row in recon for val in row):
                            fail(f"{key}:CS_frame non-integral")
                            continue
                        G_rec = [[int(val.numerator) for val in row] for row in recon]
                        if G_rec == grams[mrec["native_id"]]:
                            continue
                        if allow_basis_change and find_isometries(G_rec, grams[mrec["native_id"]], limit=1):
                            continue
                        fail(f"{key}:CS_frame mismatch for id {mrec['native_id']}")
                elif pfam == "pencil":
                    pair = templates[pl["pencil_name"]]
                    st = pl["st"]
                    cs = pl["content_scale"]
                    for mrec in pl["maps"]:
                        ts = pair[mrec["template_side"]]
                        Gm = [[st[0] * ts[0][i][j] + st[1] * ts[1][i][j] for j in range(4)] for i in range(4)]
                        Gt = [[cs * x for x in row] for row in grams[mrec["native_id"]]]
                        verify_map(Gm, Gt, mrec["U"], f"{key}:pencil:{pl['pencil_name']}")
                    if "r178_r11_join" in pl:
                        rj = pl["r178_r11_join"]
                        for b in rj["bindings"]:
                            g_src = rj["source_grams"][b["source_member"]]
                            nid = b["native_id"]
                            if congr(grams[nid], b["U"]) == g_src:
                                continue
                            if allow_basis_change and find_isometries(grams[nid], g_src, limit=1):
                                continue
                            fail(f"R11:r178_join failed for id {nid}")
                elif pfam == "tensor_triple":
                    M = pl["M"]
                    stt = [M[0][0], M[0][1], M[1][1]]
                    cs = pl["content_scale"]
                    for mrec in pl["maps"]:
                        ts = tgens(mrec["tensor_member"])
                        Gm = [[sum(stt[a] * ts[a][i][j] for a in range(3)) for j in range(4)] for i in range(4)]
                        Gt = [[cs * x for x in row] for row in grams[mrec["native_id"]]]
                        verify_map(Gm, Gt, mrec["U"], f"{key}:tensor_triple")
        elif kind == "PAIR-PROOF":
            sn, sd = w["scale_num"], w["scale_den"]
            for b in w["bindings"]:
                g_src = [[sn * x for x in row] for row in w["source_grams"][b["source_idx"]]]
                nid = w["register_ids"][b["native_slot"]]
                g_tgt = [[sd * x for x in row] for row in grams[nid]]
                verify_map(g_src, g_tgt, b["U"], f"{key}:pairproof")
        elif kind == "DERIVED":
            p_ids = w["parent_register_ids"]
            for pid in p_ids:
                elem_d2, r_cnt = check_unique_shadow(grams[pid])
                if not (elem_d2 and r_cnt == 1):
                    fail(f"{key}: parent id {pid} failed unique shadow (elem_d2={elem_d2}, r={r_cnt})")
            for lk in w["even_sublattice_links"]:
                cid, pid = lk["child_id"], lk["parent_id"]
                U_child = lk["U_to_parent"]
                if "B_even" in lk:
                    B_ev = lk["B_even"]
                    E_c = congr(grams[cid], B_ev)
                    if any(E_c[i][i] % 2 != 0 for i in range(4)):
                        fail(f"{key}: B_even^T G[{cid}] B_even is not even")
                    verify_map(E_c, grams[pid], U_child, f"{key}:child_map({cid}->{pid})")
                else:
                    E_c = even_sublattice_gram(grams[cid])
                    verify_map(E_c, grams[pid], U_child, f"{key}:child_map({cid}->{pid})")
            if w["child_pencil"]:
                cp = w["child_pencil"]
                tpair = templates[cp["target_family"]]
                st_i = cp["st_int"]
                cd = cp["content_divisor"]
                for cm in cp["child_maps"]:
                    ts = tpair[cm["template_side"]]
                    Gm = [[exact_div((st_i[0] * ts[0][i][j] + st_i[1] * ts[1][i][j]), cd) for j in range(4)] for i in range(4)]
                    verify_map(Gm, grams[cm["child_id"]], cm["U"], f"{key}:child_pencil")
        replayed_58 += 1

    elapsed = round(time.perf_counter() - t_start, 4)
    ok = len(errors) == 0
    report = {
        "timestamp_utc": now_utc,
        "platform": platform.system(),
        "python_version": platform.python_version(),
        "console_hwnd": console_hwnd(),
        "claim_verified": "Claim R1: 5,189-class register, 75-row window, separations, triples, 58 inherited witness transfers, JSON/CSV/reference/CHECKSUMS cross-checks.",
        "control": control or "clean",
        "control_details": control_desc,
        "checksum_status": checksum_status,
        "pass": ok,
        "elapsed_seconds": elapsed,
        "register": {
            "classes": len(grams),
            "edges": len(edges),
            "spectra": len(components),
            "clique_sizes": sizes,
            "grams_sha256": grams_sha,
        },
        "window75_count": len(census75["rows"]),
        "triples_isometries_verified": triples_verified,
        "audit58_replayed": replayed_58,
        "census75_counts_by_verdict_code": census75.get("counts_by_verdict_code"),
        "census75_counts_by_r178_import_verdict_code": census75.get("counts_by_r178_import_verdict_code"),
        "audit58_counts_by_proof_type": audit58["counts_by_proof_type"],
        "audit58_counts_by_verdict_code": audit58["counts_by_verdict_code"],
        "errors": errors,
    }
    return ok, report


def main() -> int:
    parser = argparse.ArgumentParser(description="Portable stdlib reader for the Rank-4 Isospectral Census Edition.")
    parser.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent, help="Dataset root directory.")
    parser.add_argument("--control", choices=["basis-change", "damaged", "swapped"], default=None, help="Run built-in control test.")
    parser.add_argument("--theta-bound", type=int, default=50, help="Squared-norm bound for window theta checks.")
    parser.add_argument("--out", type=Path, default=None, help="Optional JSON report output path.")
    args = parser.parse_args()

    try:
        ok, rep = verify_dataset(args.data_dir, control=args.control, theta_bound=args.theta_bound)
    except (ValueError, KeyError, IndexError, TypeError, AssertionError) as exc:
        print(f"FAIL Claim R1 invalid evidence: {exc}", file=sys.stderr)
        return 1
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_bytes((json.dumps(rep, indent=2) + "\n").encode("utf-8"))
    status = "PASS" if ok else "FAIL"
    print(
        f"{status} Claim R1 mode={rep['control']} checksums={rep['checksum_status']} "
        f"classes={rep['register']['classes']} edges={rep['register']['edges']} "
        f"spectra={rep['register']['spectra']} window={rep['window75_count']} "
        f"triples_iso={rep['triples_isometries_verified']}/6 audit58={rep['audit58_replayed']}/58 "
        f"elapsed={rep['elapsed_seconds']}s errors={len(rep['errors'])} hwnd={rep['console_hwnd']}"
    )
    if rep["errors"]:
        for e in rep["errors"][:10]:
            print(f"  ERROR: {e}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
