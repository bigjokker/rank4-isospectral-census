"""Certify equal theta series and distinct isometry classes on the literal 75-row dataset.

Mathematical claim verified:
  Claim T1 (Direct Modular Sturm-Bound Theta Equality & Exact Non-Isometry for All 75 Pairs):
    For every one of the 75 literal census pairs in data/census75.json, verifies primitivity,
    positive definiteness, constant determinant, parity, even-form level N, exact equality of
    theta series through the inclusive weight-2 Gamma0(N) Sturm bound floor(index / 6) (largest
    bound 4,800), exact non-isometry via finite column-box basis search, and explicit first
    separating raw norms for all 10 equal-determinant pairs of spectra. Also verifies three
    internal numerical controls (identical Gram isometry, perturbed norm separation, four squares).

    Note: This proves pairwise equality and distinctness (fibre size >= 2). Exact fibre size = 2
    is verified separately from single-member blind inversion by verify_fibres.py (Claim F1).

Usage:
  python -I -S -B verify_theta.py data/census75.json theta-results.json [--reference evidence/CENSUS_STURM.json]

Zero external dependencies (Python 3.10+ standard library only). Author pseudonym: bigjokker.
"""
import argparse
from copy import deepcopy
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import json
import sys


def factors(x):
    ps = []
    for p in range(2, isqrt(x) + 1):
        if x % p == 0:
            ps.append(p)
            while x % p == 0:
                x //= p
    return ps + ([x] if x > 1 else [])


def decompose(G):
    assert all(len(r) == 4 for r in G) and all(G[i][j] == G[j][i] for i in range(4) for j in range(4))
    L = [[F(i == j) for j in range(4)] for i in range(4)]
    D = []
    for i in range(4):
        d = G[i][i] - sum(D[k] * L[i][k] ** 2 for k in range(i))
        D.append(F(d))
        assert d > 0
        for j in range(i + 1, 4):
            L[j][i] = (G[j][i] - sum(D[k] * L[i][k] * L[j][k] for k in range(i))) / F(d)
    den = [lcm(*(L[j][i].denominator for j in range(i, 4))) for i in range(4)]
    M = lcm(*((d / (b * b)).denominator for d, b in zip(D, den)))
    weights = [int(M * D[i] / (den[i] * den[i])) for i in range(4)]
    rows = [[int(den[i] * L[j][i]) for j in range(4)] for i in range(4)]
    return int(prod(D)), M, weights, rows


def enumerate_vectors(G, cap, targets=None):
    det, scale, ws, rows = decompose(G)
    hist = [0] * (cap + 1)
    points = {t: [] for t in targets or ()}
    v = [0] * 4

    def go(i, rem):
        if i < 0:
            assert rem % scale == 0
            q = cap - rem // scale
            hist[q] += 1
            if q in points:
                points[q].append(tuple(v))
            return
        row = rows[i]
        b = row[i]
        shift = sum(row[j] * v[j] for j in range(i + 1, 4))
        rad = isqrt(rem // ws[i])
        for z in range(-((rad + shift) // b), (rad - shift) // b + 1):
            v[i] = z
            go(i - 1, rem - ws[i] * (b * z + shift) ** 2)

    go(3, scale * cap)
    return hist, points


def inverse(G):
    A = [[F(x) for x in row] + [F(i == j) for j in range(4)] for i, row in enumerate(G)]
    for i in range(4):
        d = A[i][i]
        assert d
        A[i] = [x / d for x in A[i]]
        for j in range(4):
            if i != j:
                a = A[j][i]
                A[j] = [x - a * y for x, y in zip(A[j], A[i])]
    return [r[4:] for r in A]


def level(G):
    inv = inverse(G)
    return lcm(*(x.denominator for row in inv for x in row), *((inv[i][i] / 2).denominator for i in range(4)))


def no_isometry(A, B):
    # A unimodular isometry must send each basis vector to a vector of its specified length.
    lengths = [r[i] for i, r in enumerate(A)]
    _, points = enumerate_vectors(B, max(lengths), set(lengths))
    states = [[]]
    stages = []
    for j in sorted(range(4), key=lambda i: len(points[lengths[i]])):
        nxt = []
        for z in points[lengths[j]]:
            yz = [sum(v * w for v, w in zip(row, z)) for row in B]
            nxt.extend(s + [(j, z)] for s in states if all(sum(t * x for t, x in zip(y, yz)) == A[k][j] for k, y in s))
        states = nxt
        stages.append(len(states))
        if not states:
            break
    return stages


def compute_theta_table(data_path: Path) -> dict:
    if not __debug__:
        raise ValueError("run with Python assertions enabled")
    source = data_path.read_bytes()
    dataset = json.loads(source)["rows"]
    results = []
    series = {}
    for row in dataset:
        gs = [v["gram"] for v in row["members"]]
        assert all(gcd(*(t for r in g for t in r)) == 1 for g in gs)
        det = decompose(gs[0])[0]
        assert det == decompose(gs[1])[0] == row["det_primitive"]
        even = [all(r[i] % 2 == 0 for i, r in enumerate(g)) for g in gs]
        assert even[0] == even[1] and even[0] == (row["parity"] == "even")
        rawscale = 2 if even[0] else 1
        levels = [level([[t * (2 // rawscale) for t in r] for r in g]) for g in gs]
        N = levels[0]
        assert levels == [row["level_even_form"]] * 2
        index = N
        for p in factors(N):
            index = index // p * (p + 1)
        bound = index // 6
        hs = [enumerate_vectors(g, bound * rawscale)[0] for g in gs]
        co = [h[::rawscale] for h in hs]
        assert all(len(a) == bound + 1 for a in co)
        assert co[0] == co[1] and co[0][0] == 1
        stages = no_isometry(*gs)
        assert stages[-1] == 0
        key = row["key"]
        series[key] = hs[0]
        results.append({
            "key": key,
            "ids": row["register_ids"],
            "det": det,
            "level": N,
            "even": even[0],
            "index": index,
            "bound": bound,
            "nonisometry_column_counts": stages,
            "coefficients": co[0],
        })
    separated = []
    for r, s in combinations(results, 2):
        if r["det"] == s["det"]:
            a, b = series[r["key"]], series[s["key"]]
            k = next(i for i, (x, y) in enumerate(zip(a, b)) if x != y)
            separated.append([r["key"], s["key"], k, a[k], b[k]])
    assert len(results) == 75 and len({r["key"] for r in results}) == 75
    g = dataset[0]["members"][0]["gram"]
    assert no_isometry(g, g)[-1] >= 2
    bad = deepcopy(g)
    bad[0][0] += 2
    assert enumerate_vectors(g, 60)[0] != enumerate_vectors(bad, 60)[0]
    assert enumerate_vectors([[2 * int(i == j) for i in range(4)] for j in range(4)], 4)[0] == [1, 0, 8, 0, 24]
    return {
        "input_sha256": sha256(source).hexdigest(),
        "rows": results,
        "same_determinant_separations": separated,
        "equalities": len(results),
        "largest_bound": max(r["bound"] for r in results),
        "controls": ["identical members have isometries", "changed norm separates", "four squares at 0,1,2"],
    }


def compare_reference(result: dict, ref: dict, allow_basis_change: bool = False) -> None:
    if len(result["rows"]) != len(ref["rows"]) or len(result["rows"]) != 75:
        raise ValueError("reference row count mismatch")
    for got, want in zip(result["rows"], ref["rows"]):
        for field in ("key", "ids", "det", "level", "even", "index", "bound", "coefficients"):
            if got[field] != want[field]:
                raise ValueError(f"reference mismatch on {got['key']} field {field}")
    if result["same_determinant_separations"] != ref["same_determinant_separations"]:
        raise ValueError("reference same_determinant_separations mismatch")
    if not allow_basis_change and result != ref:
        raise ValueError("exact reference table mismatch (input_sha256 or column counts differ)")


def main() -> int:
    if not __debug__:
        raise ValueError("run with Python assertions enabled")
    ap = argparse.ArgumentParser(description="Verify all 75 census pairs through their exact weight-2 Sturm bounds.")
    ap.add_argument("data", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--reference", type=Path, default=None, help="Optional reference CENSUS_STURM.json to verify against.")
    ap.add_argument("--allow-basis-change", action="store_true", help="Ignore input_sha256/column-count basis differences against --reference.")
    args = ap.parse_args()
    try:
        result = compute_theta_table(args.data)
        if args.reference is not None:
            ref = json.loads(args.reference.read_bytes())
            compare_reference(result, ref, allow_basis_change=args.allow_basis_change)
    except (AssertionError, ValueError, KeyError, IndexError, TypeError) as exc:
        print(f"FAIL Claim T1 theta/Sturm verification: {exc}", file=sys.stderr)
        return 1
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes((json.dumps(result, separators=(",", ":")) + "\n").encode("utf-8"))
    print(
        f"PASS Claim T1: {result['equalities']} literal distinct pairs, "
        f"{len(result['same_determinant_separations'])} equal-determinant separations, "
        f"largest bound {result['largest_bound']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
