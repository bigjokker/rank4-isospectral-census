"""Verifier for the 855-spectrum extension: exact fibre size two for every nonsquare spectrum of the register.

Claim X1. Each of the 855 distinct theta series of nonsquare primitive determinant that occur in the ten register
deltas of this edition has exactly two integral isometry classes of positive definite quaternary lattices.
Claim X2 (separate). Each of these spectra has a neighbourhood, up to scale, containing no three pairwise
nonisometric lattices with equal theta series. Only its finite certificates are checked here.

Modes (Python 3.10 or later, standard library only, run from the edition root with assertions enabled):

  python -I -S -B verify_855.py                  full: every check below is recomputed (LIVE); a few minutes
  python -I -S -B verify_855.py --mode quick     quick: stored decisions re-verified; leaf completeness and the
                                                 Sturm coefficient tables are taken from stored digests (STORED)

Each check in the report carries "LIVE" (recomputed by this run from the Gram matrices) or "STORED" (a comparison
with a recorded table or digest). Only a full run is a live proof of X1. Options: --workers N, --out REPORT.json
(write it outside the edition), --skip-controls, --skip-local, --write-fresh PATH.

Author pseudonym: bigjokker. MIT licence (see LICENSES/MIT.txt).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import sys
import time
from array import array
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import verify_fibres as pub  # the public v2026-12-10 engine: ellipsoids, isometries, Sturm bound, inverse search

EV = "evidence/register855"
EXPECT = {
    "spectra": 855, "determinants": 137, "members": 1710, "smallest_det": 1729, "largest_det": 891054727244352,
    "overlap_published_75": 21, "new_relative_to_published_75": 834, "union_with_published_75": 909,
    "doubled_odd": 32, "forward_leaves": 3751, "forward_gaps": 666, "forward_maps": 3079, "forward_late": 6,
    "reverse_leaves": 4492, "reverse_gaps": 1413, "reverse_maps": 3079, "distinctions": 13308,
    "max_raw_sturm": 419904, "max_level": 577368, "rank10": 1704, "rank7": 6,
}
EXCEPTIONAL = [3618, 3625, 3629, 3630, 5106, 5166]
CONTROL_IDS = [208, 209, 750]


class Fail(Exception):
    def __init__(self, code: str, msg: str):
        super().__init__(f"{code}: {msg}")
        self.code = code


def need(ok: bool, code: str, msg: str) -> None:
    if not ok:
        raise Fail(code, msg)


def console_hwnd():
    if platform.system() != "Windows":
        return None
    try:
        import ctypes
        return int(ctypes.windll.kernel32.GetConsoleWindow())
    except Exception:
        return -1


def load(base: Path, rel: str):
    return json.loads((base / rel).read_bytes())


def scaled(g, s):
    return [[s * x for x in r] for r in g]


def key(g):
    return tuple(tuple(r) for r in g)


def full_count(g, n):
    """Number of lattice vectors of norm n (both signs)."""
    return 2 * pub.half_histogram(g, n)[n] if n else 1


def first_difference(a, b):
    return min((n for n in set(a) | set(b) if a[n] != b[n]), default=None)


def half_digest(h, bound):
    buf = array("I", [h.get(n, 0) for n in range(1, bound + 1)])
    if sys.byteorder != "little":
        buf.byteswap()
    return hashlib.sha256(buf.tobytes()).hexdigest(), sum(buf)


# ----------------------------------------------------------------------------------------------- targets (LIVE)

def reconstruct(base: Path):
    """Connected components of the isospectrality edges of the ten deltas, with primitive Gram matrices."""
    grams, edges = [], []
    for seg in load(base, "data/source_manifest.json")["register_delta_chain"]:
        piece = load(base, seg["file"])
        need(piece["first_id"] == len(grams), "DELTA_ORDER", seg["file"])
        grams.extend(piece["grams"])
        edges.extend((a, b, t) for a, b, t in piece["edges"])
    parent = list(range(len(grams)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b, _ in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)
    comps = defaultdict(list)
    for i in range(len(grams)):
        comps[find(i)].append(i)
    tags = defaultdict(set)
    for a, b, t in edges:
        tags[find(a)].add(t)
    out = []
    for root, ids in comps.items():
        prim = []
        for i in ids:
            c = math.gcd(*(x for r in grams[i] for x in r))
            prim.append([[x // c for x in r] for r in grams[i]])
        d = pub.det_small(prim[0])
        need(all(pub.det_small(g) == d for g in prim), "COMPONENT_DET", str(ids))
        out.append(dict(ids=sorted(ids), det=d, grams=[prim[ids.index(i)] for i in sorted(ids)], labels=sorted(tags[root])))
    return len(grams), out


def targets_from_components(comps):
    rows = []
    for c in sorted(comps, key=lambda c: (c["det"], c["ids"])):
        if math.isqrt(c["det"]) ** 2 == c["det"]:
            continue
        need(len(c["ids"]) == 2, "NONSQUARE_SIZE", f"nonsquare component {c['ids']} has {len(c['ids'])} members")
        par = [any(g[i][i] % 2 for i in range(4)) for g in c["grams"]]
        need(par[0] == par[1], "PARITY", str(c["ids"]))
        rows.append(dict(key=f"{c['ids'][0]}_{c['ids'][1]}", register_ids=c["ids"], det_primitive=c["det"],
                         scale=2 if par[0] else 1, labels=c["labels"], grams=c["grams"]))
    return rows


def check_targets(stored: dict, live_rows: list, census75: list):
    """Compare the shipped target table with the live reconstruction; join the published 75 by spectrum key."""
    want = {r["key"]: r for r in live_rows}
    have = {}
    for r in stored["rows"]:
        need(r["key"] not in have, "TARGET_DUPLICATE", r["key"])
        have[r["key"]] = r
    missing, extra = sorted(set(want) - set(have)), sorted(set(have) - set(want))
    need(not missing and not extra, "TARGET_MISSING", f"missing {missing[:3]} extra {extra[:3]}")
    for k, r in want.items():
        h = have[k]
        for f in ("register_ids", "det_primitive", "scale", "labels", "grams"):
            need(h[f] == r[f], "TARGET_MISMATCH", f"{k} field {f} differs from the reconstruction")
    for r in stored["rows"]:
        c = {tuple(x["register_ids"]): x["key"] for x in census75}.get(tuple(r["register_ids"]))
        need(r["census75_key"] == c, "TARGET_MISMATCH", f"{r['key']} census75_key")
    pub75 = {tuple(r["register_ids"]): r for r in census75}
    overlap = []
    for r in live_rows:
        c = pub75.get(tuple(r["register_ids"]))
        if c is None:
            continue
        mem = {m["id"]: m["gram"] for m in c["members"]}
        need(sorted(mem) == r["register_ids"] and [mem[i] for i in r["register_ids"]] == r["grams"], "OVERLAP_GRAM", c["key"])
        overlap.append(dict(census_key=c["key"], register_ids=r["register_ids"], det_primitive=r["det_primitive"]))
    need([o["census_key"] for o in overlap] == [o["census_key"] for o in stored["overlap_published_75"]]
         and overlap == stored["overlap_published_75"], "OVERLAP_TABLE", "overlap list differs")
    need({tuple(o["register_ids"]) for o in overlap} == {tuple(r["register_ids"]) for r in census75 if not r["square_det"]},
         "OVERLAP_SCOPE", "overlap is not exactly the nonsquare published rows")
    return overlap


# ------------------------------------------------------------------------------------- per-spectrum work (LIVE)

def fresh_pass(item):
    """Inverse traversal from member 0 alone (public engine); every leaf decided against the identified members."""
    grams, scale, identify = item["grams"], item["scale"], item["identify"]
    native = [scaled(g, scale) for g in grams]
    anchor, _ = pub.lll_reduce_gram(native[item["anchor"]])
    leaves, window, nodes = pub.blind_inverse_candidates(anchor)
    ref = pub.half_histogram(anchor, window)
    found, dec, late, unknown = set(), Counter(), [], []
    for q in leaves:
        n = first_difference(ref, pub.half_histogram(q, window))
        if n is not None:
            dec["gap"] += 1
            continue
        for k in identify:
            u = pub.find_isometry(native[k], q)
            if u is not None:
                need(abs(pub.det_small(u)) == 1 and pub.congr(native[k], u) == q, "MAP_INVALID", "live map")
                found.add(k)
                dec["map"] += 1
                break
        else:
            _, bound = pub.sturm_raw(q, anchor)
            n = first_difference(pub.half_histogram(anchor, bound), pub.half_histogram(q, bound))
            if n is None:
                unknown.append(q)
            else:
                dec["late_gap"] += 1
                late.append(dict(gram=q, norm=n, counts=[full_count(anchor, n), full_count(q, n)], common_raw_bound=bound))
    return dict(key=item["key"], anchor=item["anchor"], identify=identify, window=window, nodes=nodes,
                leaves=len(leaves), decisions=dict(sorted(dec.items())), identified=sorted(found), late=late,
                unidentified=unknown)


def lower_bound(item):
    """Nonisometry by complete isometry search; equal coefficients through the common Sturm bound."""
    native = [scaled(g, item["scale"]) for g in item["grams"]]
    t = time.perf_counter()
    need(pub.det_small(native[0]) == pub.det_small(native[1]), "DET", item["key"])
    levels = [pub.level_even(g) for g in native]
    level, bound = pub.sturm_raw(*native)
    required = bound
    use = item.get("bound_override", bound)
    need(use >= required, "STURM_BOUND", f"{item['key']} compared through {use} < required {required}")
    hs = [pub.half_histogram(pub.lll_reduce_gram(g)[0], use) for g in native]
    n = first_difference(*hs)
    need(n is None, "THETA_UNEQUAL", f"{item['key']} differs at norm {n}")
    need(pub.find_isometry(native[0], native[1]) is None, "ISOMETRIC", item["key"])
    digest, vectors = half_digest(hs[0], use)
    return dict(key=item["key"], levels=levels, level=level, raw_sturm=bound, half_coefficients_sha256=digest,
                half_vectors=vectors, seconds=round(time.perf_counter() - t, 3))


def pool_map(fn, items, workers):
    if workers <= 1:
        return [fn(x) for x in items]
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    if platform.system() == "Windows" and not console_hwnd():
        w = Path(sys.executable).with_name("pythonw.exe")
        if w.exists():
            ctx.set_executable(str(w))
    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
        return list(ex.map(fn, items, chunksize=1))


# --------------------------------------------------------------------------- stored decisions, joined (LIVE recount)

def join_stored(base: Path, rows: list, astra_input: dict, fw: list, rv: list, late: list, distinct: list, sturm: list):
    by_key = {r["key"]: r for r in rows}
    tally = Counter()
    # Astra's frozen target table must equal ours (independent reconstruction).
    need(len(astra_input["rows"]) == len(rows), "INPUT_JOIN", "row count")
    need(sorted(tuple(a["ids"]) for a in astra_input["rows"]) == sorted(tuple(r["register_ids"]) for r in rows),
         "INPUT_JOIN", "frozen input ids differ from the register")
    for a in astra_input["rows"]:
        r = by_key.get(f"{a['ids'][0]}_{a['ids'][1]}")
        need(r is not None and r["det_primitive"] == a["det"] and r["grams"] == a["grams"] and r["labels"] == a["labels"],
             "INPUT_JOIN", f"{a['ids']}")
    extra = {}
    for e in late:
        extra.setdefault((tuple(e["ids"]), key(e["gram"])), []).append(e)
    seen = set()
    for f in fw:
        k = f"{f['ids'][0]}_{f['ids'][1]}"
        need(k in by_key and k not in seen, "FORWARD_JOIN", k)
        seen.add(k)
        r = by_key[k]
        need(f["scale"] == r["scale"] and f["det"] == r["det_primitive"], "FORWARD_JOIN", k)
        native = [scaled(g, r["scale"]) for g in r["grams"]]
        need(all(abs(pub.det_small(u)) == 1 for u in f["changes"]), "MAP_INVALID", f"{k} change of basis")
        red = [pub.congr(g, u) for g, u in zip(native, f["changes"])]
        anchor = red[0]
        need(pub.congr(native[0], f["anchor_map"]) == anchor, "MAP_INVALID", f"{k} anchor map")
        grams = [key(w["gram"]) for w in f["witnesses"]] + [key(g) for g in f["exceptions"]]
        need(len(grams) == len(set(grams)) == f["leaves"], "FORWARD_LEAVES", k)
        members = set()
        for w in f["witnesses"]:
            if "gap" in w:
                n, a, b = w["gap"]
                need(a != b and full_count(anchor, n) == a and full_count(w["gram"], n) == b, "GAP_INVALID", f"forward {k} norm {n}")
                tally["forward_gaps"] += 1
            else:
                j = r["register_ids"].index(w["member"])
                need(abs(pub.det_small(w["map"])) == 1 and pub.congr(red[j], w["map"]) == w["gram"], "MAP_INVALID", f"forward {k}")
                members.add(w["member"])
                tally["forward_maps"] += 1
        need(members == set(r["register_ids"]), "MEMBER_NOT_RECOVERED", f"forward {k}")
        for g in f["exceptions"]:
            es = extra.pop((tuple(r["register_ids"]), key(g)), None)
            need(es is not None and len(es) == 1, "LATE_JOIN", f"forward {k} exception without a late decision")
            n, a, b = es[0]["gap"]
            bound = pub.sturm_raw(anchor, g)[1]
            need(es[0]["common_raw_bound"] == bound and n <= bound, "STURM_BOUND", f"late {k}")
            need(a != b and full_count(anchor, n) == a and full_count(g, n) == b, "GAP_INVALID", f"late {k} norm {n}")
            tally["forward_late"] += 1
        tally["forward_leaves"] += f["leaves"]
    need(seen == set(by_key) and not extra, "FORWARD_JOIN", "forward rows or late decisions unmatched")
    # Reverse pass: the public engine from the other member; first three rows are the 88,209 withheld controls.
    ctrl = astra_input["control"]
    need(ctrl["ids"] == CONTROL_IDS and [x["ids"] for x in rv[:3]] == [CONTROL_IDS] * 3, "CONTROL_JOIN", "control rows")
    withheld_ids = set()
    for x in rv[:3]:
        named = {w.get("register_id") for w in x["witnesses"] if "map" in w}
        withheld = [i for i in CONTROL_IDS if i not in named]
        need(len(withheld) == 1 and x["additional"], "CONTROL_STORED", "no withheld member")
        withheld_ids.add(withheld[0])
        g = ctrl["grams"][CONTROL_IDS.index(withheld[0])]
        need(all(pub.find_isometry(g, q) is not None for q in x["additional"]), "CONTROL_STORED", "extra leaf not the withheld class")
        tally["control_withheld_recovered"] += 1
    need(withheld_ids == set(CONTROL_IDS), "CONTROL_STORED", "withheld members must cover all three ids")
    seen = set()
    for x in rv[3:]:
        k = f"{x['ids'][0]}_{x['ids'][1]}"
        need(k in by_key and k not in seen and not x["additional"] and x["anchor_id"] == x["ids"][1], "REVERSE_JOIN", k)
        seen.add(k)
        r = by_key[k]
        native = [scaled(g, r["scale"]) for g in r["grams"]]
        grams = [key(w["gram"]) for w in x["witnesses"]]
        need(len(grams) == len(set(grams)) == x["leaves"], "REVERSE_LEAVES", k)
        members = set()
        for w in x["witnesses"]:
            if "gap" in w:
                n, a, b = w["gap"]
                need(a != b and full_count(native[1], n) == a and full_count(w["gram"], n) == b, "GAP_INVALID", f"reverse {k} norm {n}")
                tally["reverse_gaps"] += 1
            else:
                j = r["register_ids"].index(w["register_id"])
                need(abs(pub.det_small(w["map"])) == 1 and pub.congr(native[j], w["map"]) == w["gram"], "MAP_INVALID", f"reverse {k}")
                members.add(w["register_id"])
                tally["reverse_maps"] += 1
        need(members == set(r["register_ids"]), "MEMBER_NOT_RECOVERED", f"reverse {k}")
        tally["reverse_leaves"] += x["leaves"]
    need(seen == set(by_key), "REVERSE_JOIN", "reverse rows unmatched")
    # Same-determinant distinctions: one separating coefficient for every pair of spectra sharing a determinant.
    rep = {r["register_ids"][0]: r for r in rows}
    groups = defaultdict(list)
    for r in rows:
        groups[r["det_primitive"]].append(r["register_ids"][0])
    want = {tuple(sorted(p)) for ids in groups.values() for p in combinations(ids, 2)}
    reach = defaultdict(int)
    for i, j, n, _, _ in distinct:
        reach[i] = max(reach[i], n)
        reach[j] = max(reach[j], n)
    hist = {i: pub.half_histogram(pub.lll_reduce_gram(rep[i]["grams"][0])[0], n) for i, n in reach.items()}
    for i, j, n, a, b in distinct:
        p = tuple(sorted((i, j)))
        need(p in want, "DISTINCT_JOIN", f"{p} not a pair at one determinant or listed twice")
        want.remove(p)
        need(a != b and 2 * hist[i][n] == a and 2 * hist[j][n] == b, "GAP_INVALID", f"distinction {i},{j} norm {n}")
        tally["distinctions"] += 1
    need(not want, "DISTINCT_MISSING", f"{len(want)} same-determinant pairs without a witness")
    # Stored Sturm records: levels and bounds recomputed LIVE; the coefficient digests are STORED (PARI 2.17.3).
    seen = set()
    for s in sturm:
        k = f"{s['ids'][0]}_{s['ids'][1]}"
        need(k in by_key and k not in seen, "STURM_JOIN", k)
        seen.add(k)
        r = by_key[k]
        native = [scaled(g, r["scale"]) for g in r["grams"]]
        need(s["scale"] == r["scale"] and s["levels"] == [pub.level_even(g) for g in native], "STURM_LEVEL", k)
        need(s["raw_sturm"] == pub.sturm_raw(*native)[1], "STURM_BOUND", f"{k} stored bound {s['raw_sturm']}")
        need(s["nonisometric_pairs"] == 1, "STURM_JOIN", k)
        tally["sturm_records"] += 1
    need(seen == set(by_key), "STURM_JOIN", "rows unmatched")
    return dict(tally)


# ------------------------------------------------------------------------------- local certificates (X2, LIVE)

def rank_mod(rows, p=1000003):
    a = [[x % p for x in r] for r in rows]
    rk = 0
    for c in range(len(a[0]) if a else 0):
        piv = next((i for i in range(rk, len(a)) if a[i][c]), None)
        if piv is None:
            continue
        a[rk], a[piv] = a[piv], a[rk]
        inv = pow(a[rk][c], -1, p)
        for i in range(len(a)):
            if i != rk and a[i][c]:
                f = a[i][c] * inv
                a[i] = [(x - f * y) % p for x, y in zip(a[i], a[rk])]
        rk += 1
    return rk


def moment(x):
    return [x[i] * x[j] * (1 if i == j else 2) for i in range(4) for j in range(i, 4)]


def check_local(rows, local, phase):
    byid = {i: g for r in rows for i, g in zip(r["register_ids"], r["grams"])}
    ph = {x["id"]: x for x in phase}
    need(len(phase) == len(ph) and sorted(ph) == EXCEPTIONAL and sorted(x["id"] for x in local) == sorted(byid), "LOCAL_JOIN", "ids")
    ranks = Counter()
    for x in local:
        i, g, u = x["id"], x["gram"], x["basis_map"]
        need(abs(pub.det_small(u)) == 1 and pub.congr(byid[i], u) == g, "LOCAL_MAP", str(i))
        e = ph.get(i)
        norms = set(x["shells"]) | set(e["norms"] if e else [])
        vecs = pub.short_vectors_targets(g, max(norms), norms)
        half = {n: sorted(v for v in vs if next(t for t in v if t) > 0) for n, vs in vecs.items()}
        sums = [[sum(c) for c in zip(*(moment(v) for v in half[n]))] for n in x["shells"]]
        need(sums == x["sums"], "LOCAL_SUMS", str(i))
        rk = rank_mod(sums)
        need(rk == x["rank_witness"] and rk in (7, 10), "LOCAL_RANK", f"{i} rank {rk}")
        need((rk == 7) == (i in ph), "LOCAL_RANK", f"{i} rank {rk}")
        ranks[rk] += 1
        if e:
            t = e["U"]
            need(pub.mat_mul(t, t) == pub.eye(4) and abs(sum(t[a][a] for a in range(4))) == 2 and pub.congr(g, t) == g,
                 "LOCAL_INVOLUTION", str(i))
            diffs = []
            need(len(e["norms"]) == len(e["shells"]) == len(e["rows"]) == 5 and len(set(e["norms"])) == 5,
                 "LOCAL_SHELL", f"{i} requires five distinct complete shells")
            for n, (p, q), row in zip(e["norms"], e["shells"], e["rows"]):
                need(sorted([tuple(p), tuple(q)]) == half[n], "LOCAL_SHELL", f"{i} norm {n}")
                tp = [sum(a * b for a, b in zip(rr, p)) for rr in t]
                need(tp == list(q) or tp == [-b for b in q], "LOCAL_SHELL", f"{i} norm {n} lines not exchanged")
                d = [a - b for a, b in zip(moment(p), moment(q))]
                need(d == row, "LOCAL_ROW", f"{i} norm {n}")
                diffs.append(d)
            need(len(diffs) == 5 and all(rank_mod(list(c)) == 3 for c in combinations(diffs, 3)), "LOCAL_TRIPLES", str(i))
    need(ranks == Counter({10: EXPECT["rank10"], 7: EXPECT["rank7"]}), "LOCAL_RANK", str(dict(ranks)))
    return {"rank10": ranks[10], "rank7": ranks[7], "exceptional_ids": EXCEPTIONAL}


# ----------------------------------------------------------------------------------------------------- controls

def expect_fail(code, fn, *args):
    try:
        fn(*args)
    except Fail as exc:
        need(exc.code == code, "CONTROL", f"expected {code}, got {exc.code}: {exc}")
        return str(exc)
    raise Fail("CONTROL", f"damaged input accepted (expected {code})")


def compare_fresh(live, recorded):
    need(len(live) == len(recorded), "FRESH_MISMATCH", "row count")
    for a, b in zip(live, recorded):
        need(a == b, "FRESH_MISMATCH", f"{a['key']}: live traversal differs from the recorded fresh pass")
    return True


def run_controls(base, stored, live_rows, census75, astra_input, fw, rv, late, distinct, sturm, comps, workers, fresh=None):
    import copy
    out = {}
    duplicate = dict(astra_input, rows=[astra_input["rows"][0], *astra_input["rows"][:-1]])
    out["duplicate_frozen_input"] = expect_fail("INPUT_JOIN", join_stored, base, live_rows, duplicate, fw, rv, late, distinct, sturm)
    repeated = [rv[0], rv[0], rv[2], *rv[3:]]
    out["repeated_withheld_control"] = expect_fail("CONTROL_STORED", join_stored, base, live_rows, astra_input, fw, repeated, late, distinct, sturm)
    phase = load(base, f"{EV}/PHASE.json")
    local = load(base, f"{EV}/LOCAL_RANK.json")
    out["duplicate_phase_member"] = expect_fail("LOCAL_JOIN", check_local, live_rows, local, phase + phase[:1])
    f0 = copy.deepcopy(fw)
    del f0[400]
    out["missing_component_evidence"] = expect_fail("FORWARD_JOIN", join_stored, base, live_rows, astra_input, f0, rv, late, distinct, sturm)
    if fresh is not None:
        rec = copy.deepcopy(fresh)
        x = next(x for x in rec if x["decisions"].get("gap"))
        x["decisions"]["gap"] -= 1
        x["decisions"]["map"] = x["decisions"].get("map", 0) + 1
        out["changed_terminal_decision_fresh"] = expect_fail("FRESH_MISMATCH", compare_fresh, fresh, rec)
    s1 = copy.deepcopy(stored)
    g = s1["rows"][100]["grams"][0]
    g[0][1] += 1
    g[1][0] += 1
    out["damaged_gram"] = expect_fail("TARGET_MISMATCH", check_targets, s1, live_rows, census75)
    s2 = copy.deepcopy(stored)
    del s2["rows"][400]
    out["missing_component"] = expect_fail("TARGET_MISSING", check_targets, s2, live_rows, census75)
    f3 = copy.deepcopy(fw)
    w = next(w for f in f3 for w in f["witnesses"] if "map" in w)
    w["map"] = [[r[1], r[0]] + r[2:] for r in w["map"]]
    out["wrong_isometry"] = expect_fail("MAP_INVALID", join_stored, base, live_rows, astra_input, f3, rv, late, distinct, sturm)
    f4 = copy.deepcopy(fw)
    r4 = next(f for f in f4 if any("gap" in w for w in f["witnesses"]))
    w = next(w for w in r4["witnesses"] if "gap" in w)
    w["gap"] = [w["gap"][0], w["gap"][2], w["gap"][1]]
    out["changed_terminal_decision"] = expect_fail("GAP_INVALID", join_stored, base, live_rows, astra_input, f4, rv, late, distinct, sturm)
    st5 = copy.deepcopy(sturm)
    st5[0]["raw_sturm"] -= 2
    out["truncated_bound_stored"] = expect_fail("STURM_BOUND", join_stored, base, live_rows, astra_input, fw, rv, late, distinct, st5)
    r = live_rows[0]
    item = dict(key=r["key"], grams=r["grams"], scale=r["scale"], bound_override=pub.sturm_raw(*[scaled(g, r["scale"]) for g in r["grams"]])[1] - 2)
    out["truncated_bound_live"] = expect_fail("STURM_BOUND", lower_bound, item)
    out["zero_bound_live"] = expect_fail("STURM_BOUND", lower_bound, dict(item, bound_override=0))
    # The square control at 88,209: every member as anchor, each other member withheld from identification.
    c = next(x for x in comps if x["ids"] == CONTROL_IDS)
    scale = 2 if any(c["grams"][0][i][i] % 2 for i in range(4)) else 1
    items = [dict(key=f"control_{a}_{wh}", grams=c["grams"], scale=scale, anchor=a, identify=[k for k in range(3) if k != wh])
             for a in range(3) for wh in range(3) if wh != a]
    items.append(dict(key="control_all", grams=c["grams"], scale=scale, anchor=0, identify=[0, 1, 2]))
    res = pool_map(fresh_pass, items, workers)
    recovered = []
    for it, x in zip(items, res):
        if it["key"] == "control_all":
            need(not x["unidentified"] and x["identified"] == [0, 1, 2], "CONTROL_THREE", "three classes not all found")
            continue
        wh = next(k for k in range(3) if k not in it["identify"])
        need(x["unidentified"], "CONTROL_WITHHELD", f"{it['key']} did not surface the withheld class")
        need(all(pub.find_isometry(scaled(c["grams"][wh], scale), q) is not None for q in x["unidentified"]),
             "CONTROL_WITHHELD", f"{it['key']} surfaced a different class")
        recovered.append(dict(anchor=CONTROL_IDS[it["anchor"]], withheld=CONTROL_IDS[wh], extra_leaves=len(x["unidentified"])))
    need(len(recovered) == 6, "CONTROL_WITHHELD", "six withheld runs")
    out["withheld_third_88209"] = dict(det_primitive=c["det"], runs=recovered, all_members_identified=True)
    return out


# -------------------------------------------------------------------------------------------------------- main

def main() -> int:
    if not __debug__:
        print("FAIL run with Python assertions enabled (do not use -O)", file=sys.stderr)
        return 1
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--mode", choices=("full", "quick"), default="full")
    ap.add_argument("--workers", type=int, default=max(1, min(4, os.cpu_count() or 1)))
    ap.add_argument("--data-dir", type=Path, default=HERE)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--write-fresh", type=Path)
    ap.add_argument("--skip-controls", action="store_true")
    ap.add_argument("--skip-local", action="store_true")
    args = ap.parse_args()
    base = args.data_dir.resolve()
    t0 = time.perf_counter()
    rep = dict(claim="X1 exact fibre size two for the 855 nonsquare register spectra; X2 local certificates",
               mode=args.mode, workers=args.workers, platform=platform.platform(), python=platform.python_version(),
               console_hwnd=console_hwnd(), checks={})
    C = rep["checks"]
    try:
        import reader
        ok, r1 = reader.verify_dataset(base, control=None)
        need(ok, "PUBLISHED_R1", str(r1.get("errors", [])[:3]))
        C["published_reader_R1"] = dict(status="LIVE", checksums=r1["checksum_status"])
        stored = load(base, "data/register855.json")
        census75 = load(base, "data/census75.json")["rows"]
        n_classes, comps = reconstruct(base)
        live_rows = targets_from_components(comps)
        overlap = check_targets(stored, live_rows, census75)
        dets = Counter(r["det_primitive"] for r in live_rows)
        counts = dict(spectra=len(live_rows), determinants=len(dets), members=2 * len(live_rows), smallest_det=min(dets),
                      largest_det=max(dets), overlap_published_75=len(overlap),
                      new_relative_to_published_75=len(live_rows) - len(overlap), union_with_published_75=len(live_rows) - len(overlap) + 75,
                      doubled_odd=sum(r["scale"] == 2 for r in live_rows))
        for k, v in counts.items():
            need(v == EXPECT[k], "COUNT", f"{k} = {v}, expected {EXPECT[k]}")
        need(stored["counts"] == counts, "COUNT", "stored counts differ")
        C["targets_from_ten_deltas"] = dict(status="LIVE", register_classes=n_classes, components=len(comps), **counts,
                                            overlap_keys=[o["census_key"] for o in overlap])
        ai = load(base, f"{EV}/REGISTER_INPUT.json")
        fw, rv = load(base, f"{EV}/REGISTER_FULL.json"), load(base, f"{EV}/REVERSE_REGISTER.json")
        late, distinct = load(base, f"{EV}/RESIDUAL_GAPS.json"), load(base, f"{EV}/DISTINCT.json")
        sturm = load(base, f"{EV}/STURM_FULL.json")
        tally = join_stored(base, live_rows, ai, fw, rv, late, distinct, sturm)
        for k in ("forward_leaves", "forward_gaps", "forward_maps", "forward_late", "reverse_leaves", "reverse_gaps", "reverse_maps", "distinctions"):
            need(tally.get(k) == EXPECT[k], "COUNT", f"{k} = {tally.get(k)}, expected {EXPECT[k]}")
        C["stored_decisions_joined"] = dict(status="LIVE recount of every STORED decision; leaf lists STORED", **tally)
        sturm_by = {f"{s['ids'][0]}_{s['ids'][1]}": s for s in sturm}
        res = None
        if args.mode == "quick":
            C["upper_bound_traversal"] = dict(status="STORED", note="leaf completeness from the two stored traversals")
            C["lower_bound_sturm"] = dict(status="STORED", note="levels and bounds LIVE; coefficient digests STORED (PARI)",
                                          max_raw_sturm=max(s["raw_sturm"] for s in sturm), max_level=max(max(s["levels"]) for s in sturm))
        else:
            items = [dict(key=r["key"], grams=r["grams"], scale=r["scale"], anchor=0, identify=[0, 1]) for r in live_rows]
            res = pool_map(fresh_pass, items, args.workers)
            dec = Counter()
            for x in res:
                need(not x["unidentified"], "THIRD_CLASS", f"{x['key']}: {x['unidentified'][:1]}")
                need(x["identified"] == [0, 1], "MATE_NOT_RECOVERED", x["key"])
                dec.update(x["decisions"])
            fresh_file = base / EV / "FRESH_R181.json"
            same = None
            if fresh_file.exists():
                same = compare_fresh(res, json.loads(fresh_file.read_bytes())["rows"])
            if args.write_fresh:
                args.write_fresh.write_bytes((json.dumps(dict(engine="verify_fibres.blind_inverse_candidates (public v2026-12-10)",
                                              anchor="member 0 (lower register id), mate withheld from generation",
                                              rows=res), separators=(",", ":")) + "\n").encode())
            C["upper_bound_traversal"] = dict(status="LIVE", engine="public verify_fibres.blind_inverse_candidates", anchor="lower register id",
                                              leaves=sum(x["leaves"] for x in res), decisions=dict(dec), matches_recorded_fresh_pass=same)
            order = sorted(live_rows, key=lambda r: -sturm_by[r["key"]]["half_vectors"])
            lows = pool_map(lower_bound, [dict(key=r["key"], grams=r["grams"], scale=r["scale"]) for r in order], args.workers)
            agree = 0
            for x in lows:
                s = sturm_by[x["key"]]
                need(x["raw_sturm"] == s["raw_sturm"] and x["levels"] == s["levels"], "STURM_BOUND", x["key"])
                need(x["half_coefficients_sha256"] == s["half_coefficients_sha256"] and x["half_vectors"] == s["half_vectors"],
                     "PARI_DIGEST", f"{x['key']} stdlib table differs from the PARI digest")
                agree += 1
            C["lower_bound_sturm"] = dict(status="LIVE", pairs=len(lows), nonisometric=len(lows),
                                          max_raw_sturm=max(x["raw_sturm"] for x in lows), max_level=max(x["level"] for x in lows),
                                          half_vectors_per_form=sum(x["half_vectors"] for x in lows),
                                          pari_digests_equal=agree, cpu_seconds=round(sum(x["seconds"] for x in lows), 1))
            need(C["lower_bound_sturm"]["max_raw_sturm"] == EXPECT["max_raw_sturm"] and C["lower_bound_sturm"]["max_level"] == EXPECT["max_level"],
                 "COUNT", "Sturm extremes")
        if not args.skip_local:
            C["local_certificates_X2"] = dict(status="LIVE", **check_local(live_rows, load(base, f"{EV}/LOCAL_RANK.json"), load(base, f"{EV}/PHASE.json")))
        if not args.skip_controls:
            C["controls"] = dict(status="LIVE", **run_controls(base, stored, live_rows, census75, ai, fw, rv, late, distinct, sturm, comps, args.workers, res))
    except (Fail, ValueError, KeyError, IndexError, TypeError, AssertionError) as exc:
        print(f"FAIL verify_855: {exc}", file=sys.stderr)
        return 1
    rep["seconds"] = round(time.perf_counter() - t0, 2)
    rep["pass"] = True
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_bytes((json.dumps(rep, indent=2) + "\n").encode())
    live = [k for k, v in C.items() if v["status"] == "LIVE"]
    stored_ = [k for k, v in C.items() if v["status"] != "LIVE"]
    print(f"PASS verify_855 mode={args.mode} spectra=855 LIVE={live} STORED_OR_PARTLY_STORED={stored_} seconds={rep['seconds']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
