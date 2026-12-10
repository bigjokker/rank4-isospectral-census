"""Verify the archived scalar census and optionally regenerate specified raw determinants."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys

if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_fibres import congr, det_small, find_isometry, need

def verify_history(base, executable=None, determinants=(), allow_basis_change=False):
    archive = base / "evidence/scalar_2000"
    ledger_bytes = (archive / "ALL.json.gz").read_bytes()
    ledger = json.loads(gzip.decompress(ledger_bytes))
    summary = json.loads((archive / "JOIN.json").read_bytes())
    need(ledger["source"] == hashlib.sha256((archive / "classes.cpp").read_bytes()).hexdigest(),
         "scalar census generator hash")
    need(summary["result_digest"] == hashlib.sha256(ledger_bytes).hexdigest(), "scalar census ledger hash")
    rows = ledger["rows"]
    need([r["d"] for r in rows] == list(range(1, 2001)), "raw determinant coverage")
    gaps, survivors = Counter(), {}
    for r in rows:
        need(len(r["ties"]) == r["comparisons_after_128"], "scalar comparison count")
        for pair in r["ties"]:
            if "first" in pair:
                need(128 < pair["first"] <= 1024 and pair["counts"][0] != pair["counts"][1], "scalar separation")
                gaps[str(pair["first"])] += 1
            else:
                d = r["d"]
                need(pair["common_through"] == 1024 and d not in survivors, "scalar equality record")
                survivors[d] = [pair["a"], pair["b"]]
    for lo in (1, 1001):
        for key, value in summary["intervals"][str(lo)].items():
            need(sum(r[key] for r in rows[lo-1:lo+999]) == value, f"scalar subtotal {lo}, {key}")
    n = sum(r["even"] + r["odd"] for r in rows)
    need(n == summary["all_classes"] == 1345804 and set(survivors) == {961, 1729}, "scalar census outcome")
    need(dict(gaps) == summary["counts_of_first_differences"] and sum(gaps.values()) == 2385, "scalar first differences")
    census = {r["key"]: r for r in json.loads((base / "data/census75.json").read_bytes())["rows"]}
    need([r["d"] for r in summary["pairs"]] == sorted(survivors), "scalar list of pairs")
    for s in summary["pairs"]:
        pair = survivors[s["d"]]
        need(pair == [s["A"], s["B"]], "scalar archived Gram correspondence")
        native = s["native"]
        targets = census[f'R{native["id"]}']["members"]
        need(sorted(native["native_order"]) == ["A", "B"] and len(native["maps"]) == 2,
             "scalar native member order")
        for literal, label, U in zip(pair, native["native_order"], native["maps"]):
            member = targets[["A", "B"].index(label)]
            need(abs(det_small(U)) == 1, "scalar transport determinant")
            g = congr(literal, U)
            need(g == member["gram"] or (allow_basis_change and find_isometry(g, member["gram"]) is not None),
                 "scalar native member transport")
    for d in determinants:
        need(1 <= d <= 2000 and executable is not None, "scalar replay arguments")
        result = json.loads(subprocess.check_output([str(executable.resolve()), str(d)]))
        need(result == rows[d-1], f"regenerated scalar census at {d}")
    return {"raw_determinants": len(rows), "classes": n, "saved_separations_after_128": sum(gaps.values()),
            "surviving_determinants": sorted(survivors), "regenerated_determinants": list(determinants)}

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--executable", type=Path)
    p.add_argument("--all", action="store_true", help="Regenerate all 2,000 determinant rows with the compiled enumerator.")
    p.add_argument("determinants", type=int, nargs="*")
    args = p.parse_args()
    if args.all and args.determinants:
        p.error("choose --all or an explicit determinant list")
    if (args.all or args.determinants) and not args.executable:
        p.error("regeneration requires --executable")
    chosen = range(1, 2001) if args.all else args.determinants
    print(json.dumps(verify_history(Path(__file__).resolve().parent, args.executable, chosen), indent=2))
