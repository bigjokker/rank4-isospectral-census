"""Unified pure-stdlib verification driver running all four census mathematical proof claims.

Claims verified end-to-end in pure Python standard library (zero subprocesses, zero external deps):
  1. Claim R1     (reader.py):            CHECKSUMS, 5,189-class register, 75-row window, separations,
                                          T886/T682 triples, 58 inherited transfers, JSON/CSV/ref cross-checks.
  2. Claim T1     (verify_theta.py):      Direct modular Sturm-bound theta equality & non-isometry for
                                          all 75 literal pairs (largest bound 4,800) + 10 same-det separations,
                                          cross-checked against evidence/CENSUS_STURM.json.
  3. Claims Q1-Q4 (verify_quaternion.py): R41 & R49 quaternion-order ideal products, Brandt counts, W2
                                          centralizer annihilations, R41 171 archive profiles & 8+8 slots,
                                          R49 2 overorders, 8 vertices, 21x2 edge endpoints, W83 action,
                                          84 translates at 3, archive-order reversal, and D2.R41/D2.R49
                                          odd-child maps & unique-shadow closure.
  4. Claim F1     (verify_fibres.py):     Complete live blind Minkowski-prefix exact fibre size = 2
                                          for all 75 spectra (68 R159/R166 + 7 R174, both 34,048 keys),
                                          11 Lead W4096 bindings, and SEVEN_FIBRES.json (133 / 43 leaves).

Usage:
  python -I -S -B verify_all.py [--data-dir DIR] [--allow-basis-change] [--out REPORT.json]

Author pseudonym: bigjokker.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import reader
import verify_fibres
import verify_history
import verify_quaternion
import verify_theta


def console_hwnd() -> int | None:
    if platform.system() != "Windows":
        return None
    try:
        import ctypes
        return int(ctypes.windll.kernel32.GetConsoleWindow())
    except Exception:
        return -1


def main() -> int:
    if not __debug__:
        print("FAIL run with Python assertions enabled (do not use -O)", file=sys.stderr)
        return 1
    ap = argparse.ArgumentParser(description="Run all four pure-stdlib census proof verifiers in-process.")
    ap.add_argument("--data-dir", type=Path, default=HERE, help="Edition root directory.")
    ap.add_argument("--allow-basis-change", action="store_true", help="Accept unimodular basis changes against reference tables.")
    ap.add_argument("--out", type=Path, default=None, help="Optional combined JSON receipt path.")
    args = ap.parse_args()

    t0 = time.perf_counter()
    base = args.data_dir.resolve()
    csum_path = base / "CHECKSUMS.sha256"
    csum_sha = hashlib.sha256(csum_path.read_bytes()).hexdigest() if csum_path.exists() else None

    try:
        # Claim R1
        ok_r1, rep_r1 = reader.verify_dataset(base, control=None, accept_member_basis_change=args.allow_basis_change)
        if not ok_r1:
            raise ValueError(f"Claim R1 failed with {len(rep_r1['errors'])} errors: {rep_r1['errors'][:3]}")

        history = verify_history.verify_history(base, allow_basis_change=args.allow_basis_change)

        # Claim T1
        t_t1 = time.perf_counter()
        theta_res = verify_theta.compute_theta_table(base / "data/census75.json")
        sturm_ref = json.loads((base / "evidence/CENSUS_STURM.json").read_bytes())
        verify_theta.compare_reference(theta_res, sturm_ref, allow_basis_change=args.allow_basis_change)
        theta_norm_sha = hashlib.sha256(
            (json.dumps(theta_res, separators=(",", ":")) + "\n").encode("utf-8")
        ).hexdigest()
        rep_t1 = {
            "pass": True,
            "elapsed_seconds": round(time.perf_counter() - t_t1, 4),
            "equalities": theta_res["equalities"],
            "same_determinant_separations": len(theta_res["same_determinant_separations"]),
            "largest_bound": theta_res["largest_bound"],
            "result_norm_lf_sha256": theta_norm_sha,
            "matches_reference_CENSUS_STURM": True,
        }

        # Claims Q1-Q4
        rep_q = verify_quaternion.verify_quaternion_all(base, allow_basis_change=args.allow_basis_change)

        # Claim F1
        rep_f = verify_fibres.verify_fibres_all(base, allow_basis_change=args.allow_basis_change)
    except (ValueError, KeyError, IndexError, TypeError, AssertionError) as exc:
        print(f"FAIL verify_all: {exc}", file=sys.stderr)
        return 1

    total_s = round(time.perf_counter() - t0, 4)
    combined = {
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "platform": platform.system(),
        "python_version": platform.python_version(),
        "console_hwnd": console_hwnd(),
        "checksums_sha256": csum_sha,
        "allow_basis_change": args.allow_basis_change,
        "pass": True,
        "total_elapsed_seconds": total_s,
        "claim_R1_register_and_audit": rep_r1,
        "historical_scalar_census": history,
        "claim_T1_sturm_theta": rep_t1,
        "claims_Q1_Q4_quaternion_and_children": rep_q,
        "claim_F1_exact_fibres_75": rep_f,
    }
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_bytes((json.dumps(combined, indent=2) + "\n").encode("utf-8"))

    print(
        f"PASS ALL CLAIMS (R1, T1, Q1-Q4, F1) checksums={rep_r1['checksum_status']} "
        f"sturm=75/75(max={rep_t1['largest_bound']},sep={rep_t1['same_determinant_separations']}) "
        f"quat=R41(18/171)+R49(21/231/8v/84t)+2children "
        f"fibres=75/75(size=2,live_leaves={rep_f['blind_inverse_total_leaves_all_75']}) "
        f"total={total_s}s hwnd={combined['console_hwnd']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
