# Rank-4 Isospectral Lattice Census Dataset & Portable Verifier (R178 Candidate)

Author: `bigjokker`  
Format: Self-contained JSON/CSV dataset + pure Python standard-library verifier (`reader.py`).

## Scope Summary

- **Full registered dataset**: **5,189** positive-definite primitive quaternary lattice classes, **3,310** isospectrality edges, **2,356** spectra, clique sizes **`{2: 1879, 3: 477}`** across the full determinant range, reconstructed from an ordered 10-piece delta chain (`data/register_deltas/01_r161_base.json` .. `10_r174.json`) with canonical `grams_sha256 = af9242fbade35ea59f054de2691a37cf771dfe734e6e9213eba72a809a775de1`.
- **Registered primitive window (`det <= 35,000`; registered, not exhaustive — the exhaustive census is complete through `det 2,000` only)**: **75** registered primitive spectra (`data/census75.json`, `data/census75.csv`), consisting of 68 spectra from the R169 ledger and 7 R174 additions.
- **Exhaustive completeness boundary**: Exhaustive all-lattice census coverage (proving no other isospectral quaternary pair or larger fibre exists anywhere) is established **through determinant 2,000 only** (`R0` at determinant 961 and `R1` at determinant 1,729). Above 2,000, the 75 rows are the registered primitive spectra in the 5,189-class register, and the clique sizes `{2: 1879, 3: 477}` record registered multiplicities rather than global completeness.
- **Per-spectrum fibre multiplicity**: Each of the 68 R169 spectra has per-spectrum fibre multiplicity 2 (R159 and R166 fibre determinations).
- **Two separately identified original rigid triples** (`data/triples.json`): `T886` (determinant `784,996 = 886^2`, archived order `[459, 460, 461]`, register edges `R231, R232, R233`) and `T682` (determinant `465,124 = 682^2`, archived order `[424, 423, 422]`, register edges `R211, R212, R213`), joined to the register by six explicit integral unimodular isometries.
- **Audited 58 inherited rows** (`data/audit58.json`, `data/audit58.csv`, `data/audit58_witnesses.json`): One-to-one keyed audit table for all 58 rows previously inheriting an earlier-round review (43 `FAMILY`, 9 `PAIR-PROOF`, 6 `DERIVED`), replaying every integer map, scale, and source identity in exact integer/rational arithmetic, with honest partial verdicts preserved where standalone certificates are missing (`R41`, `R49`, `D2.R41.14.15`, `D2.R49.13.15`).

## Quickstart (Zero External Dependencies)

Requires Python 3.10+ standard library only (tested with isolated no-site mode `-I -S` on both Windows and Linux):

```bash
# 1. Clean full verification (checksums + 5,189-class register + 75-row window + 6/6 triple isometries + 58/58 audit transfers)
python3 -I -S reader.py

# 2. Harmless unimodular basis-change control (det V = -1 on classes 0, 22, 82, 459; MUST PASS, exit 0)
python3 -I -S reader.py --control basis-change

# 3. Damaged-row control (perturbs R13 class 26 off-diagonal entry; MUST FAIL, exit 1)
python3 -I -S reader.py --control damaged

# 4. Swapped-row control (swaps same-det 32,805 / same-level 405 / even R54 class 108 <-> R55 class 110; MUST FAIL, exit 1)
python3 -I -S reader.py --control swapped
```

## Measured Reference Performance & Controls (Windows 1-core guarded runs)

| Run | Mode | Expected | Measured Exit | Wall (s) | Peak Working Set (MiB) |
|---|---|---|---:|---:|---:|
| Clean dataset pass | `clean` | PASS (0) | `0` | `0.329` | `28.3` |
| Harmless basis change | `basis-change` | PASS (0) | `0` | `0.360` | `27.7` |
| Damaged row (`R13` id 26) | `damaged` | FAIL (1) | `1` | `0.328` | `28.1` |
| Swapped rows (`R54` <-> `R55`) | `swapped` | FAIL (1) | `1` | `0.328` | `28.2` |

See [DATA_DICTIONARY.md](DATA_DICTIONARY.md) for full schema documentation, exact source SHA-256 digests, coverage breakdowns, the complete 58-row keyed audit table, and remaining evidence gaps.
