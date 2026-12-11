# Data Dictionary — Rank-4 Isospectral Lattice Census Edition (R179 Current)

- **Author**: `bigjokker`
- **Edition schema UTC**: `2026-12-10T21:55:56Z`
- **Derived from local census commit**: `4495202f58cee6b66babcd17b72a40e31dbaf3d5` (historical R178 intake preserved dated in `README_INTAKE_R178.md` and `r178_import_*` columns)
- **Canonical register Gram digest (`grams_sha256`)**: `af9242fbade35ea59f054de2691a37cf771dfe734e6e9213eba72a809a775de1`
- **Portable pure-stdlib verifiers**: `verify_all.py`, `reader.py`, `verify_theta.py`, `verify_quaternion.py`, `verify_fibres.py` (Python 3.10+ standard library only; zero external dependencies; tested under `python -I -S -B` on Windows and Linux)

## 1. Scope, Fibre Multiplicity, and Completeness Boundary

1. **Full registered catalogue**: **5,189** positive-definite primitive integral quaternary lattice classes (`0..5188`), **3,310** pairwise isospectrality edges, **2,356** connected components (spectra), every component a complete clique with registered size distribution **`{2: 1879, 3: 477}`** across the full determinant range, reconstructed deterministically from the 10-piece delta chain (`data/register_deltas/01_r161_base.json` .. `10_r174.json`).
2. **75-row registered primitive window (`det <= 35,000`; registered, not exhaustive — the exhaustive all-lattice census is complete through determinant 2,000 only)**: Every registered component of primitive determinant `<= 35,000` is a 2-element clique; there are **75** such distinct primitive spectra (`68` from the R169 ledger plus `7` R174 additions, preserving both determinant-`34,048` spectra `N174.34048.4973_4974` [IDs `4973, 4974`] and `N174.34048.4975_4976` [IDs `4975, 4976`]).
3. **Exhaustive all-lattice completeness boundary (J5)**: Exhaustive determinant-by-determinant all-lattice completeness — certifying that no other non-isometric primitive quaternary isospectral pair or larger fibre exists anywhere at that determinant — is established **through determinant 2,000 only** (`R0` at determinant 961 and `R1` at determinant 1,729). Global completeness beyond determinant 2,000 remains open.
4. **Exact per-spectrum fibre size = 2 for ALL 75 named spectra (separate from pairwise theta equality)**:
   - **Pairwise theta equality & non-isometry (`Claim T1`, `verify_theta.py` / `evidence/CENSUS_STURM.json`)**: certifies that each of the 75 literal pairs has identical theta series to all degrees via the exact inclusive weight-2 `Gamma_0(N)` Sturm bound (largest bound `4,800`), is pairwise non-isometric, and separates all 10 equal-determinant pairs of spectra (proving fibre size `>= 2`).
   - **Complete ordinary integral isometry fibre size `= 2` (`Claim F1`, `verify_fibres.py` / `evidence/FIBRE_EVIDENCE_75.json` + `evidence/SEVEN_FIBRES.json`)**: certifies from a single input Gram alone (with its mate withheld) that NO third integral isometry class shares that theta series for **all 75/75 spectra** (`68` R159/R166 cohort + `7` R174 cohort). Live pure-stdlib blind Minkowski-prefix enumeration replays all **965** terminal leaves and **11180** depth-3 prefix nodes across the 75 spectra. For the 7 R174 additions, `evidence/SEVEN_FIBRES.json` binds both independent R174 traversals (**133** Astra native-inverse leaves and **43** Lead W4096 traversal candidates from `FIBRES174_LEAD_W4096.json`) to the literal census members; `evidence/FIBRE_EVIDENCE_75.json` additionally embeds all **11** Lead W4096 ledger bindings covering census75 rows (`7` R174 additions plus `R19`, `R35`, `R54`, `R55`).
   - Across the larger 5,189-class register beyond the 75-row window, clique sizes `{2: 1879, 3: 477}` record registered multiplicities rather than global multiplicities.
5. **Closure of the four historically `PARTIAL` mechanism rows (`Claims Q1–Q4`, `verify_quaternion.py`)**: All four rows marked `PARTIAL` at the dated R178 import (`R41`, `R49`, `D2.R41.14.15`, `D2.R49.13.15`) are now **`VERIFIED`** in pure Python standard library from native quaternion-order ideal certificates (`evidence/ORDERS.json`, `evidence/IDEAL_R41.json`, `evidence/IDEAL_R49.json`, `evidence/QUATERNION_JOINS.json`, `evidence/QUATERNION_ARCHIVE_REFS.json`) and explicit odd-child unique-shadow maps (`data/audit58_witnesses.json`).
6. **Two separately identified original rigid triples (`data/triples.json`, J4 closed)**: `T886` (`det = 784,996 = 886^2`, archived order `[459, 460, 461]`, edges `R231, R232, R233`) and `T682` (`det = 465,124 = 682^2`, archived order `[424, 423, 422]`, edges `R211, R212, R213`), witnessed by six explicit unimodular isometries.

## 2. Directory Layout and Verifier-to-Claim Mapping

| Path | Mathematical Claim / Role |
|---|---|
| `verify_all.py` | Runs all four standalone verifiers (`R1`, `T1`, `Q1–Q4`, `F1`) in-process in pure Python stdlib (`python -I -S -B verify_all.py`). |
| `reader.py` | **Claim R1**: `CHECKSUMS.sha256` completeness, 5,189-class register reconstruction, 75-row window, `32,805`/`23,716` separations, `T886`/`T682` triples, 58 inherited witness transfers (including exact `DERIVED` child maps), JSON/CSV/reference cross-checks, and built-in controls. |
| `verify_theta.py` | **Claim T1**: Exact weight-2 Sturm-bound theta equality & non-isometry for all 75 literal pairs (largest bound `4,800`) and all 10 equal-determinant pairwise separations; matches reference `evidence/CENSUS_STURM.json`. |
| `verify_quaternion.py` | **Claims Q1–Q4**: Rebuilds all `171` (`R41`) and `231` (`R49`) ideal-basis connecting forms, Brandt counts, weights, `W_2`/`W_7`/`W_11`/`W_83` involutions, all-slot centralizer annihilations, R41 `171` archived profiles & `8+8` slots, R49 `2` overorders, `8` vertices, `21x2` oriented edge endpoints, `W_83` edge+vertex action, `84` translates at `3`, reversed archive order, and `D2.R41.14.15`/`D2.R49.13.15` odd-child maps & unique-shadow reconstructions. |
| `verify_fibres.py` | **Claim F1**: Live single-member blind Minkowski-prefix exact fibre size `= 2` verification for all 75 spectra (`965` leaves, `11,180` depth-3 nodes), `11` Lead W4096 ledger bindings, and `evidence/SEVEN_FIBRES.json` (`133` Astra / `43` Lead W4096). |
| `README.md` | Concise user guide, quickstart commands, dependencies, measured runtimes, and regeneration notes. |
| `README_INTAKE_R178.md` | Dated historical R178 intake record (preserved unchanged). |
| `DATA_DICTIONARY.md` | This consolidated current dataset dictionary and keyed 75-row / 58-row audit reference. |
| `CHECKSUMS.sha256` | Raw-byte SHA-256 manifest of every file in this edition. |
| `data/census75.json`, `data/census75.csv` | Consolidated current 75-row table (`det <= 35,000`; exhaustive `<= 2,000` only) with current R179 verdicts, dated R178 import verdicts, exact fibre size `2`, cohort provenance (`68+7`), Sturm bounds, and durable evidence paths. |
| `data/audit58.json`, `data/audit58.csv`, `data/audit58_witnesses.json` | Keyed 58-row inherited audit table (current R179 verdicts + dated R178 import verdicts) and exact integer transfer / even-sublattice (`B_even`, `U_to_parent`) witnesses. |
| `data/register_deltas/01_r161_base.json` .. `10_r174.json` | Ordered 10-piece delta chain reconstructing all 5,189 class Grams (`0..5188`) and 3,310 edges. |
| `data/triples.json`, `data/separations.json`, `data/source_manifest.json` | Original triples (`T886`, `T682`), critical separations (`32,805` trio; `R41` vs hist-`23,716`), and raw-byte upstream source SHA-256 manifest. |
| `evidence/CENSUS_STURM.json` | Deterministic reference coefficient table for all 75 pairs through their inclusive weight-2 Sturm bounds (`largest_bound = 4,800`) and all 10 equal-determinant first separating raw norms. |
| `evidence/FIBRE_EVIDENCE_75.json` | Durable public-facing exact fibre-size-2 certificate for all 75 spectra (`68` R159/R166 + `7` R174, full blind-inverse trees & leaf witnesses, `11` Lead W4096 bindings). |
| `evidence/SEVEN_FIBRES.json` | Seven-row R174 traversal reconciliation binding Astra's fresh/archived traversals (`133` leaves) and the Lead W4096 traversal (`43` candidates) to the literal census members. |
| `evidence/ORDERS.json`, `IDEAL_R41.json`, `IDEAL_R49.json`, `QUATERNION_JOINS.json`, `QUATERNION_ARCHIVE_REFS.json`, `BRANDT_PAIRS.json` | Native quaternion multiplication tables, ideal bases, operators, annihilating polynomials, archive relabellings, archived reference tables (`data-7-22`, `OUT_PAIRDIAG_83`, `OUT_FPC_83`), and blind functional-collision inventory. |

### Conventions
- Every stored lattice Gram matrix `G` is a symmetric `4 x 4` positive-definite primitive (`gcd` of entries `= 1`) integer matrix with raw squared norm `Q(x) = x^T G x`.
- `parity`: `even` if all diagonal entries `G[i][i]` are even; `odd` otherwise. `even_scale = 1` if even, `2` if odd.
- `level_even_form`: least positive integer `N` with `N * (even_scale * G)^{-1}` integral and even on the diagonal. Weight-2 Sturm bound: `floor(N * prod_{p|N}(1 + 1/p) / 6)`.
- Unimodular integral equivalence `U in GL_4(Z)` (`|det U| = 1`) acts by `U^T G_src U = G_tgt`.

## 3. Current R179 Status vs Dated R178 Import Status

### Full 75-Row Registered Primitive Window (`det <= 35,000`; exhaustive all-lattice completeness through `det 2,000` only)

| Dimension | Category | Current R179 Count | Dated R178 Import Count (2026-12-10) |
|---|---|---:|---:|
| Proof type | `FAMILY` | 49 | 49 |
| Proof type | `PAIR-PROOF` | 17 | 17 |
| Proof type | `DERIVED` | 9 | 9 |
| Exact fibre cohort (`size = 2`) | `R159_R166_68` | 68 | 68 |
| Exact fibre cohort (`size = 2`) | `R174_7` | 7 | 7 (R174, reconciled R179) |
| Mechanism verdict | **`VERIFIED`** | **72** | 68 |
| Mechanism verdict | **`VERIFIED_WITH_NOTE`** | **3** | 3 |
| Mechanism verdict | **`PARTIAL`** | **0** | 4 |

### 58 Inherited Rows Breakdown

| Dimension | Category | Current R179 Count | Dated R178 Import Count (2026-12-10) |
|---|---|---:|---:|
| Proof type | `FAMILY` | 43 | 43 |
| Proof type | `PAIR-PROOF` | 9 | 9 |
| Proof type | `DERIVED` | 6 | 6 |
| Audit verdict | **`VERIFIED`** | **55** | 51 |
| Audit verdict | **`VERIFIED_WITH_NOTE`** | **3** | 3 |
| Audit verdict | **`PARTIAL`** | **0** | 4 |

## 4. Producer-Dependent Counts, Regeneration, and Specific Notes (`R16`, `R23`, `R34`)

### What Needs No Producer vs What Still Uses a Producer (and How to Regenerate)
- **Independently verified from scratch in pure Python stdlib (no Sage/SymPy/PARI/producer required for soundness)**:
  - All 5,189 register classes, 3,310 edges, 2,356 spectra, 75-row window, separations, `T886`/`T682` triples, and all 58 inherited witness transfers (`reader.py`).
  - All 75 direct weight-2 modular Sturm-bound theta equalities, non-isometries, and 10 equal-determinant separations (`verify_theta.py`).
  - All `R41` (`18` ideals, `171` connecting forms, `171` archive profiles, `W_2`/`W_7`/`W_11`, `8+8` slots, `64x4` centralizer annihilations) and `R49` (`21` ideals, `231` connecting forms, `2` maximal overorders, `8` vertices, `21x2` oriented edge endpoints, `W_2` reversal, `W_83` edge+vertex action, `84` translates at `3`, reversed archive order, `16x3` centralizer annihilations) identities, plus both odd-child unique-shadow closures (`verify_quaternion.py`).
  - All 75 complete blind Minkowski-prefix exact fibre size `= 2` proofs from single withheld-mate inputs (`verify_fibres.py`, `965` leaves, `11,180` depth-3 nodes) and both R174 traversal bindings (`SEVEN_FIBRES.json`).
- **Counts that depend on a producer / traversal choice (and how to regenerate them)**:
  1. *Initial left multiplier order & BFS ideal discovery* (`ORDERS.json`, `IDEAL_R41.json`, `IDEAL_R49.json`): discovered via `orders179.py` (native Python + SymPy) and `ideals179.py` (Sage), and archive relabellings found via `join_ideals179.py` (Sage + NetworkX). Soundness of the all-degree proof does **not** depend on the discovery code because `verify_quaternion.py` checks every order axiom, left-ideal closure, row sum `p + 1`, ideal transport, native congruence, and divided-difference annihilation directly.
  2. *Operator-only blind functional-class inventory counts* (`evidence/BRANDT_PAIRS.json`: `96 -> 72` functional classes and `31 -> 34` moment groups on `R41`; `144 -> 78` functional classes and `63 -> 78` moment groups on `R49`): produced by `brandt_pairs.py` (Sage); `verify_quaternion.py` cross-checks that the unique `+W2` non-isometric functional collision matches the native slots.
  3. *Traversal-dependent candidate leaf counts*: `SEVEN_FIBRES.json` records `133` Astra leaves and `43` Lead W4096 candidates (`FIBRES174_LEAD_W4096.json`, regenerated via the R174 W4096 traversal); our pure-stdlib LLL-reduced blind inverse records `965` leaves across all 75 spectra. Terminal leaf counts depend on basis reduction and window schedule, whereas the exact fibre size `2` is invariant and live-verified for all 75 spectra.
  4. *Global all-lattice completeness through determinant `2,000`*: established by earlier exhaustive determinant-by-determinant sweeps; open above `2,000`.

### Specific Provenance Notes Retained (`VERIFIED_WITH_NOTE`: `R16`, `R23`, `R34`)
- **`R16`** (IDs `32, 33`, det `6,889 = 83^2`, odd, level `332`, `FAMILY`): Direct modular Sturm-bound theta equality (bound `84`), non-isometry, exact fibre size `2`, and R148 `CS90p` transport (`st = [35, -9]`, scale `1/15`) + `PENCIL_EXCHANGE.json` are all verified in pure stdlib. Retains the specific family-proof note that the all-degree `CS90p` pencil placement relies on Astra-accepted Theorems A & B of `MOVES-METHOD-CRITERION.md` applied to common hull `O_E` in `claude/HULLS-VS-PRINTED-20261024.md` (header `Unreviewed`); unlike the other five `CS90p` rows (`R2, R7, R30, R44, R47`), its `CS90` even sublattice `CS90([16, -1])` has `r = 3` odd marks, so the R158 unique-shadow bypass does not apply.
- **`R23`** (IDs `46, 47`, det `11,449 = 107^2`, odd, level `428`, `FAMILY`): Direct modular Sturm-bound theta equality (bound `108`), non-isometry, exact fibre size `2`, and R148 `CS90p` transport (`st = [25, -3]`, scale `1/15`) + `PENCIL_EXCHANGE.json` are all verified in pure stdlib. Retains the identical specific family-proof note as `R16` (`claude/HULLS-VS-PRINTED-20261024.md` header `Unreviewed`; even sublattice `CS90([32, -3])` has `r = 3` odd marks).
- **`R34`** (IDs `68, 69`, det `17,161 = 131^2`, odd, level `524`, `PAIR-PROOF`): Direct modular Sturm-bound theta equality (bound `132`), non-isometry, exact fibre size `2`, and `CERT131.json` (`T_3` reconstruction from 561 daughter Grams, order-3 deck rotation, 22 equal moments, scaled-source `1/2` unimodular transfer, targets corroborated by Fable's `genus_131.json`) all replay in pure stdlib. Retains the specific provenance note that daughter ideal-basis generation at `p = 131` (`cert131.py`) is single-lineage Astra Sage applying the R124-reviewed mechanism; an optional R179 raw multiplier-order shortcut (`evidence/ORDERS.json` entry `R34`, reduced disc `524`) reached a different order that did not realize both members among its connecting forms, so the R124/R125 daughter-order proof remains the active mechanism.

### `R24` Attribution Record (J6 Resolved, Preserved Verbatim in Substance)
> Opus discovered the level-108 pair (`R24`, det `11,664`, IDs `48, 49`) in Round 118 and proved its theta equality by the weight-two Sturm bound 36. Claude, the Round 118 lead, gave the structural eta dissection and proved its weight-two identity at level 432 through the Sturm bound 144. The weight-one identity in those Round 118 source files was checked numerically. In Round 169, Lattice Astra supplied the level-144, character `chi_-4`, Sturm-24 certificate for the weight-one step and the native plane-to-member binding (`plane 59 -> ID 49`, `plane 62 -> ID 48`). Regular L-Fable independently reconstructed both, completing the referee check, and proposed the separate degree-two Brandt operator credited in the Round 170 decision. The proof of equality dates to Round 118; the later certificate completes one step of the structural explanation.

## 5. Critical Separations, Equal-Determinant Pairs, and Original Triples

- **10 Equal-Determinant Pairs of Spectra Separated in `evidence/CENSUS_STURM.json`** (across 8 shared determinants `6241, 6889, 18225, 22801, 24649, 27556, 32805 [trio], 34048`):

| Spectrum A | Spectrum B | First Separating Raw Norm | `r_A` | `r_B` |
|---|---|---:|---:|---:|
| `R14` | `ODD.R44.1.1` | 4 | 2 | 0 |
| `R16` | `D2.R49.13.15` | 7 | 2 | 0 |
| `R37` | `ODD.R93.1.1` | 8 | 2 | 0 |
| `R40` | `ODD.R107.1.1` | 6 | 2 | 0 |
| `R42` | `R43` | 16 | 0 | 2 |
| `R48` | `R49` | 8 | 0 | 2 |
| `R54` | `R55` | 6 | 0 | 2 |
| `R54` | `N174.32805.5165_5166` | 9 | 0 | 2 |
| `R55` | `N174.32805.5165_5166` | 6 | 2 | 0 |
| `N174.34048.4973_4974` | `N174.34048.4975_4976` | 14 | 0 | 2 |

- **`R41` (det `23,716`, IDs `82, 83`, even, level `154`) vs Historical Marked Parent at `23,716`**: `R41` is non-isometric; the historical `det = 23,716` parent differs at raw norm `4` (`2` vs `0`), and the historical derived pair is pairwise isometric (`U` in `data/separations.json`, `det U = +1`).
- **Original Rigid Triples (`data/triples.json`)**: `T886` (`det = 784,996 = 886^2`) -> archived order `[459, 460, 461]` (edges `R231, R232, R233`); `T682` (`det = 465,124 = 682^2`) -> archived order `[424, 423, 422]` (edges `R211, R212, R213`); all 6 unimodular isometries verified live.

## 6. Measured Runtime and Controls

One core, Python standard library, measured on 10 December 2026 on a clean offline copy of this tree. Windows runs used a
job object with a memory cap; the Linux run used Ubuntu 24.04 `python3 -I -S -B` under a 1,000 MB guard.

| Run | Expected | Exit | Wall (s) | Peak memory (MiB) |
|---|---|---:|---:|---:|
| `verify_all.py` (Windows) | PASS | 0 | 5.39 | 28.4 |
| `verify_all.py` (Linux) | PASS | 0 | 4.5 | 31 |
| `reader.py --control damaged` | FAIL | 1 | 0.39 | 29.9 |
| `reader.py --control swapped` | FAIL | 1 | 0.38 | 29.9 |
| `reader.py --control basis-change` | PASS | 0 | 0.38 | 29.4 |

The Windows and Linux `verify_all.py` reports agree in every field except timing and platform.

### Mutated copies (checksums recomputed, so the checksum check is not what catches them)

| Mutation | Expected | Observed | First reported reason |
|---|---|---|---|
| one rejected leaf deleted from a fibre certificate (leaf count adjusted) | FAIL | FAIL | R0 blind inverse leaf count mismatch: live=8 cert=7 |
| one depth-3 search node removed from a fibre certificate | FAIL | FAIL | R0 blind inverse proof-branch nodes mismatch: live={'0': 1, '1': 1, '2': 4, '3': 165} cert={'0': 1, '1': 1, '2': 4, '3': 164} |
| the two determinant-34,048 spectra interchanged (JSON and CSV) | FAIL | FAIL | Claim R1 failed with 4 errors: ['Window row N174.34048.4973_4974 metadata disagrees with evidence/CENSUS_STURM.json', 'Window row N174.34048.4973_4974 theta dif |
| two labels of the R41 archive permutation exchanged | FAIL | FAIL | R41 archive profile mismatch native (0,0) -> archive (3,3) |
| two entries of the R41 involution W2 exchanged | FAIL | FAIL | R41 W2 not matching involution |
| one R49 unit weight changed from 4 to 2 | FAIL | FAIL | R49 weighted symmetry failed on 3 |
| a unimodular but wrong child map for D2.R41.14.15 | FAIL | FAIL | Claim R1 failed with 1 errors: ['D2.R41.14.15:child_map(1301->82): transfer U^T G_model U != G_target (and no unimodular isometry)'] |
| all 150 members in another integral basis (`--allow-basis-change`) | PASS | PASS | all claims pass |

## 7. Consolidated Current 75-Row Table (with Dated R178 Import Statuses)

Machine-readable versions: `data/census75.json` and `data/census75.csv` (and 58-row audit table in `data/audit58.json` / `data/audit58.csv`).

| # | Key | IDs | Det | Parity | Level | Sturm | Kind | Fibre Cohort (`size=2`) | R178 Import (2026-12-10) | Current R179 Verdict | Primary Portable Evidence Paths |
|---:|---|---|---:|---|---:|---:|---|---|---|---|---|
| 1 | `R0` | `0,1` | 961 | `odd` | 124 | 32 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 2 | `R1` | `2,3` | 1729 | `even` | 1729 | 373 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 3 | `R2` | `4,5` | 2809 | `odd` | 212 | 54 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 4 | `R3` | `6,7` | 2821 | `odd` | 11284 | 3584 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 5 | `R4` | `8,9` | 3325 | `odd` | 13300 | 4800 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 6 | `R5` | `10,11` | 3481 | `odd` | 236 | 60 | `PAIR-PROOF` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 7 | `R6` | `12,13` | 3721 | `even` | 61 | 10 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 8 | `R7` | `14,15` | 3844 | `even` | 62 | 16 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 9 | `R8` | `16,17` | 3913 | `even` | 3913 | 821 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 10 | `R9` | `18,19` | 4480 | `odd` | 4480 | 1536 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 11 | `R10` | `20,21` | 4921 | `even` | 4921 | 1013 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 12 | `R11` | `22,23` | 5329 | `even` | 73 | 12 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 13 | `R12` | `24,25` | 5425 | `even` | 5425 | 1280 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 14 | `R13` | `26,27` | 5776 | `even` | 76 | 20 | `PAIR-PROOF` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 15 | `R14` | `28,29` | 6241 | `even` | 79 | 13 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 16 | `R15` | `30,31` | 6561 | `odd` | 324 | 108 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 17 | `R16` | `32,33` | 6889 | `odd` | 332 | 84 | `FAMILY` | `R159_R166_68` | `VERIFIED_WITH_NOTE` | **`VERIFIED_WITH_NOTE`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 18 | `R17` | `34,35` | 8281 | `even` | 91 | 18 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 19 | `R18` | `36,37` | 9409 | `even` | 97 | 16 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 20 | `R19` | `38,39` | 9477 | `even` | 351 | 84 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 21 | `R20` | `40,41` | 9801 | `even` | 99 | 24 | `PAIR-PROOF` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 22 | `R21` | `42,43` | 10609 | `even` | 103 | 17 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 23 | `R22` | `44,45` | 11236 | `even` | 106 | 27 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 24 | `R23` | `46,47` | 11449 | `odd` | 428 | 108 | `FAMILY` | `R159_R166_68` | `VERIFIED_WITH_NOTE` | **`VERIFIED_WITH_NOTE`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 25 | `R24` | `48,49` | 11664 | `even` | 108 | 36 | `PAIR-PROOF` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 26 | `R25` | `50,51` | 11881 | `even` | 109 | 18 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 27 | `R26` | `52,53` | 12321 | `even` | 333 | 76 | `PAIR-PROOF` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 28 | `R27` | `54,55` | 12544 | `even` | 112 | 32 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 29 | `R28` | `56,57` | 12769 | `even` | 113 | 19 | `PAIR-PROOF` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 30 | `R29` | `58,59` | 13225 | `even` | 115 | 24 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 31 | `R30` | `60,61` | 13689 | `odd` | 468 | 168 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 32 | `R31` | `62,63` | 13924 | `even` | 118 | 30 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 33 | `R32` | `64,65` | 16129 | `even` | 127 | 21 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 34 | `R33` | `66,67` | 16641 | `even` | 387 | 88 | `PAIR-PROOF` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 35 | `R34` | `68,69` | 17161 | `odd` | 524 | 132 | `PAIR-PROOF` | `R159_R166_68` | `VERIFIED_WITH_NOTE` | **`VERIFIED_WITH_NOTE`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 36 | `R35` | `70,71` | 17405 | `even` | 295 | 60 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 37 | `R36` | `72,73` | 17689 | `even` | 133 | 26 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 38 | `R37` | `74,75` | 18225 | `even` | 135 | 36 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 39 | `R38` | `76,77` | 19321 | `even` | 139 | 23 | `PAIR-PROOF` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 40 | `R39` | `78,79` | 21025 | `even` | 145 | 30 | `PAIR-PROOF` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 41 | `R40` | `80,81` | 22801 | `even` | 151 | 25 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 42 | `R41` | `82,83` | 23716 | `even` | 154 | 48 | `PAIR-PROOF` | `R159_R166_68` | `PARTIAL` | **`VERIFIED`** | `evidence/ORDERS.json; evidence/IDEAL_R41.json; evidence/QUATERNION_JOINS.json; evidence/QUATERNION_ARCHIVE_REFS.json; evidence/BRANDT_PAIRS.json; data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 43 | `R42` | `84,85` | 24649 | `even` | 157 | 26 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 44 | `R43` | `86,87` | 24649 | `even` | 157 | 26 | `PAIR-PROOF` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 45 | `R44` | `88,89` | 24964 | `even` | 158 | 40 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 46 | `R45` | `90,91` | 25137 | `even` | 1197 | 320 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 47 | `R46` | `92,93` | 25600 | `even` | 160 | 48 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 48 | `R47` | `94,95` | 26244 | `even` | 162 | 54 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 49 | `R48` | `96,97` | 27556 | `even` | 166 | 42 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 50 | `R49` | `98,99` | 27556 | `even` | 166 | 42 | `PAIR-PROOF` | `R159_R166_68` | `PARTIAL` | **`VERIFIED`** | `evidence/ORDERS.json; evidence/IDEAL_R49.json; evidence/QUATERNION_JOINS.json; evidence/QUATERNION_ARCHIVE_REFS.json; evidence/BRANDT_PAIRS.json; data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 51 | `R50` | `100,101` | 29584 | `even` | 172 | 44 | `PAIR-PROOF` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 52 | `R51` | `102,103` | 30625 | `even` | 175 | 40 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 53 | `R52` | `104,105` | 31684 | `even` | 178 | 45 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 54 | `R53` | `106,107` | 32761 | `even` | 181 | 30 | `PAIR-PROOF` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 55 | `R54` | `108,109` | 32805 | `even` | 405 | 108 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 56 | `R55` | `110,111` | 32805 | `even` | 405 | 108 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 57 | `R56` | `112,113` | 34969 | `even` | 187 | 36 | `PAIR-PROOF` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 58 | `K7.637` | `923,924` | 31213 | `odd` | 2548 | 784 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 59 | `D2.R41.14.15` | `1301,1302` | 5929 | `odd` | 308 | 96 | `DERIVED` | `R159_R166_68` | `PARTIAL` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/ORDERS.json; evidence/IDEAL_R41.json; evidence/QUATERNION_JOINS.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 60 | `ODD.R44.1.1` | `1303,1304` | 6241 | `odd` | 316 | 80 | `DERIVED` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 61 | `D2.R49.13.15` | `1305,1306` | 6889 | `odd` | 332 | 84 | `DERIVED` | `R159_R166_68` | `PARTIAL` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/ORDERS.json; evidence/IDEAL_R49.json; evidence/QUATERNION_JOINS.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 62 | `D2.R78.8.10` | `1307,1308` | 14161 | `odd` | 476 | 144 | `DERIVED` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 63 | `ODD.R93.1.1` | `1309,1310` | 18225 | `odd` | 540 | 216 | `DERIVED` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 64 | `ODD.R107.1.1` | `1311,1312` | 22801 | `odd` | 604 | 152 | `DERIVED` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 65 | `D2.R112.8.10` | `1313,1314` | 25921 | `odd` | 644 | 192 | `DERIVED` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 66 | `ODD.R120.1.1` | `1315,1316` | 29929 | `odd` | 692 | 174 | `DERIVED` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 67 | `ODD.B3.98.1.1.1` | `1415,1416` | 21609 | `odd` | 588 | 224 | `DERIVED` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 68 | `CS166.0` | `3594,3595` | 24057 | `even` | 891 | 216 | `FAMILY` | `R159_R166_68` | `VERIFIED` | **`VERIFIED`** | `data/audit58_witnesses.json; evidence/FIBRE_EVIDENCE_75.json; evidence/CENSUS_STURM.json` |
| 69 | `N174.24037.4927_4928` | `4927,4928` | 24037 | `even` | 559 | 102 | `FAMILY` | `R174_7` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/SEVEN_FIBRES.json; evidence/CENSUS_STURM.json` |
| 70 | `N174.25205.4929_4930` | `4929,4930` | 25205 | `even` | 355 | 72 | `FAMILY` | `R174_7` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/SEVEN_FIBRES.json; evidence/CENSUS_STURM.json` |
| 71 | `N174.31185.4971_4972` | `4971,4972` | 31185 | `even` | 3465 | 1152 | `FAMILY` | `R174_7` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/SEVEN_FIBRES.json; evidence/CENSUS_STURM.json` |
| 72 | `N174.32805.5165_5166` | `5165,5166` | 32805 | `odd` | 1620 | 648 | `FAMILY` | `R174_7` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/SEVEN_FIBRES.json; evidence/CENSUS_STURM.json` |
| 73 | `N174.34048.4973_4974` | `4973,4974` | 34048 | `even` | 2128 | 640 | `FAMILY` | `R174_7` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/SEVEN_FIBRES.json; evidence/CENSUS_STURM.json` |
| 74 | `N174.34048.4975_4976` | `4975,4976` | 34048 | `even` | 2128 | 640 | `FAMILY` | `R174_7` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/SEVEN_FIBRES.json; evidence/CENSUS_STURM.json` |
| 75 | `N174.33813.4931_4932` | `4931,4932` | 33813 | `even` | 663 | 168 | `PAIR-PROOF` | `R174_7` | `VERIFIED` | **`VERIFIED`** | `evidence/CENSUS_STURM.json; evidence/FIBRE_EVIDENCE_75.json; evidence/SEVEN_FIBRES.json; evidence/CENSUS_STURM.json` |

## 8. Ordered 10-Piece Register Delta Chain (Upstream Raw-Byte SHA-256)

| Step | Bundled Delta File | Source Label | Class ID Range | Count | Upstream SHA-256 |
|---:|---|---|---|---:|---|
| 1 | `data/register_deltas/01_r161_base.json` | `round161/CATALOGUE_JOIN.json` | `0..3436` | 3437 | `d73e5b37ed34a11d0c01a40cad51b39940ee9c663af90dc32c1c9c4b25e534cf` |
| 2 | `data/register_deltas/02_r161_centres.json` | `round161/CENTRES161.json` | `3437..3485` | 49 | `3036bf8c0927fcfe5b2c1e4a74fe7495195a5a3a7699ae72d6f2f341172eca95` |
| 3 | `data/register_deltas/03_r162_final.json` | `round162/CATALOGUE162_FINAL.json` | `3486..3507` | 22 | `1477b5066ae42ac3c775b63b080d7eb1a0252f7edbe1807449d35f61fc57d6d2` |
| 4 | `data/register_deltas/04_r163.json` | `round163/CATALOGUE163.json` | `3508..3519` | 12 | `c40fd495b215e082ee8daa4b2d22f5d6b8869dc89b87e769023f34e8b1f5da7a` |
| 5 | `data/register_deltas/05_r164.json` | `round164/CATALOGUE164.json` | `3520..3525` | 6 | `8b5b9c723a90cd47401e5be026560f1d3be3ee53aa7a07c2a3a9837ec4d51e89` |
| 6 | `data/register_deltas/06_r165.json` | `round165/CATALOGUE165.json` | `3526..3593` | 68 | `63e308b0f12b0987dfed5660d1bc1bfc4fe80ffaea0706ec18a2e36b75e8511a` |
| 7 | `data/register_deltas/07_r166.json` | `round166/CATALOGUE166.json` | `3594..4913` | 1320 | `fcfc141cc08b6154f6be375fcab5e85bb9ffc15675bd6777da44be65dcd098f2` |
| 8 | `data/register_deltas/08_r168.json` | `round168/CATALOGUE168.json` | `4914..4917` | 4 | `3c90ddfd046210e229c7f9cdfb40fbd7023569c85c08ad34affd51a4ffcac036` |
| 9 | `data/register_deltas/09_r173.json` | `round173/CATALOGUE173.json` | `4918..4926` | 9 | `6be2b6368cca429eeca5b93db320c2518e2d1dfc3f9990818853733d2f765abb` |
| 10 | `data/register_deltas/10_r174.json` | `round174/CATALOGUE174.json` | `4927..5188` | 262 | `b9385d0a69f9f8ef8174ad1a0475e28d96ab2365869b6001ac8c23e76b1f5254` |

All 59 upstream source raw-byte SHA-256 digests are recorded in `data/source_manifest.json`, and every file in this portable edition is checksummed in `CHECKSUMS.sha256`.

## 9. Prepared extension: `register855` (local, not part of the published edition)

| Path | Content |
|---|---|
| `REGISTER_855.md`, `SCOPE_855.md` | Front door and proof of claims X1 (fibre size two for 855 spectra) and X2 (local certificates). |
| `verify_855.py` | Single entry point; `--mode full` (default, LIVE) or `--mode quick` (STORED comparisons). |
| `data/register855.json` | `counts`, `overlap_published_75` (21 rows: `census_key`, `register_ids`, `det_primitive`) and `rows`: `key` (`<id>_<id>`), `census75_key` (or null), `register_ids`, `det_primitive`, `scale` (1, or 2 for odd primitive Grams), `labels` (edge labels of the delta chain), `grams` (primitive). |
| `evidence/register855/REGISTER_INPUT.json` | Astra's frozen targets: `input_pins` (delta SHA-256), `rows` (`det`, `ids`, `grams`, `labels`), the 88,209 `control`. |
| `evidence/register855/REGISTER_FULL.json` | Forward traversal per spectrum: `scale`, `anchor_map`, `changes` (reduction of each member), `window`, `nodes`, `leaves`, `witnesses` (`gap` = [norm, anchor count, leaf count] with full counts, or `member` + `map` with mapᵀ·member·map = leaf), `exceptions` (six leaves). |
| `evidence/register855/RESIDUAL_GAPS.json` | The six late decisions: `ids`, `gram`, `common_raw_bound`, `gap`. |
| `evidence/register855/REVERSE_REGISTER.json` | Three 88,209 controls, then the reverse traversal per spectrum from the higher id (`register_id` + `map`, or `gap`). |
| `evidence/register855/STURM_FULL.json` | PARI lower bounds: `levels`, `raw_sturm` (norm bound), `nonisometric_pairs`, `half_coefficients_sha256` (SHA-256 of little-endian uint32 counts of antipodal pairs at norms 1..raw_sturm), `half_vectors`. |
| `evidence/register855/DISTINCT.json` | Rows [id, id, norm, count, count]: a separating coefficient for each pair of spectra at one determinant (13,308). |
| `evidence/register855/LOCAL_RANK.json`, `PHASE.json` | X2 certificates: ten shell sums per member and their rank; the six involution certificates. |
| `evidence/register855/READBACK.json` | Astra's readback totals. |
| `evidence/register855/FRESH_R181.json` | The R181 fresh traversal (published engine, lower id); the full mode must reproduce it exactly. |
| `evidence/register855/PROVENANCE.json`, `producers/` | Sources, digests, runs and the producing scripts as run (not runnable from the edition). |
