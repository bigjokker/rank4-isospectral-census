# Extension: exact fibres of the 855 nonsquare register spectra

Included in the 2026-12-11 edition. [Previous edition](https://doi.org/10.5281/zenodo.25074425) · [All versions](https://doi.org/10.5281/zenodo.25074424)

## Claims

* **X1 (fibre theorem).** The ten register deltas of this edition contain exactly 855 distinct theta series of nonsquare
  primitive determinant. Each has exactly two isometry classes of positive definite lattices in R⁴ (not necessarily
  integral). These spectra lie at
  137 determinants, from 1,729 to 891,054,727,244,352.
* **X2 (local statement, separate).** Each of these spectra has a neighbourhood, up to scale, with no three pairwise
  nonisometric lattices of equal theta series. The radius is not computed. The verifier checks only its finite
  certificates.
* **Not claimed.** That these are all spectra at those determinants. That no triple exists elsewhere. Any change to the
  published completeness interval: the census is exhaustive through determinant 2,000 only.

## Relation to the published 75

Of the 855 spectra, 21 are already among the published 75 (all 21 nonsquare rows): R1, R3, R4, R8, R9, R10, R12, R19,
R35, R45, R54, R55, CS166.0, K7.637, N174.24037.4927_4928, N174.25205.4929_4930, N174.31185.4971_4972,
N174.32805.5165_5166, N174.33813.4931_4932, N174.34048.4973_4974 and N174.34048.4975_4976. The extension newly covers
**834** spectra. With the 54 square-determinant rows of the published list, 909 distinct spectra have a proved fibre of
size two. `data/register855.json` lists every spectrum by its register ids (key `<id>_<id>`) and gives the published
key where one exists.

## Check it

Python 3.10 or later, standard library only, from this directory:

| Command | What it does | Time |
| --- | --- | --- |
| `python -I -S -B verify_855.py` | **Full live proof of X1** plus the X2 certificates and all controls. | about 50 s with 6 workers; about 4.5 min on one core |
| `python -I -S -B verify_855.py --mode quick` | Re-verifies every stored decision. Leaf lists and theta tables are compared with stored records. | about 3 s |

The report labels each check **LIVE** (recomputed from the Gram matrices by this run) or **STORED** (compared with a
recorded table or digest). Only the full mode proves X1 live. No check needs PARI or Sage. PARI 2.17.3 produced the
stored coefficient digests in `evidence/register855/STURM_FULL.json`. The full mode recounts every table in the standard
library and requires equality with those digests. Use `--workers N` for N processes and `--out FILE` for a JSON report
(write it outside this folder, or the checksum check fails).

## Files

| Path | Content |
| --- | --- |
| `SCOPE_855.md` | The proof, its computations and the review status. |
| `verify_855.py` | The single verification entry point (uses the published `verify_fibres.py` and `reader.py`). |
| `data/register855.json` | The 855 targets, rebuilt by the verifier from `data/register_deltas/`. |
| `evidence/register855/` | Astra's computations (byte-identical copies), the R181 fresh traversal and `PROVENANCE.json`. |

## Contributions

Lattice Astra derived the result: the register-wide inverse traversal, the six late decisions, the reverse cover with the
public engine, the PARI lower bounds, the same-determinant witnesses and the local certificates. The rank-four
shortest-extension lemma that both generators use is Astra's (first stated for the scalar reader in Round 136; printed in
`METHODS_AND_SCOPE.md` of this edition). The published traversal engine in `verify_fibres.py` was written by Neon and
Claude. Claude prepared this extension, its verifier, the fresh traversal and the controls. Opus refereed it
independently. The 46-row addendum tested the effect of removing two filters and recovered both members in each row. The full tests and their scope are given in [the proof, section 7](SCOPE_855.md#7-review-status). Independent human review is pending.
