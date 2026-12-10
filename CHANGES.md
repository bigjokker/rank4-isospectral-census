# Changes

## Edition of 10 December 2026 (Round 179)

- **One current table.** The 75 named spectra now have a single current record (JSON, CSV and dictionary) with dated
  historical verdicts kept beside it. Both determinant-34,048 spectra keep their own keys and certificates.
- **Direct proofs for every row.** `verify_theta.py` proves theta equality through the Sturm bound and nonisometry for all
  75 pairs; `evidence/CENSUS_STURM.json` is its reference output.
- **Fibre evidence.** Each of the 75 rows points to a durable fibre record. For the seven rows added in R174,
  `evidence/SEVEN_FIBRES.json` joins three independent traversals to the literal members.
- **Native quaternion certificates.** `evidence/ORDERS.json`, `IDEAL_R41.json`, `IDEAL_R49.json`,
  `QUATERNION_JOINS.json` and `BRANDT_PAIRS.json` close the four rows that the R178 audit marked PARTIAL (R41, R49 and their
  odd children).
- **Portable verifiers.** `verify_all.py` runs `reader.py`, `verify_theta.py`, the new `verify_quaternion.py` and the new
  `verify_fibres.py` in one standard-library process. `evidence/FIBRE_EVIDENCE_75.json` and
  `evidence/QUATERNION_ARCHIVE_REFS.json` are new.
- **Citation and attribution.** Added `CITATION.cff`, `METHODS_AND_SCOPE.md`, `THIRD_PARTY.md` and this file.
- **Reference table.** `evidence/CENSUS_STURM.json` has the same coefficient rows as before; only its recorded input hash
  changed, because `data/census75.json` gained fields.

The final referee pass binds seven original change-of-basis records and eleven long-window ledger extracts. The two source input orders at R19 and R55 are identified by register ID. The reader recomputes the seven historical leaf partitions and checks the earliest unequal coefficient on rejected live leaves. The methods guide gives the rank-four basis-extension proof.

## Intake of R178 (preserved)

`README_INTAKE_R178.md` and the R178 verdict columns record the audit as it stood on 10 December 2026: 58 inherited rows
replayed, with four rows PARTIAL and three VERIFIED_WITH_NOTE. Those verdicts are historical and are not edited.
