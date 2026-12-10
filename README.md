# Rank-four isospectral census

Seventy-five pairs of positive definite primitive integral quaternary lattices whose ordinary theta series agree, each
pair the complete set of lattices with its theta series, with exact verifiers in standard-library Python.

**Edition of 10 December 2026** · author **bigjokker** · [Methods and scope](METHODS_AND_SCOPE.md) ·
[Data dictionary](DATA_DICTIONARY.md) · [Changes](CHANGES.md) · [Licences](LICENSE.md) · [Citation](CITATION.cff)

## What this edition claims

* **75 named spectra.** The register contains exactly 75 theta spectra of primitive determinant at most 35,000
  (54 with square and 21 with nonsquare determinant). For each one, exactly two integral isometry classes of positive
  definite lattices have that theta series. Both determinant-34,048 spectra are listed separately.
* **Completeness only through determinant 2,000.** No other pair or larger fibre exists at determinant at most 2,000
  (the two examples there are R0 at 961 and R1 at 1,729). Above 2,000 the register records what was found; it is not an
  exhaustive census.
* **The register.** 5,189 classes in 2,356 recorded spectra (1,879 doubles and 477 triples), rebuilt from ten dated
  deltas, plus two rigid triples at determinants 886² and 682².
* **Why the series agree.** Every row names its mechanism. 72 rows are VERIFIED; R16, R23 and R34 keep a provenance
  note (see the data dictionary, section 4). R41 and R49 come with native quaternion certificates.

## Check it

Python 3.10 or later, standard library only, from this directory, offline:

```
python -I -S -B verify_all.py
```

This runs all four verifiers (about 5 seconds on one core) and exits 0 only if every claim holds. Do not pass `-O`;
the verifiers need assertions. Each verifier can also be run on its own:

| Command | Claim it checks |
| --- | --- |
| `python -I -S -B reader.py` | R1: every file's SHA-256, the register, the 75-row window, separations, the two triples and the 58 inherited transfers |
| `python -I -S -B verify_theta.py data/census75.json theta-results.json --reference evidence/CENSUS_STURM.json` | T1: theta equality through the Sturm bound and nonisometry for all 75 pairs; ten same-determinant separations |
| `python -I -S -B verify_quaternion.py` | Q1–Q4: the R41 and R49 quaternion certificates and the two odd children |
| `python -I -S -B verify_fibres.py` | F1: fibre size exactly two for all 75 spectra, by a complete search from one member with its mate withheld |

Controls: `python -I -S -B reader.py --control damaged` and `--control swapped` must fail; `--control basis-change`
must pass. `verify_all.py --allow-basis-change` accepts the census members presented in any other integral basis.

## Contributions and AI assistance

The project owner, **bigjokker**, set the questions, the verification standards and the publication scope. The
research, programs and internal reviews were carried out with AI research assistants working in separate sessions under
project names, among them Claude (Anthropic; lead and integration), Opus, L-Fable and Fable522 (Anthropic Claude
sessions), Lattice Astra (reviewer) and Neon (census readers, verifiers and audit). Individual credits for particular
rows are recorded in the data dictionary. The fibre records and the quaternion certificates were rechecked by programs
written independently of those that produced them; `METHODS_AND_SCOPE.md` says which. **No independent human review has
been completed.**

## Licences

Programs: [MIT](LICENSES/MIT.txt). Documentation and project-generated data: [CC BY 4.0](LICENSES/CC-BY-4.0.txt).
See [LICENSE.md](LICENSE.md) and [THIRD_PARTY.md](THIRD_PARTY.md).

## History

The R178 intake (`README_INTAKE_R178.md` and the `r178_import_*` fields) is kept unchanged as a dated record. This
edition adds the current table, the fibre and quaternion evidence that closed the four rows marked PARTIAL there, and
the portable verifiers.
