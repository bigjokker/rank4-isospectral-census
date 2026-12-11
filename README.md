# Rank-four isospectral census

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25074424.svg)](https://doi.org/10.5281/zenodo.25074424)

Seventy-five pairs of positive definite primitive integral quaternary lattices whose ordinary theta series agree, each
pair the complete set of lattices with its theta series, with exact verifiers in standard-library Python.

**Edition of 10 December 2026** · author **bigjokker** · [Methods and scope](METHODS_AND_SCOPE.md) ·
[Data dictionary](DATA_DICTIONARY.md) · [Changes](CHANGES.md) · [Licences](LICENSE.md) · [Citation](CITATION.cff)

Cite as: bigjokker (2026). *Rank-four isospectral census: 75 primitive quaternary theta spectra with exact fibres of size two*. Dataset, edition of 10 December 2026. Zenodo. [doi:10.5281/zenodo.25074425](https://doi.org/10.5281/zenodo.25074425) (this edition); all versions: [10.5281/zenodo.25074424](https://doi.org/10.5281/zenodo.25074424). The archived files are the GitHub release [v2026-12-10](https://github.com/bigjokker/rank4-isospectral-census/releases/tag/v2026-12-10).

## What this edition claims

* **75 named spectra.** The register contains exactly 75 theta spectra of primitive determinant at most 35,000
  (54 with square and 21 with nonsquare determinant). For each one, exactly two integral isometry classes of positive
  definite lattices have that theta series. Both determinant-34,048 spectra are listed separately.
* **Completeness only through determinant 2,000.** No other pair or larger fibre exists at determinant at most 2,000
  (the two examples there are R0 at 961 and R1 at 1,729). Above 2,000 the register records what was found; it is not an
  exhaustive census.
* **The register.** 5,189 classes in 2,356 recorded spectra (1,879 doubles and 477 triples), rebuilt from ten dated
  deltas. The 477 triples include the two rigid triples at determinants 886² and 682².
* **Why the series agree.** Every row names its mechanism. 72 rows are VERIFIED; R16, R23 and R34 keep a provenance
  note (see the data dictionary, section 4). R41 and R49 come with native quaternion certificates.

## Prepared extension (local, not published)

This checkout also carries a prepared extension: all 855 nonsquare spectra of the register (834 beyond the 75) have
fibres of exactly two classes. It is not part of the published edition. See [REGISTER_855.md](REGISTER_855.md) and run
`python -I -S -B verify_855.py`.

## Check it

Python 3.10 or later, standard library only, from this directory, offline:

```
python -I -S -B verify_all.py
```

This runs the register, theta, quaternion and fibre checks on the bundled data. It also checks the historical all-class ledger through
determinant 2,000. The optional C++ replay regenerates any determinant in that interval. Run Python with assertions enabled. Each verifier can also be run on its own:

| Command | Claim it checks |
| --- | --- |
| `python -I -S -B reader.py` | R1: every file's SHA-256, the register, the 75-row window, separations, the two triples and the 58 inherited transfers |
| `python -I -S -B verify_theta.py data/census75.json theta-results.json --reference evidence/CENSUS_STURM.json` | T1: theta equality through the Sturm bound and nonisometry for all 75 pairs; ten same-determinant separations |
| `python -I -S -B verify_quaternion.py` | Q1–Q4: the R41 and R49 quaternion certificates and the two odd children |
| `python -I -S -B verify_fibres.py` | F1: fibre size exactly two for all 75 spectra, by a complete search from one member with its mate withheld |

Controls: `python -I -S -B reader.py --control damaged` and `--control swapped` must fail; `--control basis-change`
must pass. `verify_all.py --allow-basis-change` accepts the census members presented in any other integral basis.

## Contributions and AI assistance

**bigjokker** set the research questions, verification standards and publication scope. The work used computer-assisted AI for mathematical research, software development and internal review. Neon built the census readers and verifiers. Claude completed that work and integrated the edition. Lattice Astra reviewed the proof and readers. Opus, L-Fable and Fable522 contributed mathematical research and checks. The data dictionary identifies contributions to individual records.

[Methods and scope](METHODS_AND_SCOPE.md) describes which calculations were repeated with separately written programs. Independent human review is pending. The author's public contact is wwwtim222@proton.me.

## Licences

Programs: [MIT](LICENSES/MIT.txt). Documentation and project-generated data: [CC BY 4.0](LICENSES/CC-BY-4.0.txt).
See [LICENSE.md](LICENSE.md) and [THIRD_PARTY.md](THIRD_PARTY.md).

## History

The R178 intake (`README_INTAKE_R178.md` and the `r178_import_*` fields) is kept unchanged as a dated record. This
edition adds the current table, the fibre and quaternion evidence that closed the four rows marked PARTIAL there, and
the portable verifiers.
