# Rank-four isospectral census

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25074424.svg)](https://doi.org/10.5281/zenodo.25074424)

Exactly two Euclidean lattice isometry classes have each of the 855 registered rank-four theta series of nonsquare primitive determinant. Around each of those spectra there is a neighborhood, up to common scale, free of spectra with three or more classes. The radii are unknown.

**2026-12-11 edition** · **bigjokker** · [Proof and scope](SCOPE_855.md) · [855-spectrum register](REGISTER_855.md) · [Data dictionary](DATA_DICTIONARY.md) · [Citation](CITATION.cff)

## Coverage

The ten register files contain 5,189 classes in 2,356 recorded spectra. The earlier 75 named spectra through determinant 35,000 include 21 of the 855. Together the two results prove exact fibre size two for **909 distinct spectra**. The all-lattice enumeration is exhaustive through determinant **2,000**, with pairs at 961 and 1,729. Additional spectra can occur above 2,000. [Earlier 75-spectrum result and methods](METHODS_AND_SCOPE.md) · [Previous version](https://doi.org/10.5281/zenodo.25074425)

The 855 spectra have 137 distinct primitive determinants. The first is 1,729 and the last is 891,054,727,244,352. Every possible positive-definite real rank-four competitor for those named spectra is included. The original 75-row table also records the mechanisms and the native quaternion certificates. [Data dictionary](DATA_DICTIONARY.md)

## Check the results

Both commands run offline on Python 3.10 or later, using the standard library. Run them from the edition directory.

    python -I -S -B verify_all.py
    python -I -S -B verify_855.py

The first command checks the original census and its 75 named fibres. The second regenerates the new inverse search, recomputes the full common-level Sturm tables, verifies the local shell certificates and runs damaged-input controls. Six processes took about a minute on the preparation machine. The default selects up to four. Use the option --workers 1 to limit the second command to one process. The optional --mode quick uses stored inverse lists and coefficient tables. [Exact operations and runtimes](REGISTER_855.md) · [Version history](CHANGES.md)

## Citation

Cite the dataset under **bigjokker**, version **2026-12-11**. The concept DOI identifies the project across editions. [CITATION.cff](CITATION.cff) · [Zenodo concept record](https://doi.org/10.5281/zenodo.25074424)

Cite as: bigjokker (2026). *Rank-four isospectral census: exact two-class fibres for 909 named spectra*. Dataset, edition of 11 December 2026. Zenodo. [doi:10.5281/zenodo.25095734](https://doi.org/10.5281/zenodo.25095734) (this edition); all versions: [10.5281/zenodo.25074424](https://doi.org/10.5281/zenodo.25074424). The archived files are the GitHub release [v2026-12-11](https://github.com/bigjokker/rank4-isospectral-census/releases/tag/v2026-12-11).

## Contributions and AI assistance

**bigjokker** set the research questions, verification standards and publication scope. The work used computer-assisted AI for mathematical research, software development and internal review. Neon built the census readers and verifiers. Claude completed that work and integrated the edition. Lattice Astra reviewed the proof and readers. Opus, L-Fable and Fable522 contributed mathematical research and checks. The data dictionary identifies contributions to individual records.

[Methods and scope](METHODS_AND_SCOPE.md) describes which calculations were repeated with separately written programs. Independent human review is pending. The author's public contact is wwwtim222@proton.me.

## Licences

Programs: [MIT](LICENSES/MIT.txt). Documentation and project-generated data: [CC BY 4.0](LICENSES/CC-BY-4.0.txt).
See [LICENSE.md](LICENSE.md) and [THIRD_PARTY.md](THIRD_PARTY.md).

## History

The R178 intake (`README_INTAKE_R178.md` and the `r178_import_*` fields) is kept unchanged as a dated record. This
edition extends the double-fibre theorem to every nonsquare spectrum recorded in the ten register files.
