# Rank-four isospectral census

This local preparation edition records 75 distinct ordinary theta spectra of primitive integral quaternary lattices of determinant at most 35,000. Each reported spectrum has exactly two integral isometry classes. The determinant-by-determinant completeness theorem extends through 2,000. The larger register contains 5,189 classes in 2,356 recorded spectra.

Run the following commands with standard Python from this directory.

```
python reader.py
python verify_theta.py data/census75.json theta-results.json
```

The first command checks the register and inherited witness transfers. The second compares all 75 pairs through their exact modular bounds and tests integral isometry. It writes a coefficient table to the output path supplied on the command line. Its reference result is in `evidence/CENSUS_STURM.json`.

The R178 audit and dictionary are dated intake records. The seven later rows already carry Round 174 complete-fibre determinations. The new seven-row comparison in `evidence/SEVEN_FIBRES.json` binds both archived traversals to these matrices. The new ideal certificates for R41 and R49, their slot permutations and the two inherited odd children complete the four mechanisms previously marked partial. The detached basis reader and one consolidated edition of the data dictionary are in preparation for independent review. Global completeness beyond determinant 2,000 remains open.

Maintainer and publication author: bigjokker. The project uses computer-assisted mathematics and AI research assistants. See `LICENSE.md` for the code and documentation licences. This checkout is the local preparation edition. The older public papers have independent version records.
