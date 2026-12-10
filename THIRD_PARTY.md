# Third-party material and tools

This edition contains **no third-party source code and no third-party data files**. Every program and data file was
written or generated within the project by bigjokker with AI assistance (see `README.md`).

## Included

| Material | Where | Owner and licence |
| --- | --- | --- |
| Licence texts | `LICENSES/MIT.txt`, `LICENSES/CC-BY-4.0.txt` | MIT License template; Creative Commons Attribution 4.0 International legal code, reproduced unmodified |

## Needed to run the checks

| Software | Used for | Licence |
| --- | --- | --- |
| Python 3.10 or later and its standard library | `reader.py`, `verify_theta.py` and the evidence readers | Python Software Foundation License |

The optional historical regeneration uses GCC with C++17 and 128-bit integer support to build the project-authored enumerator. The default reader uses only Python.

## Used during preparation, not needed by a reader

| Software | Used for | Licence |
| --- | --- | --- |
| SageMath 10.9 (with PARI/GP) | Independent cross-checks during preparation: quaternion orders and ideals, isometry tests, Brandt matrices | GNU GPL |

## Mathematical sources

The methods follow standard results: the weight-two Sturm bound for Γ₀(N) (Sturm 1987), Brandt matrices and
connecting ideals of definite quaternion orders (Eichler; Pizer 1980; Voight 2021), the Conway–Sloane four-parameter
family (1992) and its pencils, and earlier work on rank-four theta pairs cited in the companion papers listed in
`CITATION.cff`. No text or table from these works is reproduced here.
