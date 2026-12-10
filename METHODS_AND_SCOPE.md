# Methods and scope

This guide says what the census claims, how each claim is proved, and which program checks it. Everything runs with
Python 3.10 or later and its standard library only.

## 1. What is claimed

| Claim | Scope | Evidence in this edition |
| --- | --- | --- |
| **Exhaustive completeness** | Every pair of nonisometric positive definite primitive integral quaternary lattices with equal theta series and determinant at most **2,000** is one of two pairs: R0 (determinant 961) and R1 (determinant 1,729). | Archived all-class enumeration, its generator and the 2,000 per-determinant results are included. The standard-library reader checks their ledger and both native pairs. |
| **The 75 named spectra** | The register contains exactly 75 spectra of primitive determinant at most 35,000. For **each** of them the full integral isometry fibre of its theta series (all positive definite integral lattices with that theta series) has exactly **two** classes. | Theta equality and nonisometry: `verify_theta.py` (all 75). Fibre size: complete inverse traversals (68 spectra from the R159/R166 determinations, 7 from the two independent R174 traversals joined in `evidence/SEVEN_FIBRES.json`). |
| **Not claimed** | That the register lists every isospectral pair or triple of determinant between 2,001 and 35,000. That register clique sizes outside the 75-row window are fibre sizes. | The register is a union of searches, not an exhaustive census above 2,000. |
| **The register** | 5,189 classes, 3,310 isospectrality edges and 2,356 recorded spectra (1,879 of size two, 477 of size three), rebuilt from an ordered chain of ten dated deltas. | `reader.py` rebuilds it and checks the canonical Gram digest. |
| **Two original triples** | T886 (determinant 886²) and T682 (determinant 682²), outside the window, joined to the register by six explicit unimodular maps. | `reader.py`. |

## 2. How each claim is proved

**Conventions.** A Gram matrix G is a symmetric positive definite primitive integral 4 x 4 matrix with norm Q(x) = xᵀGx.
H = G if G is even and H = 2G otherwise. The level N is the least positive integer with N·H⁻¹ integral with even
diagonal. U ∈ GL₄(Z) carries G to Uᵀ G U.

**Theta equality.** The theta series of H is a modular form of weight two on Γ₀(N) with the character given by the
determinant. Two members have equal determinants, so their difference is a modular form of weight two on Γ₀(N) with that
character, and it vanishes if its coefficients vanish through the Sturm bound ⌊N·∏_{p|N}(1+1/p)/6⌋. `verify_theta.py` enumerates both
ellipsoids exactly (rational LDL decomposition and integer square-root bounds) through that bound. The largest bound
among the 75 pairs is 4,800.

**Nonisometry.** For each pair the verifier enumerates every possible image of a basis with the required norms and inner
products. None exists. Ten pairs of spectra share a determinant; for each the coefficient tables give a first separating
norm. Different determinants have different theta series.

**Fibre size two.** A spectrum's fibre is computed by a complete inverse traversal. The traversal receives one member only.
Any lattice with the same theta series has, at the even scale, an even integral Gram matrix (by polarization) and the same
determinant (by the theta asymptotic). An exact successive-minimum search builds every such Gram compatible with the
coefficients, and each terminal candidate is identified by an integral isometry or separated by a coefficient through the
common Sturm bound. Exactly two classes survive: the two members. For the seven R174 spectra, three traversals (the original R174 traversal, an independently written traversal
with window 4,096 and a fresh R179 inversion) were each joined to the two literal members by explicit unimodular maps.
Terminal candidate counts depend on the traversal; the fibre does not.

**Mechanisms (why the theta series agree).** Each of the 75 rows names an explanation: a family (`FAMILY`), a stand-alone
proof (`PAIR-PROOF`) or a derivation from another row (`DERIVED`). These are independent of the direct Sturm check above.
Two rows have native quaternion certificates:

* **R41** comes from an Eichler order of level 22 in the definite quaternion algebra ramified at 7. Its 18 left ideal
  classes give 171 connecting lattices; both members occur among them, eight times each. The good-prime Brandt operators
  together with the Atkin–Lehner involution at 2 force equality of the two slot sums in every degree.
* **R49** comes from an Eichler order of level 2 in the algebra ramified at 83. Its 21 ideal classes are the oriented edges
  of a graph on the eight ideal classes of a maximal overorder; reversal is the involution at 2. The same test applies.
* The odd children D2.R41.14.15 and D2.R49.13.15 inherit equality from these parents through the unique odd extension of
  the even sublattice.

## 3. Programs, and which checks are independent

| Program | Claim it checks | Runtime (one core) |
| --- | --- | --- |
| `verify_all.py` | Runs the four verifiers below | about 5 s |
| `reader.py` | Checksums; the register; the 75-row window; separations; the triples; the 58 inherited transfers; built-in controls | under 1 s |
| `verify_theta.py` | Theta equality through the Sturm bound and nonisometry for all 75 pairs; ten same-determinant separations | about 2 s |
| `verify_quaternion.py` | Order axioms, ideals, connecting forms, Brandt counts, involutions and the annihilation test at R41 and R49; the archive joins; the two odd children | about 2 s |
| `verify_fibres.py` | A complete search from one member (mate withheld) for each of the 75 spectra, checked node by node against `evidence/FIBRE_EVIDENCE_75.json` | about 1 s |

Independent rechecks made before this edition (programs written separately from the producers):

* **Fibres.** The 68 older spectra: the R159/R166 traversals and the live search of `verify_fibres.py`. The seven R174
  spectra: the original R174 traversal, a separately written traversal with window 4,096, a fresh R179 inversion and the
  live search; each was joined to both literal members by explicit unimodular maps.
* **Quaternion certificates.** The certificates were produced with SageMath. `verify_quaternion.py` and a second,
  separately written exact checker recomputed the ideals, all connecting forms and their norm profiles through 40, the
  Brandt matrices, the involutions, the archive relabellings, the member placements and the annihilation tests.
* **Theta equality.** `verify_theta.py` reproduces the reference table `evidence/CENSUS_STURM.json` exactly on Windows and
  Linux.

Each program exits 0 on success and nonzero on any failure. Mutated copies (a deleted fibre leaf or search branch, two
interchanged determinant-34,048 spectra, a wrong archive or involution permutation, a wrong unit weight, an invalid child
map), with checksums recomputed, all fail; a change of integral basis of every member passes with
`--allow-basis-change`.

## 4. Review status

All computations were checked internally by several independent programs and AI reviewers (see `README.md`). No
independent human review has been completed.


## Why the inverse search covers rank four

Write Q(x) = xᵀGx in the even integral scale used by the reader. A competing lattice with the same series has the same rank and covolume by the leading small-time Gaussian asymptotic. In particular its Gram determinant is fixed. If every norm of the submitted lattice is even, the competitor also has even norms. For odd input the program doubles both forms.

Choose a saturated sublattice with basis b₁,…,bₖ obtained by successive shortest extensions. Its basis norms are at most the least norm m outside its span. Subtracting its shell counts from those of the input identifies m. Some vector of norm m extends this basis to another saturated sublattice. Indeed, take any such x and write x = d y + ∑ aᵢbᵢ, with y primitive modulo the sublattice and d positive. If d exceeds one, choose integer coefficients nᵢ by independently rounding each aᵢ/d up or down with mean aᵢ/d. Then the integral vector y + ∑ nᵢbᵢ is primitive modulo the sublattice. Its mean squared norm is at most

    m/d² + (Q(b₁) + … + Q(bₖ))/4 ≤ m.

Here k ≤ 3. The centred rounding errors have zero mixed expectations and variance at most one quarter. Every outcome has norm at least m, so an outcome of norm m exists. This includes the equality case at k = 3, d = 2. Induction gives a full integral basis on at least one branch.

For that extension v, the norms of v ± bᵢ are at least m and both are represented. Consequently 2|⟨v,bᵢ⟩| ≤ Q(bᵢ). Changing the sign of v permits the first inner product to be nonnegative. These are precisely the necessary restrictions used to enumerate the new column. At the final step the reader solves the determinant equation exactly and checks all integral roots. It then separates a leaf by its first unequal theta coefficient, or identifies its class by a unimodular isometry and checks equality through the Sturm bound. Branch counts are a replay check on this argument.

The seven original R174 records and the selected eleven window-4,096 ledger rows are in `evidence/r174_fibres/`. The reader checks every historical member map in its registered basis, including when a submitted member is given in a different basis. It recomputes the seven short-window leaf decisions. The long-window counts are checked against the archived ledger extracts. The independent live short-window search proves the fibre sizes.


## Reproducing the exhaustive lower interval

The archived scalar census includes decomposable and imprimitive integral Grams. Its two independent half-range comparisons agreed at all 4,000 determinant/parity counts. Of 1,345,804 classes, 1,345,800 are singletons and four belong to the two pairs. The signed level-four characteristic census is a separate computation.

The bundled `evidence/scalar_2000/classes.cpp` enumerates at one raw determinant. The compressed JSON contains all 2,000 original outputs. The default reader checks their provenance and totals, the 2,385 recorded separations after norm 128 and the two surviving pairs against the register. To regenerate an individual result, with GCC and Python installed, run the following in a clean directory containing the edition. Use a temporary output path outside the edition for the executable.

    g++ -O3 -std=c++17 evidence/scalar_2000/classes.cpp -o /tmp/rank4-census
    python -I -S -B verify_history.py --executable /tmp/rank4-census 1 961 1729 2000

Use `--all` in place of the determinant list to compare all 2,000 outputs. During referee preparation a fresh build with signed-overflow checks reproduced every complete output row, including the 1,345,804-class total.

The enumeration uses a finite basis domain. Starting with a shortest-projected, size-reduced basis, its Gram–Schmidt squared lengths satisfy dᵢ₊₁ ≥ 3dᵢ/4. The j-th basis norm is at most dⱼ(4/3)ʲ⁻¹. Hence a basis minimizing the product of its four squared lengths has product ≤ (4096/729) det G. Order its diagonal entries. Replacing one basis vector by that vector plus an integral combination of the others cannot shorten it. The enumerator uses the resulting necessary inequalities, solves linearly for the final diagonal from the prescribed determinant, and tests isometry exactly. Equal theta series force equal parity at an integral anchor. The enumeration and comparisons include both parities.
