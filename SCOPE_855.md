# Scope and proof of the 855-spectrum extension

Conventions are those of `METHODS_AND_SCOPE.md`. G is a positive definite integral 4 × 4 Gram matrix, Q(x) = xᵀGx,
H = G when G is even and H = 2G otherwise. A spectrum is the ordinary theta series ∑ q^{Q(x)}. Its fibre is the set of
isometry classes of positive definite lattices in R⁴ (not necessarily integral) with that theta series.

## 1. The targets

`verify_855.py` rebuilds the register from the ten deltas of `data/source_manifest.json`. That gives 5,189 Gram
matrices and 2,356 connected components of the isospectrality edges. Each Gram is divided by the gcd of its entries.
Every component of nonsquare primitive determinant has exactly two members. There are 855 of them, at 137 determinants
from 1,729 to 891,054,727,244,352. Thirty-two have odd primitive Grams and are compared at scale H = 2G. The verifier
requires `data/register855.json` to equal this reconstruction. Lattice Astra's frozen table
(`evidence/register855/REGISTER_INPUT.json`, separate code) must equal it too.

## 2. Upper bound: no third class

**Reduction to integral matrices.** Let L be any lattice in R⁴ with the theta series of H. All its norms are even
integers. By polarization, its Gram matrix in any basis is integral. The leading term of the theta series as q → 1 fixes
the covolume, so det L = det H.

**Shortest-extension lemma (Lattice Astra; `METHODS_AND_SCOPE.md`, "Why the inverse search covers rank four").** Let
b₁,…,b_k (k ≤ 3) be a basis of a saturated sublattice, and let m be the least norm outside its span. Then some vector of
norm m extends it to a basis of a larger saturated sublattice. Take x with Q(x) = m and write x = d·y + ∑ aᵢbᵢ with y
primitive modulo the sublattice and d ≥ 1. If d ≥ 2, round each aᵢ/d up or down independently, with mean aᵢ/d. The
vector y + ∑ nᵢbᵢ is primitive modulo the sublattice. Its expected norm is at most m/d² + ∑Q(bᵢ)/4 ≤ m/4 + 3m/4 = m,
equality included (k = 3, d = 2). Every outcome lies outside the span of the sublattice, so its norm is at least m;
as the expectation is at most m, every outcome has norm exactly m. By induction,
every competitor has a basis of successive shortest extensions.

**Necessary conditions used by the generators.** In such a basis Q(b₁) ≤ … ≤ Q(b₄). The norm m of the next vector is
the first norm whose count in the spectrum exceeds the count of the current sublattice. The vectors v ± bᵢ lie outside
the span, so their norms are at least m and occur in the spectrum. Hence 2|⟨v,bᵢ⟩| ≤ Q(bᵢ). Replacing v by −v makes the
first inner product nonnegative. At the last step the determinant equation is solved exactly.

**Terminal decisions.** Each terminal Gram either has a theta coefficient different from the anchor, or an explicit
unimodular U maps a member onto it (Uᵀ G U = leaf). Six leaves agree with the anchor on the initial window. They are
separated at norm 70 inside the common Sturm bound 4,480: all six belong to R45, ids 90 and 91, determinant 25,137,
where the anchor has 4 vectors of norm 70 and the leaf has 2.

**Three traversals.** One complete traversal per spectrum suffices for the proof; the other two are checks.

| Traversal | Generator | Starting member | Leaves | Coefficient | Late (norm 70) | Isometry |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| Astra, forward (`REGISTER_FULL.json`) | Astra's sparse generator, with signed-sum tests | lower id | 3,751 | 666 | 6 | 3,079 |
| Astra, reverse (`REVERSE_REGISTER.json`) | published `verify_fibres.py` engine | higher id | 4,492 | 1,413 | 0 | 3,079 |
| R181 fresh (`FRESH_R181.json`, recomputed by the full mode) | published `verify_fibres.py` engine | lower id | 4,496 | 1,411 | 6 | 3,079 |

In every traversal, each spectrum's withheld member is recovered as a leaf. No leaf survives as a third class. Leaf
counts depend on the generator's pruning, not on the fibre. The recovery of the unseen member from one anchor, in all
855 rows, is the completeness control: the referee's deliberately over-restricted generators lost members in 826, 243
and 162 of the 855 pair runs (Opus, Round 181, report section 5). The referee's chain census (3,092 chains, no filter
violation) is the second completeness control.

## 3. Lower bound: two classes with equal series

For each pair, the theta series of H is a modular form of weight two on Γ₀(N). Its character is given by the
determinant, the same for both members. N is the least integer with N·H⁻¹ integral with even diagonal. The members are
compared at the least common multiple of their levels. Their difference vanishes if its coefficients vanish through
exponent ⌊[SL₂(Z):Γ₀(N)]/6⌋, that is, through norm 2⌊[SL₂(Z):Γ₀(N)]/6⌋. The largest level is 577,368. The largest
bound is norm 419,904. The full mode counts both ellipsoids exactly through the bound: 917,486,051 antipodal pairs per
member, summed over the 855 pairs. Each table equals the digest computed by PARI `qfrep`. The verifier finds no
isometry between the two members of any pair, by a complete search over the vectors of the required norms; PARI
`qfisom` agrees.

**Distinctness.** Different determinants give different theta series. For the 13,308 pairs of spectra that share a
determinant, `DISTINCT.json` records a separating coefficient, recounted by the verifier. These witnesses separate
registered spectra only. The theorem concerns the 855 named theta series and says nothing about other spectra at the same
137 determinants. Distinctness also follows from the traversals: a member of another component with the same series
would have remained an undecided leaf.

## 4. Controls (run by default)

| Control | Expected rejection |
| --- | --- |
| A member Gram changed in `data/register855.json` | `TARGET_MISMATCH` against the reconstruction |
| A spectrum deleted from the targets, or from the forward evidence | `TARGET_MISSING`, `FORWARD_JOIN` |
| Columns of a stored isometry interchanged | `MAP_INVALID` |
| A stored separating coefficient changed, or a fresh decision moved from coefficient to isometry | `GAP_INVALID`, `FRESH_MISMATCH` |
| A Sturm bound two below the required bound, stored or live | `STURM_BOUND` |
| The square triple at determinant 88,209 (ids 208, 209, 750), every member as anchor and each other member withheld | The withheld class appears as an extra leaf, isometric to the withheld member, in all six runs; with nothing withheld, all three are identified |

The 88,209 runs show a survivor surfacing; they are a positive control only. That triple gives few leaves, and the
referee found that it does not detect two of three deliberate over-restrictions of the generator. Completeness rests on
the mate recovery in all 855 rows (section 2).

## 5. The local statement X2

Fix a member G and finitely many of its shells. Near G, every original shell stays in its own interval. Equal theta
series then give equal shell sums. A shell sum is linear in the ten entries of a symmetric Gram. At 1,704 of the 1,710
members, ten shell sums are linearly independent, so two nearby Grams with the same theta series agree in these local coordinates. At ids 3618, 3625, 3629, 3630,
5106 and 5166, Aut(G) = {±1, ±U} for an integral involution U; one of ±U is a reflection, and the recorded trace 2 or
−2 reflects which of the two was stored, not a kind of lattice. Seven independent sums fix the U-invariant part. Five
further shells each consist of two antipodal lines exchanged by the involution, and every three of their five difference
rows are independent. This determines the rest up to one global sign, and the involution realizes that sign. Spectra
are compared after covolume normalization, with uniform convergence of theta on compact subsets of (0, ∞). If triples
approached the spectrum, Mahler compactness and continuity of theta would give limits in its fibre; by X1 two of them
agree up to isometry, and local rigidity at that member would force the two lattices of the triple converging to it to
be isometric. Fibre size two over all real lattices (X1) is an essential input: at 88,209 all three classes have local
rank 10, yet that spectrum carries a triple. The verifier recomputes every shell, sum,
rank, involution and difference row (`LOCAL_RANK.json`, `PHASE.json`). The argument is Lattice Astra's; its referee
status is in section 7.

## 6. Provenance

`evidence/register855/PROVENANCE.json` gives each copied file's source, SHA-256, producing script and run, with the
script digest at launch. The digest at launch differs from the current `readback.py` for one of its two runs
(`ast181readback`); the other run (`ast181join`) used the current script. The register deltas are the published files
(SHA-256 pins equal). Native runs used CPython 3.11 on Windows. The PARI run used SageMath's Python with cypari2 and
PARI 2.17.3 under WSL Ubuntu.

## 7. Review status

Independent referee: Opus, Round 181 (seal `DONE_OPUS_R181.json`, SHA-256 c249f9f8…; own standard-library code, no
PARI or Sage). Rulings as sealed:

| Claim | Ruling | Repairs (applied above) |
| --- | --- | --- |
| X1, 855 fibre theorem | PASS | "not necessarily integral"; the 855 named theta series only; every rounding outcome has norm exactly m |
| The six exceptions | PASS | the recorded trace 2 or −2 reflects the choice of U or −U and does not classify the six |
| X2, neighbourhood step | PASS (existential, no radius) with repairs | topology on spectra; "the two lattices of the triple"; fibre size two over real lattices is an essential input |
| Withheld control (88,209) | PASS as a positive control; WEAK as a completeness control | completeness controls are the mate recovery in all 855 rows and the chain census |

* X1: Lattice Astra's derivation; the lead's live verification (this verifier, Windows and Linux clean clones);
  Opus's independent traversals from either member (1,710, no survivor) and Sturm equalities.
* X2: Lattice Astra's derivation and certificates; Opus's independent derivation and checks.
* The separate relaxed-filter test on 46 prespecified rows generated 1,214 leaves, contained all 203 fully filtered leaves and led to the same two classes in every row. [Referee addendum](REGISTER_855.md#contributions)
* Independent human review is pending.
