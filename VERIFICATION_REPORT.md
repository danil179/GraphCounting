# Verification report: Gemini's unlabeled-graph-enumeration proofs

**Date:** 2026-12-19
**Source:** Gemini's research notes *"Unlabeled Graph Enumeration: GCD-Gaussian Duality, Functional Transcendence, and a 2^{o(√n)} Algorithm — Full Proofs & Verification Blueprint"* (December 2026; not public). This report calls them the *source document*, or just "the document". A second, shorter version of the same notes is cut off partway through Section 2.
**Numbering:** theorem, lemma and section numbers below refer to the source document, not to the paper in [paper/](paper/). For example, the document's Lemma 4.1 (rough-part decoupling) is the paper's Lemma 3.1.
**Plan followed:** the document's own Section 6. Part A (seven Python/SymPy verification tests) and Part B (the Lean 4 formalization, through stage R3) are both done; see the sections below.
**Code:** Tests 1 and 3 (the paper's algorithm) are in [verification/](verification/); rerun them with `python verification/run_all.py`. Tests 2 and 4–7 (other claims of the source document) are in [extras/verification/](extras/verification/); rerun them with `python extras/verification/run_all.py`. Each folder keeps its logs in `results/`.

## Bottom line

| | Result |
|---|---|
| Checks run | 71 (69 pass, 2 "fail") |
| Theorems 1.1, 2.1, 2.3, 3.2, 3.6, 4.3 (correctness), Lemma 4.1, Cor 4.2 | Every numerical and symbolic consequence I tested holds |
| **Open Conjecture 2.4 (total positivity of B(q))** | **False as stated.** Counterexamples at q = 2 and for q near 1 |
| Ingredients of Theorems 3.3 and 3.5 that can be checked by computing | Hold, with more margin than the document claims |
| 2^{o(√n)} algorithm | Exactly correct (proved in Lean). Running time 2^{O(√n/log n)} proved in Lean with no extra axioms (the smooth-number bound is proved by Rankin's method), both as DP steps and as bit operations in a logarithmic-cost RAM model, with peak memory 2^{O(√n/log n)} bits; the CRT primes are constructed, not assumed; the document's sharper rate is not formalized. The speed-up is only asymptotic: by the proof's own bounds it beats the classical method only for n ≳ 10¹⁰ |

Both "fail" lines come from Test 5 and are the conjecture refutation. Neither is a bug in the code or an error in a claimed theorem.

## Finding 1: Conjecture 2.4 is false

The document conjectures that for every real q > 1 the matrix B(q) = (b_{n,m}(q)) of unlabeled bipartite graph counts is **totally positive**, meaning every minor is > 0. The document itself warned that a single negative minor at size 5 or above would refute it.

- **q = 2:** every minor of size ≤ 5 in the 8×8 block (n, m = 0..7) is positive. But at size 6 the **contiguous** minor with rows 0..5 and columns 1..6 is

  det( b_{i, j+1}(2) )_{0 ≤ i, j ≤ 5} = **−4,535,420**.

  Other 6×6 and 7×7 minors are negative too. The most negative 7×7 minor is −705,607,618,739,672.
- As a polynomial in q, this same minor is **negative on 1 < q < 2.0530** and positive above that.
- **Near q = 1** the failure is already 3×3. The minor with rows (0,1,2) and columns (0,2,3) equals −t²/12 + (3/4)t³ + … with t = q − 1, so it is negative for 1 < q < 1.0887.
- **q = 3, 5, 10:** all 12,869 minors of the 8×8 block are positive. So a corrected conjecture, total positivity for q ≥ q₀ with some q₀ ≥ 2.053, is still open.
- The stronger hope in Test 5, that every minor is a polynomial in (q − 1) with non-negative coefficients, is also false. The 3×3 minor above is the first counterexample.

**Why the entries can be trusted:**
- b_{n,m}(2) was computed in two independent ways: (a) the gcd-exponent Burnside sum, and (b) explicit cycle decomposition of representative permutations acting on the n×m cells, with no gcd formula. The two agree for all n, m ≤ 7.
- b_{n,m}(2) also matches brute-force canonical-form enumeration for n, m ≤ 3.
- The diagonal matches OEIS A002724 (1, 2, 7, 36, 317, 5624, 251610, 33642660).

Theorem 2.3 itself (B(q) and G(q) are positive definite for q > 1) is **not** affected. All leading principal minors up to 8×8 are positive at q = 2 and 3, and up to 6×6 at q = 1.1 and 1.01. The q = 1 transition (leading 2×2 minor = q − 1) is confirmed.

## Per-test results

### Test 1: spectral orbit formula (Lemma 1.1): 8/8 pass
- The classical exponent and the spectral exponent c(π) = ½(−D₁ + D₂ + Σ φ(d) D_d²) agree on all 683 partitions with n ≤ 15.
- The spectral formula agrees with brute-force orbit counting on all 5,913 permutations in S₁…S₇.
- g_n matches OEIS A000088 for n = 0..19, and canonical-form graph enumeration for n ≤ 5.

### Test 2: Hessenberg determinant and log-normal moments (Theorem 1.1): 14/14 pass
- det H_n(w) = n!·Z(S_n; w) symbolically for n ≤ 8.
- The factorization L Lᵀ = (gcd(j,k)) with L_{kd} = √φ(d)·[d | k] holds for n ≤ 30.
- (1/n!) E[det H_n] reproduces all rows of the Section 1.3 table, checked against brute-force orbit counting (n ≤ 5) and OEIS:
  - simple graphs: A000088
  - graphs with loops: A000666
  - digraphs: A000273
  - digraphs with loops: A000595
- The q-edge-coloured family matches brute force as a symbolic polynomial in q for n ≤ 6.

### Test 3: rough-part decoupling and the exact DP algorithm (Section 4): 5/5 pass
- **Lemma 4.1:** checked exhaustively for U ≤ 500 and Y ≤ 50. The largest gcd·Y/U seen was 0.9787, so the strict bound gcd < U/Y always holds.
- **Corollary 4.2:** checked exhaustively.
- **Algorithm:** an exact implementation of Section 4.3 (C₁-first initialization, sparse T_r convolutions, small-part updates, boundary closing) returns exactly n!·g_n:
  - for **every** parameter triple (Y, U, A) with Y ∈ {2, 3, 4, 5, 7} and n ≤ 11 (1,030 runs);
  - with the default parameters for n ≤ 25 and each Y;
  - with true CRT reconstruction over primes in (n, n³) for n ≤ 16.
- The parity guard (A ≥ 2) never failed.
- **Cost model (my addition):** I plugged the four log-cost bounds from the Theorem 4.3 proof into a model, optimizing over Y and γ, and compared against ln p(n). The bound first beats the classical partition sum at about **n ≈ 10¹⁰**. At n = 10⁴⁰ it gives about 0.25·ln p(n). This does not contradict the 2^{o(√n)} claim, but the gain shows up only at astronomically large n. These are upper bounds, so the real crossover may come earlier.

### Test 4: hypercontractive inequality (Theorem 2.1): 5/5 pass
- D(n;p) and H(n;2p−1) were computed exactly for p = 2, 3 (n ≤ 10) and p = 4 (n ≤ 8). They were cross-checked against direct tuple sums, and against brute-force orbit counting on coloured vertex classes at n = 2, which reproduces the document's D = 1104 and H = 36288.
- Equality holds at n = 1, and H^p < D^{2p−1} strictly for every n ≥ 2 tested.
- The normalized gap divided by −(9/2)(p−1)C(n,2)²·2^{−4pn+6} converges to 1:
  - p = 2, n = 10: 1.0000001
  - p = 3, n = 6: 1.0000005
  - p = 4, n = 4: 1.0000039

### Test 5: Gram positivity and total positivity: 17 pass, 2 "fail"
See Finding 1. Theorem 2.3 is confirmed. Conjecture 2.4 and its stronger polynomial form are refuted.

### Test 6: pole tower, Laurent defects, residues, dominance (Theorems 3.2, 3.3, 3.5): 12/12 pass
- **Exact Cayley-core decomposition:** r_n = n!·g_n / 2^{C(n,2)} = Σ_cores 2^B (n)_S / z / 2^{dn} for n ≤ 22.
- **Pole structure:** the pole at z = 2^M has order exactly 2M+1, with a unique top core and coefficient (2M)!·2^{M²}/M!, for M ≤ 14.
- **Remainder:** e_{M,n}·2^{(M+1)n} / n^{2M+2} stays bounded (M = 0, 1, 2; n ≤ 30).
- **Laurent coefficients:** for every derangement core at every pole M ≤ 12 (271 cores):
  - pure-even defects match the document's c_τ(p) formula exactly;
  - odd defects scale exactly as Λ^{−o(τ)} times a rational function of p.
- **Residues:** ρ_{1,1} = 3, ρ_{1,2} = −12880 and ρ_{1,3} = 3642777600 are confirmed, including the individual contributions from (8), (6,4) and (4,4,4).
- **Poles of e_{2j}(p):** each e_{2j}(p) has only simple poles at p = 2q, with residues ρ_{q,j}, for j ≤ 8.
- **(4^j)-dominance:** the ratio Σ_{τ≠4^j} T(τ)/T(4^j) is below ½ from **j = 2** (0.148) onward, not only for j ≥ 10. At j = 10 it is about 3.5·10⁻¹⁰.
- **Energy bound:** E(τ) ≤ j² − sj/2 holds for all τ ≠ (4^j) with j ≤ 36.
- **Growth bound:** |ρ_{1,j}| ≥ 2^{3j²−4j} holds for **every** j ≤ 36, not just j ≥ 10.
- **Nonzero order-4 invariant:** P₃(W₁) = 384·ρ_{1,2}³·ρ_{1,3}·s² + O(s⁴), which is nonzero.
- **b_{j,r} asymptotics:** the ratio b_{j,r}/prediction converges to 1 at rate O(1/r) for j = 0..3. At the largest r tested (r = 32–35) the ratios are 0.987, 0.987, 0.998 and 1.022.
- The κ_j(p) identity and the degree-3 leading-pole cancellation hold exactly.

### Test 7: the π⁴ = id barrier sequence (Theorem 3.6): 8/8 pass
- The O(n²)-term double sum equals the Burnside sum over parts {1, 2, 4} for n ≤ 40.
- Brute-force counts of pairs (π, G) with π⁴ = id and π ∈ Aut(G) agree for n ≤ 5.
- The {2,4}-core decomposition holds exactly.
- The Laurent coefficients contain only (4^j) defects, with no Λ^{−ℓ} terms, for M ≤ 12.

## What this does *not* verify

Passing numerical checks is evidence, not proof. The following parts of the document are analytic arguments that computation cannot settle:
- the valuation and M → ∞ reduction, and the residue extraction at p = 2, in Theorem 3.3;
- the use of Malgrange (1989), meaning the Maillet bound applies to every formal solution of any nonzero ADE. This is standard, but should be cited carefully;
- the minimal-degree descent argument in Theorem 3.5;
- the sharper rate in Theorem 4.3, which rests on the Canfield–Erdős–Pomerance estimate. I checked on paper that the cost terms balance at the constant 1/4, but it is not formalized. (The weaker 2^{O(√n/log n)} bound *is* proved, in Lean; see stages R1–R3 below.);
- novelty. A preliminary literature search (December 2026) found no earlier algorithm for g_n faster than summing over all p(n) partitions. It was not exhaustive, and no specialist has reviewed it.

## Lean 4 formalization (Part B, Tier 1): complete

**Project:** [GraphProof/](GraphProof/), on Lean `v4.38.0-rc1` with Mathlib `v4.38.0-rc1`. Build it with `lake build` inside that folder.

The build succeeds with no `sorry`. `#print axioms` shows that every main theorem uses only Lean's three standard axioms (`propext`, `Classical.choice`, `Quot.sound`).

| Blueprint item | Lean theorem(s) | File |
|---|---|---|
| 1. `spectral_orbit_eq_classical` (Lemma 1.1) | `spectral_orbit_eq_classical`: 2·c_classical = Σ_{d≤N} φ(d)·D_d² − D₁ + D₂ over ℤ, plus `spectral_exponent_even` | [Spectral.lean](GraphProof/GraphProof/Spectral.lean) |
| 2. `rough_part_decoupling` (Lemma 4.1) | `rough_part_decoupling`: gcd(k₁,k₂)·(Y+1) ≤ U. `rough_part_decoupling_A`: gcd < A whenever U ≤ A·Y. `le_docA_mul`: the document's A = max(2, ⌈U/Y⌉) satisfies U ≤ A·Y | [RoughPart.lean](GraphProof/GraphProof/RoughPart.lean) |
| 3. `divisor_isolation` and `spectral_factorization` (Cor 4.2, §4.2) | `divisor_isolation`, `D_middle`, `D_huge`, `spectral_factorization`, the parity lemmas (`parity_guard`, `small_zone_even`), and `grouped_exponent`: 2c = S_small + S_middle + S_huge with each group even | [RoughPart.lean](GraphProof/GraphProof/RoughPart.lean), [Factorization.lean](GraphProof/GraphProof/Factorization.lean) |
| 4. `order4_formula_correct` (Thm 3.6 formula) | `cClassical_m124` (exponent of type 1^a 2^b 4^c), `z124_dvd_factorial` (every coefficient n!/z is an exact integer), and `order4_formula_correct` (the O(n²) double sum equals the sum over cycle types with parts in {1, 2, 4}). `decide` checks N⁽⁴⁾ for n = 1, 4, 5 against Test 7 | [Order4.lean](extras/lean/Order4.lean) |

**What these theorems state** (as opposed to the document's informal wording):
- Lemma 4.1 is proved in a slightly stronger form than the document gives: gcd < A rather than gcd ≤ A.
- Item 4 is proved at the level of cycle types.
- The bridge to actual permutations is left to Tier 2, as the blueprint itself arranges (now done; see the next sections). That bridge has two parts: (a) a permutation of cycle type λ has c_classical(λ) orbits on vertex pairs, and (b) exactly n!/z_λ permutations have type λ. Mathlib has (b) (`Equiv.Perm.card_of_cycleType`) but not (a).

## Lean 4 formalization (Part B, Tier 2): the permutation bridge, proved

**File:** [Bridge.lean](GraphProof/GraphProof/Bridge.lean). It builds with no `sorry` and uses only the standard axioms.

**Main theorem:** `card_edgeOrbits_eq_cClassical`. For any permutation σ of a finite type α, the number of orbits of the cyclic group ⟨σ⟩ on the edges of the complete graph on α (unordered pairs of distinct vertices, as `Sym2`) equals `cClassical |α| (cycleMult σ)`. Here `cycleMult σ k` is the number of k-cycles of σ, with fixed points counted as 1-cycles.

This connects the Tier 1 algebra (`spectral_orbit_eq_classical`, `order4_formula_correct`) to actual permutations acting on actual edges, which is the "c(π) = number of edge orbits" step that Burnside's formula g_n = (1/n!)·Σ_π 2^{c(π)} relies on.

The proof has four steps:
1. **Burnside:** Mathlib's Burnside lemma applied to ⟨σ⟩ = {σ⁰, …, σ^{L−1}}.
2. **Fixed edges:** 2·#{edges fixed by τ} = #{(u,v) : u ≠ v, τu = u, τv = v} + #{u : τu ≠ u, τ²u = u}.
3. **Divisor counting:** with p_u the length of the cycle through u:
   - #{i < L : p_u ∣ i, p_v ∣ i} = L / lcm(p_u, p_v);
   - #{i < L : p_u ∤ i, p_u ∣ 2i} = [p_u even]·L/p_u.
4. **Grouping:** collect points by cycle length; j·k = gcd·lcm and `dvd_ptsOn` (j divides the number of points on j-cycles) give the spectral form, and Spectral.lean converts that to c.

## Lean 4 formalization (Part B, Tier 2): the graph-level count, proved

**File:** [GraphCount.lean](GraphProof/GraphProof/GraphCount.lean). It builds with no `sorry` and uses only the standard axioms.

**Main theorem:** `numGraphs_fin_mul_factorial`, stated as

  `numGraphs (Fin n) * n! = ∑ σ : Perm (Fin n), 2 ^ cClassical n (cycleMult σ)`

Here `numGraphs (Fin n)` is the number of simple graphs on n vertices up to isomorphism, using Mathlib's own `SimpleGraph` and its isomorphisms `G ≃g H`. Precisely, it counts orbits of the vertex-relabelling action, and `orbitRel_iff_nonempty_iso` proves that orbits coincide with isomorphism classes. The general form for any finite vertex type is `numGraphs_mul_factorial`.

The proof:
1. **Graphs as edge sets:** `graphEquivEdgeSets` identifies graphs with sets of edges, compatibly with relabelling.
2. **Fixed graphs:** a graph fixed by σ has a σ-invariant edge set, i.e. a union of ⟨σ⟩-orbits of edges. So σ fixes exactly 2^(number of edge orbits) graphs (`card_invariant_sets`, `card_fixed_graphs`).
3. **Burnside:** Burnside's lemma for permutations acting on graphs.
4. **Bridge:** the number of edge orbits equals `cClassical` (`card_edgeOrbits_eq_cClassical`).

So the chain from the definition of g_n (graphs up to isomorphism) to the classical Burnside sum Σ_π 2^{c(π)}, which Gemini's Theorem 1.1 and Section 4 start from, is now machine-checked end to end.

## Lean 4 formalization (Part B, Tier 2): grouping by cycle type, proved

**File:** [CycleType.lean](GraphProof/GraphProof/CycleType.lean). It builds with no `sorry`, uses only the standard axioms, and produces no warnings.

**Main theorem:** `numGraphs_fin_eq_sum_partitions`, stated as

  `numGraphs (Fin n) = ∑ over partitions λ of n of 2^{c(λ)} / z_λ`,  with  `z_λ = ∏_k k^{m_k} · m_k!`

This is the classical Redfield–Pólya formula, now derived from Mathlib's definition of graphs up to isomorphism. It is exactly the partition sum that Gemini's Theorem 1.1 rewrites as a Hessenberg determinant, and that the Section 4 algorithm evaluates.

The proof has three parts:
- `cycleMult_eq_count`: the period-based cycle counts from Bridge.lean agree with Mathlib's `Equiv.Perm.partition`. A moved point's period is the size of its cycle (`per_eq_card_cycleOf`), and period-1 points are the fixed points.
- `numGraphs_mul_factorial_partition`: the sum over permutations, grouped by partition.
- `card_partition_mul_zPart`: there are exactly n!/z_λ permutations of type λ. This comes from Mathlib's `card_of_cycleType_mul_eq`, after `zPart_eq` matches z_λ to Mathlib's normalisation.

**Computational check:** `#eval` of the Lean right-hand side for n = 0…8 gives 1, 1, 2, 4, 11, 34, 156, 1044, 12346, which is OEIS A000088. This is a computation, not part of the proof.

## Lean 4 formalization: correctness of the Section 4 algorithm, stage 1 proved

**File:** [Algorithm.lean](GraphProof/GraphProof/Algorithm.lean). It builds with no `sorry`, uses only the standard axioms, and produces no warnings.

**Main theorem:** `AlgParams.algValue_eq`, stated as

  `P.algValue = n! · numGraphs (Fin n)`

This holds for every parameter choice `P = (n, Y, U, A)` with 2 ≤ A ≤ U ≤ n and U ≤ A·Y. `algValue` is the decoupled nested sum that the Section 4.3 algorithm evaluates:

  Σ_{λ_h} W_huge(λ_h) · Σ_{λ_m, λ_s} [Π_r W_r(λ_h, λ_m ∩ C_r)] · W_small(λ_h, v, λ_s),  v = (D_1, …, D_A) of λ_m + λ_s,

with the outer loop over huge parts (U, n], one factor per middle block C_r ⊆ (A, U] (grouped by Y-rough part), and small parts [1, A] with the closing factor. Each factor depends only on the data the dynamic program has at that point. In particular the closing factor sees the middle and small parts only through the vector v, which is the DP's state.

The key lemmas:
- `exp_split`: c(λ) = E_huge + Σ_r E_r + E_small, where each piece is a natural number (half of an even sum). It is built from `grouped_exponent`, `divisor_isolation` (via `D_blockPart_eq`) and the parity lemmas.
- `zOn_range_split`: z_λ splits the same way, z_λ = z_huge · Π_r z_r · z_small.
- `weight_factorization`: 2^{c(λ)}/z_λ = (2^{E_huge}/z_huge) · Π_r (2^{E_r}/z_r) · (2^{E_small}/z_small).
- `sum_partitions_eq_zones`: a bijection between partitions of n and triples (λ_h, λ_m, λ_s) in the three zones with total n.
- The final step combines these with `numGraphs_fin_eq_sum_partitions`.

## Lean 4 formalization: algorithm correctness, stages 2 and 3 proved

**Files:** [DP.lean](GraphProof/GraphProof/DP.lean) and [Modular.lean](GraphProof/GraphProof/Modular.lean). Both build with no `sorry`, use only the standard axioms, and produce no warnings.

**The dynamic program is modelled faithfully:**
- A DP table is an element of the additive monoid algebra K[ℕ × (ℕ → ℕ)], meaning a finitely supported map from states (s, v) to values. Here s is the sum of the parts so far and v_d = D_d for d ≤ A.
- Multiplying two tables is exactly the DP's convolution, and entries with the same state are merged automatically.
- `truncT N` drops states with s > N, as the Python prototype does after every step. `truncT_mul_truncT` proves that intermediate truncations never change the result.
- `readoutT` reads the states with s = n − |λ_h| and applies the closing factor 2^{E_small(v)}.
- There is one table T_r per middle block C_r, and one table per small part k. The Python loop over multiplicities of k is exactly the table of the block {k}.

**Main theorems:**

| Theorem | Statement |
|---|---|
| `truncT_tab_mul_tab`, `truncT_prod_tab` | Union lemma and block lemma: after truncation, the product of the tables of pairwise disjoint blocks is the table of their union, weighted by the product of the block weights. This holds over any commutative semiring. |
| `dpValue_eq_algValue` | The dynamic program computes the decoupled sum of stage 1 |
| **`dpValue_eq`** | **`P.dpValue = n! · numGraphs (Fin n)`**: the DP over ℚ computes n!·g_n, for every valid parameter choice (n, Y, U, A) |
| `factorial_mul_numGraphs` | n!·g_n = Σ_{λ⊢n} (n!/z_λ)·2^{c(λ)} as an identity of natural numbers, with z_λ ∣ n! (`zPart_dvd_factorial`) |
| `dpValueK_eq_algValueK`, `algValueK_eq_sum` | The same DP over any field K, with weights 2^e·(z : K)⁻¹, computes Σ_λ n!·2^{c(λ)}·(z_λ : K)⁻¹ |
| **`dpValueK_zmod`** | **For every prime q > n, the DP over ZMod q returns (n!·g_n) mod q.** Here q ∤ n!, so every z_λ is invertible mod q |
| **`crt_correct`** | **CRT reconstruction:** let qs be distinct primes > n with n!·g_n < Π q. If x < Π q agrees mod every q ∈ qs with the modular DP output, then x = n!·g_n |
| `numGraphs_fin_le` | **g_n ≤ 2^{C(n,2)}**: the isomorphism classes are a quotient of the 2^{C(n,2)} labelled graphs (`card_simpleGraph`) |
| `factorial_mul_numGraphs_le` | **n!·g_n ≤ 2^{n²}**, using n! ≤ 2^{C(n,2)} (`factorial_le_two_pow_choose`) and 2·C(n,2) ≤ n² |
| **`crt_correct_of_bound`** | **CRT reconstruction with a plain bound:** for distinct primes q > n with 2^{n²} < Π q, any x < Π q that agrees with the modular DP output mod every q equals n!·g_n. This matches the document's choice of primes |

## Lean 4 formalization: running time, stage R1 (cost model and exact bounds) proved

**File:** [Runtime.lean](GraphProof/GraphProof/Runtime.lean). It builds with no `sorry`, uses only the standard axioms, and produces no warnings.

Lean has no built-in notion of running time, so `opCount P` counts elementary steps, following the Python loop. For every huge configuration it counts:
- the enumeration of the smooth block C_1;
- building and convolving each other block table (at most (S+1)·|T_r| steps, where S bounds the DP table size);
- updating the table with each small part;
- closing the table.

| Theorem | Statement |
|---|---|
| `card_support_truncT_prod_tab_le`, `card_support_dpTable_le` | **Every DP table has at most S = (n+1)^{A+1} entries**, at every stage (after any set of blocks) and at the end. States (s, v) satisfy s ≤ n and v_d ≤ n on [1, A] (`stateSet`), and the block lemma identifies each intermediate table with the table of a union of blocks |
| `card_boundedMS_le_pow` | **Few-parts bound:** if all parts exceed L, there are at most (\|S\|+1)^{⌊N/(L+1)⌋} configurations. For the huge parts this gives ≤ (n+1)^{⌊n/(U+1)⌋} |
| `card_boundedMS_block_le` | **Rough blocks (r ≠ 1):** \|T_r\| ≤ Σ_{t ≤ n/(Y+1)} p(t), where p is the partition function. Every part is a multiple of r > Y (`roughPart_dvd`, `lt_roughPart_of_ne_one`), so dividing by r maps T_r injectively into partitions of small numbers |
| `card_boundedMS_le_prod` | **Product bound:** \|T_B\| ≤ Π_{k∈B} (N/k + 1). For the smooth block this gives ≤ (n+1)^{\|C_1\|}, where \|C_1\| is the number of Y-smooth integers in (A, U] |
| **`opCount_le`** | **opCount ≤ (n+1)^{⌊n/(U+1)⌋} · ((n+1)^{\|C_1\|} + U·(S+1)·Σ_{t ≤ n/(Y+1)} p(t) + S·(A(n+1)+1))** |

In log terms, the bound has four ingredients:
- **Huge configurations:** about √(n/Y)·ln n.
- **Table size:** about A·ln n ≈ √(n/Y)·ln n.
- **Rough blocks:** ln p(n/Y) = O(√(n/Y)).
- **Smooth block:** |C_1|·ln n ≤ Ψ(U, Y)·ln n.

These are the four bottlenecks of Gemini's proof of Theorem 4.3. The product bound for the smooth block is cruder than Gemini's generating-function bound, by a factor ln n / ln Y. That factor is exp(O(ln ln n)), which the o(1) in the final exponent absorbs.

`opCount_le_of_block` is the same bound with any per-block bound B in place of Σ p(t); stage R2 uses it.

## Lean 4 formalization: running time, stage R2 (asymptotics) proved, no extra axioms

**Files:** [Asymptotic.lean](GraphProof/GraphProof/Asymptotic.lean) and [Rankin.lean](GraphProof/GraphProof/Rankin.lean). Both build with no `sorry` and no warnings. `#print axioms` shows only the three standard axioms for every theorem, including `opCount_r2` and `opCount_subexp`.

**Parameters**, as explicit functions of n. With ℓ = ⌊log₂ n⌋ and s = ⌊√n⌋:
- A = ⌊s/ℓ²⌋;
- Y = ℓ⁴;
- U = A·Y.

So A ≈ √n/log²n, U ≈ √n·log²n, and Y is polylogarithmic.

**The smooth-number bound**, `psi_polylog_upper`: for fixed a > 1 and ε > 0, for all large x and all y ≤ (ln x)^a, Ψ(x, y) ≤ x^{1−1/a+ε}. Here Ψ(x, y) counts the integers 1 ≤ m ≤ x whose prime factors are all ≤ y, defined directly in Lean as `Psi`.
- This is the upper half of the classical Ψ(x, (ln x)^a) = x^{1−1/a+o(1)} (de Bruijn).
- It was an axiom in the first version of R2. It is now **proved by Rankin's method** in [Rankin.lean](GraphProof/GraphProof/Rankin.lean); see the next table.
- It is used once, with a = 5 and ε = 1/10, to get Ψ(U, Y) ≤ U^{9/10}.

| Theorem (Rankin.lean) | Statement |
|---|---|
| `psi_le_rankin` | **Rankin's trick:** for σ > 0, Ψ(x, y) ≤ x^σ · Π_{p≤y} (1 − p^{−σ})^{−1}. Each counted m ≤ x contributes 1 ≤ (x/m)^σ. The sum of m^{−σ} over y-smooth m equals the Euler product, by Mathlib's `EulerProduct.summable_and_hasSum_smoothNumbers_prod_primesBelow_geometric` applied to the completely multiplicative m ↦ m^{−σ} |
| `prod_inv_one_sub_le_exp` | Π_{p≤y} (1 − p^{−σ})^{−1} ≤ exp(c_σ · Σ_{n≤y} n^{−σ}) with c_σ = (1 − 2^{−σ})^{−1}, using (1 − t)^{−1} ≤ e^{t/(1−t)} |
| `sum_rpow_neg_le` | Σ_{n≤y} n^{−σ} ≤ y^{1−σ}/(1−σ) for 0 < σ < 1, by telescoping with Bernoulli's inequality (1 − 1/n)^{1−σ} ≤ 1 − (1−σ)/n |
| `psi_le_rankin_exp` | Combined: Ψ(x, y) ≤ x^σ · exp(c_σ · y^{1−σ}/(1−σ)) |
| **`psi_polylog_upper`** | With σ = 1 − 1/a + ε/2 and y ≤ (ln x)^a: y^{1−σ} ≤ (ln x)^{1−aε/2} = o(ln x), so the exponential is ≤ x^{ε/2} for large x. If ε ≥ 1/a the bound is trivial (Ψ ≤ x) |

No information about the distribution of primes is needed in this range. The sum over primes ≤ y is simply bounded by the sum over all integers ≤ y.

**No partition-function axiom is needed.** A new elementary split bound replaces p(t) ≤ exp(π√(2t/3)).

| Theorem | Statement | Axioms |
|---|---|---|
| `card_boundedMS_le_split` | **Split bound:** \|{μ ⊆ S, Σμ ≤ N}\| ≤ (N+1)^L · (\|S\|+1)^{⌊N/(L+1)⌋}. Parts ≤ L are counted by their multiplicities, parts > L by the few-parts bound | standard only |
| `card_boundedMS_Icc_le_pow` | Σ_{t≤T} p(t) is at most \|{μ ⊆ [1,T], Σμ ≤ T}\| ≤ (T+1)^{2⌊√T⌋}. This is an elementary partition estimate, enough for the running time | standard only |
| `card_block_one_le_Psi` | \|C_1\| ≤ Ψ(U, Y): the smooth block consists of Y-smooth integers ≤ U | standard only |
| **`opCount_le_pow`** | **opCount ≤ (n+1)^E with E = ⌊n/(U+1)⌋ + Ψ(U,Y) + A + 2⌊√⌊n/(Y+1)⌋⌋ + 4**, for every admissible parameter choice | standard only |
| `exponent_bound` | For the R2 parameters, if 16ℓ² ≤ s and 4Ψ(U,Y)ℓ² ≤ s, then 2Eℓ² ≤ 23s | standard only |
| `log_le_of_pow_bound` | If C ≤ (n+1)^E and 2Eℓ² ≤ 23s, then ln C ≤ 23√n / ln n | standard only |
| `eventually_mul_log_pow_le_sqrt` | c·(log₂ n)^k ≤ ⌊√n⌋ for all large n | standard only |
| **`opCount_r2`** | **For all large n**, the algorithm with the R2 parameters (a valid `AlgParams` with P.n = n, P.A = ⌊s/ℓ²⌋, P.Y = ℓ⁴, P.U = A·Y) has **ln opCount ≤ 23·√n / ln n** | standard only |
| **`opCount_subexp`** | **opCount = 2^{o(√n)}:** for every ε > 0, eventually opCount ≤ exp(ε√n) | standard only |

**How this compares with the document:**
- **Same qualitative result:** 2^{o(√n)} steps, while the classical partition enumeration needs p(n) = e^{(π√(2/3)+o(1))√n} (Hardy–Ramanujan).
- **Weaker rate:** the proved rate is 2^{O(√n/log n)}. The document claims √n·exp(−(1/4 − o(1))√(ln n·ln ln n)), which is smaller. That rate needs ln Y ≈ ½√(ln n·ln ln n) and the upper bound Ψ(x, y) ≤ x·u^{−(1+o(1))u} (u = ln x / ln y) uniformly for y ≥ (ln x)^{1+ε}, with u ≈ √(ln n / ln ln n). I checked that the four costs balance at exactly the constant 1/4, so the claimed rate is consistent. (Canfield–Erdős–Pomerance prove the two-sided asymptotic Ψ(x, y) = x·u^{−(1+o(1))u} in this range; the algorithm needs only the upper half.) Formalizing that rate needs Rankin's method with a y-dependent σ, plus Chebyshev's bound θ(t) ≤ t·ln 4 (in Mathlib) for the sum over primes, and the real analysis with ln ln n.
- **The threshold is not practical:** "for all large n" comes from limits in the proof (for example (ln x)^{−aε/2} → 0 in the smooth-number bound) and from crude constants (for example ℓ ≥ 8000). It says nothing about the practical crossover, which the cost model in Part A puts around n ≈ 10¹⁰.
- **Arithmetic and primes:** opCount counts DP steps only. The bit-level cost over all primes is now formalized separately, in stage R3 below.

**What remains:**
- **Executable implementation:** the Lean DP is a mathematical model, built from tables as finitely supported functions. The Python program uses dictionaries, and the step from model to that specific program is not formally verified.
- **Running time:** done, with no extra axioms, as DP steps (R2) and as log-cost RAM bit operations plus peak memory (R3). The per-operation bit charges are a stated cost model, not counted from executed code. Optional strengthening: formalize the document's sharper rate (uniform Rankin bound with Chebyshev's θ estimate).

## Lean 4 formalization: stage R3 (constructed CRT primes, bit cost, peak memory) proved, no extra axioms

Source: a Gemini handoff (not included here) that supplied Lean statement skeletons with 17 `sorry`s. Three of the steps it presented as already proved did not compile and were repaired. Its wire-in to `crt_correct_of_bound` guessed the wrong signature and was rewritten. The original small-case proof (`interval_cases n <;> decide`) took about 200 s and was replaced.

**Repair 1, the CRT prime set (closes a real gap).** Until now `crt_correct_of_bound` took the prime set as a hypothesis, so correctness was conditional on being handed suitable primes. [Primes.lean](GraphProof/GraphProof/Primes.lean) defines `crtPrimes n` = primes in (n, 2n³+3] and proves elementarily (no Bertrand, Chebyshev or PNT) that their product exceeds 2^{n²}. The route uses m = n³: 4^m ≤ (2m+1)·C(2m,m); Kummer's bound p^{v_p} ≤ 2m; primes p > n have v_p ≤ 3 and lie in crtPrimes n; then 6n² + 3n < 2n³ for n ≥ 4, and explicit prime subsets for n ≤ 3. The 2n³+3 ceiling also keeps every modulus at O(log n) bits.

**Repair 2, bit operations.** [Runtime.lean](GraphProof/GraphProof/Runtime.lean) refines opCount to a logarithmic-cost RAM model (Cook–Reckhow 1973; Aho–Hopcroft–Ullman 1974), with these components:
- balanced-BST tables (no hashing);
- every prime in crtPrimes n;
- the prime sieve, CRT reconstruction and exact division by n!;
- a peak-memory model.

| Lean theorem | What it says | Axioms |
|---|---|---|
| `prod_crtPrimes_gt` | 2^{n²} < ∏ crtPrimes n, for every n | standard only |
| **`crt_correct_of_crtPrimes`** | **Unconditional CRT correctness:** any x < ∏ crtPrimes n agreeing with the modular DP output mod each q ∈ crtPrimes n equals n!·g_n | standard only |
| `mem_enumMS`, `nodup_enumMS`, `enumMS_toFinset` | The executable branch-pruned DFS `enumMS` lists each bounded multiset exactly once | standard only |
| `enumSteps_le` | The DFS makes at most (2·\|B\|+1)·\|boundedMS B N\| recursive steps (no dead branches) | standard only |
| `totalBitCost_le_poly_mul_opCount` | totalBitCost ≤ (n+1)^15·(opCount+1) | standard only |
| `spaceBits_le_pow` | spaceBits ≤ (n+1)^{A+8} | standard only |
| **`totalBitCost_r2`** | With the R2 parameters, eventually **ln totalBitCost ≤ 25·√n / ln n** | standard only |
| **`spaceBits_r2`** | With the R2 parameters, eventually **ln spaceBits ≤ 3·√n / ln n** | standard only |
| `totalBitCost_subexp`, `spaceBits_subexp` | Both are 2^{o(√n)}: eventually ≤ exp(ε√n) for every ε > 0 | standard only |

`lake build` completes successfully. The four touched files (Primes, Modular, Runtime, Asymptotic) have no `sorry`, no `native_decide`, no `axiom` and no linter warnings. `#print axioms` shows only [propext, Classical.choice, Quot.sound] for every theorem above and for `opCount_r2`.

**Honest scope.** `enumMS` is executable Lean whose steps are counted. The per-operation bit charges (BST lookup (bKey+bQ)², modular multiply, sieve, CRT) are an explicitly stated cost model. They are standard upper bounds, but they are not counted from an executed program. So the result reads: "bit cost of the algorithm in a specified log-cost RAM model is 2^{O(√n/log n)}". It does not say "this compiled program runs in that time".

## Next steps (document's plan and open items)

1. **Conjecture 2.4:** a corrected statement (for example, total positivity for q ≥ q₀ with some q₀ ≥ 2.053) is still open.
2. **Lean Tier 2 (remaining):**
   - **algorithm:** correctness is done (stages 1–3, including the bound n!·g_n ≤ 2^{n²} used to choose the CRT primes). The running time is done with no extra axioms: the exact step-count bound (R1) and 2^{O(√n/log n)} (R2, with the smooth-number bound proved by Rankin's method), and in bits and memory with constructed CRT primes (R3). Optional: formalize the sharper rate;
   - Theorem 3.6's N⁽⁴⁾ as a count of actual pairs (π, G), by combining `order4_formula_correct` with the results above;
   - `hessenberg_cycle_index_det`;
   - `four_cycle_dominance`;
   - `bipartite_gram_pos_def`.
3. **Novelty:** a specialist review of the 2^{o(√n)} algorithm's novelty (a preliminary search is done), and a literature check for the document's D-transcendence result for R(z), which has not been done.
