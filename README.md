# GraphCounting

**Counting unlabeled graphs exactly in 2^{o(√n)} steps, with machine-checked proofs.**

Let g_n be the number of simple graphs on n unlabeled vertices (OEIS [A000088](https://oeis.org/A000088): 1, 1, 2, 4, 11, 34, 156, 1044, …). The classical way to compute g_n exactly is Pólya's formula, a sum over all partitions of n. That sum has p(n) = e^{(π√(2/3)+o(1))√n} terms.

This repository contains an exact algorithm that needs only 2^{o(√n)} elementary steps. It also contains a **Lean 4 + Mathlib formalization** proving that the algorithm is correct and that it runs within this bound. The formalization has no `sorry` and uses no axioms beyond Lean's standard three (`propext`, `Classical.choice`, `Quot.sound`).

The algorithm and its paper proof were written by an AI model (Gemini). The independent verification was done with Claude: a Python/SymPy test suite plus the Lean formalization. See [VERIFICATION_REPORT.md](VERIFICATION_REPORT.md) for every detail, including one conjecture of the source document that turned out to be **false**.

## Repository layout

| Path | Contents |
|---|---|
| [`paper/unlabeled_graphs_2_o_sqrt_n.pdf`](paper/unlabeled_graphs_2_o_sqrt_n.pdf) | The paper (PDF, CC BY 4.0) |
| [`GraphProof/`](GraphProof/) | Lean 4 + Mathlib project (`lake build` from this folder) |
| [`verification/`](verification/) | Python/SymPy test suite and its logs |
| [`VERIFICATION_REPORT.md`](VERIFICATION_REPORT.md) | Full verification report (Python and Lean) |
| [`.github/workflows/lean_build.yml`](.github/workflows/lean_build.yml) | CI: builds the Lean project on every push |
| [`LICENSE`](LICENSE), [`paper/LICENSE.md`](paper/LICENSE.md) | Apache-2.0 for code, CC BY 4.0 for the paper |

---

## Status at a glance

| Claim | Status |
|---|---|
| The algorithm outputs exactly n!·g_n, and with CRT exactly g_n | **Proved in Lean** (`algValue_eq`, `dpValue_eq`, `dpValueK_zmod`, `crt_correct_of_bound`) |
| The CRT primes exist: the primes in (n, 2n³+3] have product > 2^{n²} (elementary, no Bertrand/PNT) | **Proved in Lean** (`prod_crtPrimes_gt`, `crt_correct_of_crtPrimes`) |
| Exact step-count bound for the algorithm's cost model | **Proved in Lean** (`opCount_le`, `opCount_le_pow`) |
| Running time: ln(steps) ≤ 23·√n / ln n for large n, hence 2^{o(√n)} | **Proved in Lean** (`opCount_r2`, `opCount_subexp`) |
| Bit cost in a logarithmic-cost RAM model (all primes, sieve, CRT, division by n!): ln ≤ 25·√n / ln n | **Proved in Lean** (`totalBitCost_r2`, `totalBitCost_subexp`) |
| Peak memory: ln(bits) ≤ 3·√n / ln n | **Proved in Lean** (`spaceBits_r2`, `spaceBits_subexp`) |
| Smooth-number bound Ψ(x, (ln x)^a) ≤ x^{1−1/a+ε} used by the running-time proof | **Proved in Lean** by Rankin's method (`psi_polylog_upper`) |
| The sharper rate √n·exp(−(1/4 − o(1))√(ln n·ln ln n)) | Proved on paper from the Canfield–Erdős–Pomerance smooth-number estimate (the cost terms balance at exactly 1/4), **not formalized** |
| The source document's Conjecture 2.4 (total positivity of B(q)) | **False**: a 6×6 minor of B(2) equals −4535420 |
| Novelty of the algorithm relative to the literature | **Not yet audited** |

---

## The idea of the algorithm

### 1. Burnside and a quadratic formula for the cycle count

A permutation σ of the n vertices with cycle type λ (m_k cycles of length k) fixes exactly 2^{c(λ)} graphs, where c(λ) is the number of orbits of σ on vertex pairs. By Burnside's lemma,

  g_n = Σ_{λ ⊢ n} 2^{c(λ)} / z_λ,  z_λ = Π_k k^{m_k} m_k!.

The starting point is a *spectral* form of c(λ). Write D_d = Σ_{d | k} m_k, the number of cycles whose length is divisible by d. Then

  2·c(λ) = Σ_d φ(d)·D_d² − D_1 + D_2.

So the exponent is a sum of squares of the D_d, and **each D_d only sees the parts divisible by d**.

### 2. Split the parts into three zones

Choose parameters 2 ≤ A ≤ U ≤ n and Y with U ≤ A·Y. Every part k of λ is:

* **small** (k ≤ A),
* **middle** (A < k ≤ U), or
* **huge** (k > U). A partition of n has fewer than n/U huge parts, so they can simply be enumerated.

### 3. Rough-part decoupling

Group the middle parts by their **Y-rough part** r(k), the product of the prime powers of k with primes > Y. Two middle parts in *different* groups have gcd ≤ U/(Y+1) < A (`rough_part_decoupling`). So for every d > A, the parts divisible by d all lie in a single group, and the squares D_d² for d > A **split into independent contributions, one per group**. Only the D_d with d ≤ A couple the groups together.

### 4. Dynamic programming over the groups

Process the groups one at a time. Keep a table indexed by the state (s, v): s is the total size used so far, and v_d = D_d for d ≤ A. Each group contributes its own weight, which includes its share of the d > A squares. The small parts are added last, and a closing term, which depends only on the state, accounts for the d ≤ A squares. There are at most (n+1)^{A+1} states, which is small when A ≈ √n/log²n.

### 5. Exact arithmetic

The weights 2^{c}/z_λ are rational. The algorithm runs the same DP modulo primes q > n, where every z_λ is invertible because it divides n!. Since n!·g_n ≤ 2^{n²}, the Chinese remainder theorem over enough such primes recovers n!·g_n exactly. The primes are explicit: all primes in (n, 2n³+3]. Their product exceeds 2^{n²} by an elementary central-binomial argument (4^m ≤ (2m+1)·C(2m,m) with m = n³, plus Kummer's bound on prime powers dividing C(2m,m)). So every modulus has O(log n) bits.

### 6. Why it is fast

With ℓ = ⌊log₂ n⌋, take A = ⌊√n⌋/ℓ², Y = ℓ⁴ and U = A·Y. The step count is a product of four kinds of cost, each 2^{O(√n/log n)}:

* **huge configurations:** ≤ (n+1)^{n/U};
* **DP table size:** ≤ (n+1)^{A+1};
* **rough groups (r > Y):** dividing each part by r turns a group into partitions of a number ≤ n/Y;
* **the smooth group (r = 1):** governed by Ψ(U, Y), the number of Y-smooth integers ≤ U. Rankin's method shows it is ≤ U^{9/10}.

---

## The paper ([paper/](paper/))

[`paper/unlabeled_graphs_2_o_sqrt_n.pdf`](paper/unlabeled_graphs_2_o_sqrt_n.pdf) (17 pages), *Counting Unlabeled Graphs in 2^{o(√n)} Time via Spectral GCD Diagonalization and Rough-Part Decoupling*, is the write-up of the algorithm, its correctness proof and the running-time and memory analysis. It covers the elementary 2^{O(√n/log n)} bound (Rankin), stated for bit operations and peak memory in a deterministic logarithmic-cost RAM model, and the sharper rate obtained from the Canfield–Erdős–Pomerance smooth-number estimate. Its Section 7 maps each result to the Lean theorems below and states exactly what the formalization does not cover.

The bit-cost and memory theorems, in the paper and in Lean, are proved for explicitly stated per-operation charges. The paper explains why a real balanced-BST implementation differs from these charges only by constant factors; see also Caveats.

## The Lean formalization ([GraphProof/](GraphProof/))

| File | What it proves |
|---|---|
| `Spectral.lean` | The spectral orbit formula 2c = Σ φ(d) D_d² − D_1 + D_2 |
| `RoughPart.lean` | Rough parts, rough-part decoupling, divisor isolation |
| `Factorization.lean` | The spectral sum splits into huge/middle/small and per-block pieces |
| `Order4.lean` | A closed formula for permutations with π⁴ = id (Theorem 3.6 of the source) |
| `Bridge.lean` | Burnside on vertex pairs: number of edge orbits of σ = c(cycle type of σ) |
| `GraphCount.lean` | Isomorphism classes = relabelling orbits; g_n · n! = Σ_σ 2^{c(σ)} |
| `CycleType.lean` | Grouping by cycle type: g_n = Σ_λ 2^{c(λ)}/z_λ (checked against A000088 for n ≤ 8) |
| `Algorithm.lean` | The zone/block decomposition: the algorithm's nested sum equals n!·g_n |
| `DP.lean` | Tables as finitely supported functions; the DP computes the nested sum |
| `Primes.lean` | The explicit CRT prime set `crtPrimes n` and the proof that its product exceeds 2^{n²} |
| `Modular.lean` | The same DP mod q, CRT reconstruction, the bound n!·g_n ≤ 2^{n²}, and unconditional CRT correctness with `crtPrimes` |
| `Runtime.lean` | The cost model `opCount` and the exact step-count bound; the executable DFS `enumMS` with its step bound; the log-cost RAM bit cost `totalBitCost` and memory `spaceBits` with polynomial bridges to `opCount` |
| `Rankin.lean` | Rankin's method: Ψ(x, y) ≤ x^σ ∏_{p≤y}(1−p^{−σ})⁻¹, and the polylogarithmic-range bound |
| `Asymptotic.lean` | The parameter choice; **ln opCount ≤ 23√n / ln n**, **ln totalBitCost ≤ 25√n / ln n** and **ln spaceBits ≤ 3√n / ln n** for large n, all 2^{o(√n)} |

### Building

Install [elan](https://github.com/leanprover/elan), then:

```bash
cd GraphProof
lake exe cache get   # download prebuilt Mathlib
lake build
```

The toolchain is `leanprover/lean4:v4.38.0-rc1` with the matching Mathlib release (pinned in `lake-manifest.json`). Run `#print axioms opCount_r2` (or any main theorem) to see that only the three standard axioms are used.

## The numerical verification ([verification/](verification/))

Seven Python test programs check every computable consequence of the source document (71 checks). Logs are in `verification/results/`.

```bash
pip install sympy mpmath
python verification/run_all.py
```

All checks pass except two in Test 5. Those two are deliberate: they are the counterexamples refuting Conjecture 2.4.

## Caveats

* **Model, not program:** the Lean DP is a mathematical model, with tables as finitely supported functions. The step from it to a concrete program is not formally verified.
* **Asymptotic only:** the speed-up is asymptotic. "For all large n" in the theorems is far from practical, and by the cost model the method beats direct partition enumeration only for n around 10¹⁰ and beyond.
* **Cost model:** the bit-cost theorems use an explicit logarithmic-cost RAM model (Cook–Reckhow; Aho–Hopcroft–Ullman) with balanced-BST tables. The multiset enumeration `enumMS` is executable Lean whose steps are counted. The per-operation bit charges (table lookups, modular arithmetic, sieve, CRT) are standard upper bounds written into the model, not measured from a running program.
* **Novelty:** the literature has not yet been checked for earlier sub-p(n) algorithms for g_n.

## License

The code and other files in this repository (the Lean formalization in `GraphProof/`, the Python suite in `verification/`, and the documentation) are licensed under the [Apache License 2.0](LICENSE).

The paper, [`paper/unlabeled_graphs_2_o_sqrt_n.pdf`](paper/unlabeled_graphs_2_o_sqrt_n.pdf), is licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/); see [`paper/LICENSE.md`](paper/LICENSE.md).
