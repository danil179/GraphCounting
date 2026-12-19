# GraphCounting

[![Lean build](https://github.com/danil179/GraphCounting/actions/workflows/lean_build.yml/badge.svg)](https://github.com/danil179/GraphCounting/actions/workflows/lean_build.yml)
[![License: Apache-2.0](https://img.shields.io/badge/code-Apache--2.0-blue.svg)](LICENSE)
[![Paper: CC BY 4.0](https://img.shields.io/badge/paper-CC%20BY%204.0-lightgrey.svg)](paper/LICENSE.md)

**Counting unlabeled graphs exactly in 2^o(√n) time, with machine-checked proofs in Lean 4.**

The number of simple graphs on n unlabeled vertices, g_n (OEIS [A000088](https://oeis.org/A000088): 1, 1, 2, 4, 11, 34, 156, 1044, …), is classically computed with the Pólya–Burnside formula, a sum over all p(n) integer partitions of n. Since p(n) = exp((π√(2/3) + o(1))√n), that takes 2^Θ(√n) time. This repository contains an exact algorithm that needs only 2^o(√n) time, a paper describing it, and a **Lean 4 + Mathlib formalization** proving both that the algorithm is correct and that it meets the time bound.

📄 [Paper (PDF)](paper/unlabeled_graphs_2_o_sqrt_n.pdf) · 🔍 [Verification report](VERIFICATION_REPORT.md) · 🧮 [Lean project](GraphProof/) · 🐍 [Python checks](verification/)

> **Provenance.** The algorithm, the first drafts of the paper and the original research notes they came from (the *source document*, not included here) were written by an AI model (Gemini). The independent verification was done with Claude: a Python/SymPy test suite plus the Lean formalization; see the [verification report](VERIFICATION_REPORT.md). The paper's text was then revised with Claude in response to that review. The paper has no human author.

---

## Main result

With $\ell = \lfloor \log_2 n \rfloor$ and the parameters $A = \lfloor \lfloor\sqrt n\rfloor / \ell^2 \rfloor$, $Y = \ell^4$, $U = AY$, the algorithm computes $g_n$ exactly, and for all sufficiently large $n$

```math
\ln(\text{bit operations}) \le \frac{25\sqrt n}{\ln n}, \qquad \ln(\text{bits of memory}) \le \frac{3\sqrt n}{\ln n},
```

in a deterministic logarithmic-cost RAM model with explicitly stated per-operation charges. So the running time and memory are $2^{O(\sqrt n/\log n)} = 2^{o(\sqrt n)}$. Correctness and both bounds are proved in Lean with no `sorry` and no axioms beyond Lean's standard three (`propext`, `Classical.choice`, `Quot.sound`).

The paper also proves, without formalization, the sharper rate $\exp\bigl(\sqrt n \cdot e^{-(1/4 - o(1))\sqrt{\ln n \thinspace \ln\ln n}}\bigr)$.

## Status at a glance

| Claim | Status |
|---|---|
| The algorithm outputs exactly $n!\thinspace g_n$ modulo each prime, and CRT recovers $g_n$ | **Proved in Lean** (`algValue_eq`, `dpValue_eq`, `dpValueK_zmod`, `crt_correct_of_crtPrimes`) |
| The primes in $(n, 2n^3+3]$ have product $> 2^{n^2}$ (elementary; no Bertrand, Chebyshev or PNT) | **Proved in Lean** (`prod_crtPrimes_gt`) |
| Step-count bound for the algorithm's cost model | **Proved in Lean** (`opCount_le`, `opCount_le_pow`) |
| $\ln(\text{steps}) \le 23\sqrt n/\ln n$ for large $n$, hence $2^{o(\sqrt n)}$ steps | **Proved in Lean** (`opCount_r2`, `opCount_subexp`) |
| Bit cost (all primes, sieve, CRT, division by $n!$): $\ln \le 25\sqrt n/\ln n$ | **Proved in Lean** (`totalBitCost_r2`, `totalBitCost_subexp`) |
| Peak memory: $\ln(\text{bits}) \le 3\sqrt n/\ln n$ | **Proved in Lean** (`spaceBits_r2`, `spaceBits_subexp`) |
| Smooth-number bound $\Psi(x, (\ln x)^a) \le x^{1-1/a+\varepsilon}$ | **Proved in Lean** by Rankin's method (`psi_polylog_upper`) |
| Sharper rate $\exp\bigl(\sqrt n \cdot e^{-(1/4-o(1))\sqrt{\ln n\thinspace \ln\ln n}}\bigr)$ | Proved in the paper from the Canfield–Erdős–Pomerance estimate; **not formalized** |
| Novelty relative to the literature | **Preliminary search (Dec 2026): no earlier algorithm for $g_n$ faster than $p(n)$ found.** The totient identity is classical; the decoupling DP and the $2^{o(\sqrt n)}$ bound appear new. Not yet reviewed by a specialist. |

## How the algorithm works

**1. Burnside, and a sum of squares.** A permutation of the vertices with cycle type $\lambda$ ($m_k$ cycles of length $k$) fixes exactly $2^{c(\lambda)}$ graphs, where $c(\lambda)$ is its number of orbits on vertex pairs. By Burnside's lemma

```math
g_n = \sum_{\lambda \vdash n} \frac{2^{c(\lambda)}}{z_\lambda}, \qquad z_\lambda = \prod_k k^{m_k}\thinspace m_k!.
```

Let $D_d = \sum_{d \mid k} m_k$ be the number of cycles whose length is divisible by $d$. Then

```math
2\thinspace c(\lambda) = \sum_{d} \varphi(d)\thinspace D_d^2 - D_1 + D_2 ,
```

so the exponent is a sum of squares, and each $D_d$ only sees the cycle lengths divisible by $d$. This identity is classical (it follows from Gauss's $`\gcd(j,k) = \sum_{d \mid \gcd(j,k)} \varphi(d)`$); what is new here is using it to decouple the cycle lengths.

**2. Three zones.** Choose $2 \le A \le U \le n$ and $Y$ with $U \le AY$. Each part $k$ of $\lambda$ is *small* ($k \le A$), *middle* ($A < k \le U$) or *huge* ($k > U$). There are fewer than $n/U$ huge parts, so the huge parts are simply enumerated in an outer loop.

**3. Rough-part decoupling.** Group the middle parts by their $Y$-rough part (the product of the prime powers of $k$ for primes $> Y$). Two middle parts in different groups have $\gcd \le U/(Y+1) < A$ (`rough_part_decoupling`). So once the huge parts are fixed, every square $D_d^2$ with $d > A$ splits into independent contributions, one per group; only the $D_d$ with $d \le A$ couple the groups.

**4. Dynamic programming.** Process the groups one at a time, keeping a table indexed by the state $(s, D_1, \dots, D_A)$, where $s$ is the total size used so far. Each group contributes its own weight; the small parts come last, and a closing factor that depends only on the state accounts for the squares with $d \le A$. There are at most $(n+1)^{A+1}$ states.

**5. Exact arithmetic.** The DP runs modulo every prime $q \in (n, 2n^3+3]$. Each $z_\lambda$ divides $n!$, so it is invertible mod $q$. Since $n!\thinspace g_n \le 2^{n^2}$ and the product of these primes exceeds $2^{n^2}$ (by an elementary central-binomial argument with Kummer's theorem), the Chinese remainder theorem recovers $n!\thinspace g_n$ exactly.

**6. Why it is fast.** With the parameters of the main result, each cost is $2^{O(\sqrt n/\log n)}$:

* huge-part configurations: at most $(n+1)^{n/U}$;
* DP table size: at most $(n+1)^{A+1}$;
* groups with rough part $r > Y$: dividing each part by $r$ turns them into partitions of numbers $\le n/Y$;
* the smooth group ($r = 1$): controlled by $\Psi(U, Y)$, the number of $Y$-smooth integers up to $U$, which Rankin's method bounds by $U^{9/10}$.

## Repository contents

| Path | Contents |
|---|---|
| [`paper/unlabeled_graphs_2_o_sqrt_n.pdf`](paper/unlabeled_graphs_2_o_sqrt_n.pdf) | The paper (17 pages) |
| [`GraphProof/`](GraphProof/) | Lean 4 + Mathlib project (its build also checks `extras/lean/`) |
| [`verification/`](verification/) | Python/SymPy tests of the paper's algorithm, and their logs |
| [`extras/`](extras/) | Side results from the source document that the paper does not use (one Lean file, five Python tests) |
| [`VERIFICATION_REPORT.md`](VERIFICATION_REPORT.md) | Full verification report (Python and Lean) |
| [`docs/`](docs/) | Source of the project website, [danil179.github.io/GraphCounting](https://danil179.github.io/GraphCounting/) |
| [`.github/workflows/lean_build.yml`](.github/workflows/lean_build.yml) | CI: builds the Lean project on every push |
| [`LICENSE`](LICENSE), [`paper/LICENSE.md`](paper/LICENSE.md) | Apache-2.0 for code, CC BY 4.0 for the paper |

### The paper

The paper, *Counting Unlabeled Graphs in* $`2^{o(\sqrt n)}`$ *Time via Spectral GCD Diagonalization and Rough-Part Decoupling*, presents the algorithm, its correctness proof, and the time and memory analysis in a deterministic logarithmic-cost RAM model, plus the sharper (unformalized) rate. Section 7 maps each result to the Lean theorems and states exactly what the formalization does not cover.

### The Lean formalization

| File | What it proves |
|---|---|
| `Spectral.lean` | The sum-of-squares formula $2c = \sum_d \varphi(d) D_d^2 - D_1 + D_2$ |
| `RoughPart.lean` | Rough parts, rough-part decoupling, divisor isolation |
| `Factorization.lean` | The spectral sum splits into huge, middle-block and small pieces |
| `Bridge.lean` | Burnside on vertex pairs: the number of edge orbits of $\sigma$ equals $c$ of its cycle type |
| `GraphCount.lean` | Isomorphism classes of Mathlib `SimpleGraph`s are relabelling orbits; $g_n \cdot n! = \sum_\sigma 2^{c(\sigma)}$ |
| `CycleType.lean` | Grouping by cycle type: $g_n = \sum_\lambda 2^{c(\lambda)}/z_\lambda$ (checked against A000088 for $n \le 8$) |
| `Algorithm.lean` | The zone and block decomposition: the algorithm's nested sum equals $n!\thinspace g_n$ |
| `DP.lean` | Tables as finitely supported functions; the DP computes the nested sum |
| `Primes.lean` | The explicit CRT prime set `crtPrimes n` and the bound on its product |
| `Modular.lean` | The DP mod $q$, the bound $n!\thinspace g_n \le 2^{n^2}$, and CRT correctness |
| `Runtime.lean` | The cost model `opCount`; the executable multiset enumerator `enumMS` and its step bound; the bit cost `totalBitCost` and memory `spaceBits` |
| `Rankin.lean` | Rankin's method: $\Psi(x, y) \le x^\sigma \prod_{p \le y} (1 - p^{-\sigma})^{-1}$, and the polylogarithmic-range bound |
| `Asymptotic.lean` | The parameter choice and the final bounds on `opCount`, `totalBitCost` and `spaceBits` |

**Building.** Install [elan](https://github.com/leanprover/elan), then:

```bash
cd GraphProof
lake exe cache get   # download prebuilt Mathlib
lake build
```

The toolchain is `leanprover/lean4:v4.38.0-rc1`, with Mathlib pinned in `lake-manifest.json`.

**Checking the axioms.** From `GraphProof/`, create a file `Check.lean`:

```lean
import GraphProof
#print axioms GraphProof.totalBitCost_r2
#print axioms GraphProof.AlgParams.crt_correct_of_crtPrimes
```

and run `lake env lean Check.lean`. Each theorem should report only `[propext, Classical.choice, Quot.sound]`.

### The Python checks

Two test programs check the paper's algorithm:

* **Test 1** (`test1_orbits.py`): the sum-of-squares formula for $c(\lambda)$, against the classical formula and brute-force orbit counting.
* **Test 3** (`test3_algorithm.py`): the rough-part decoupling lemmas, and an implementation of the algorithm (DP and CRT) that reproduces OEIS A000088.

```bash
pip install sympy mpmath
python verification/test1_orbits.py
python verification/test3_algorithm.py
```

`python verification/run_all.py` runs both and writes the logs to [`verification/results/`](verification/results/). Tests of other claims from the source document are in [`extras/`](extras/).

## Caveats

* **Asymptotic only.** "For all sufficiently large n" in the theorems is far from practical. By the paper's cost estimates, the method beats direct partition enumeration only from about $n \approx 10^{10}$; for realistic $n$, the classical formula is much faster.
* **A model, not a program.** In Lean the DP is a mathematical model, with tables as finitely supported functions. The multiset enumerator `enumMS` is executable Lean whose steps are counted, but the full algorithm is not compiled and run from Lean.
* **Stated cost charges.** The bit-cost and memory theorems use an explicit logarithmic-cost RAM model (Cook–Reckhow; Aho–Hopcroft–Ullman) with balanced binary search trees. The per-operation charges are written into the model, not measured. The paper explains why a real implementation differs from them only by constant factors.
* **Novelty.** A preliminary literature search found no earlier algorithm for $g_n$ faster than summing over all $p(n)$ partitions. It covered the OEIS A000088 programs and formulas, classical graphical enumeration, Pak's surveys on Wilf's question, and recent preprints on restricted classes. The closest related work, [Zhu (arXiv:2612.23890)](https://arxiv.org/abs/2612.23890), beats $p(n)$ for connected bounded-degree graphs by discarding most cycle types, which is not possible for all graphs. The search was not exhaustive (MathOverflow and some 1970s reports were not read), and no specialist has reviewed it yet.

## License

The code and other files in this repository (the Lean formalization, the Python suite and the documentation) are licensed under the [Apache License 2.0](LICENSE). The paper is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); see [`paper/LICENSE.md`](paper/LICENSE.md).
