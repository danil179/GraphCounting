import GraphProof.Spectral

/-!
Tier 1, item 4 of the Gemini verification blueprint: `order4_formula_correct` (Theorem 3.6).

`N_n^(4) = #{(π, G) : π⁴ = id, π ∈ Aut G} = ∑_{π⁴ = id} 2^{c(π)}`.
Grouping permutations by cycle type,
the permutations with `π⁴ = id` are exactly those whose cycle lengths lie in `{1, 2, 4}`, so

  `N_n^(4) = ∑_{m₁ + 2m₂ + 4m₄ = n} (n! / z) · 2^{c(m₁,m₂,m₄)}`,
  `z = m₁! · 2^{m₂} m₂! · 4^{m₄} m₄!`.

This file proves, from the definitions of `cClassical` in `Spectral.lean`:
* `cClassical_m124`: the exponent `c` of the cycle type `1^{m₁} 2^{m₂} 4^{m₄}` equals the document's
  `m₁(m₁−1)/2 + m₂² + 2m₄² + m₁m₂ + m₁m₄ + 2m₂m₄`;
* `z124_dvd_factorial`: every coefficient `n!/z` is an exact integer;
* `order4_formula_correct`: the document's `O(n²)`-term double sum over `(m₄, m₂)` equals the
  cycle-index (Burnside-over-cycle-types) sum.

Not done here (Tier 2, together with `hessenberg_cycle_index_det`): the bridge from the
cycle-type sum
to permutations, i.e. that a permutation of cycle type `λ` has `cClassical λ` orbits on unordered
pairs and that there are `n!/z_λ` such permutations.
-/

open Finset
open scoped Nat

namespace GraphProof

/-- Multiplicities of the cycle type `1^a 2^b 4^c`. -/
def m124 (a b c : ℕ) (k : ℕ) : ℕ :=
  if k = 1 then a else if k = 2 then b else if k = 4 then c else 0

theorem m124_eq_zero {a b c k : ℕ} (h1 : k ≠ 1) (h2 : k ≠ 2) (h4 : k ≠ 4) : m124 a b c k = 0 := by
  simp [m124, h1, h2, h4]

theorem diag_sum_m124 (N : ℕ) (hN : 4 ≤ N) (a b c : ℕ) :
    ∑ k ∈ Icc 1 N, (m124 a b c k * (k / 2) + (m124 a b c k).choose 2 * k) =
      a.choose 2 + (b + b.choose 2 * 2) + (c * 2 + c.choose 2 * 4) := by
  have hsub : ({1, 2, 4} : Finset ℕ) ⊆ Icc 1 N := by
    intro x hx
    simp only [mem_insert, mem_singleton] at hx
    simp only [mem_Icc]
    omega
  rw [← sum_subset hsub]
  · rw [sum_insert (by decide), sum_insert (by decide), sum_singleton]
    simp only [m124]
    norm_num
    ring
  · intro k _ hk
    simp only [mem_insert, mem_singleton, not_or] at hk
    simp [m124_eq_zero hk.1 hk.2.1 hk.2.2]

theorem offDiag_sum_m124 (N : ℕ) (hN : 4 ≤ N) (a b c : ℕ) :
    ∑ p ∈ offDiag N, m124 a b c p.1 * m124 a b c p.2 * Nat.gcd p.1 p.2 =
      a * b + a * c + 2 * (b * c) := by
  have hsub : ({(1, 2), (1, 4), (2, 4)} : Finset (ℕ × ℕ)) ⊆ offDiag N := by
    intro x hx
    simp only [mem_insert, mem_singleton] at hx
    simp only [offDiag, mem_filter, mem_product, mem_Icc]
    rcases hx with rfl | rfl | rfl <;> omega
  rw [← sum_subset hsub]
  · rw [sum_insert (by decide), sum_insert (by decide), sum_singleton]
    simp only [m124]
    norm_num
    ring
  · intro p hp hpn
    obtain ⟨x, y⟩ := p
    simp only [offDiag, mem_filter, mem_product, mem_Icc] at hp
    simp only [mem_insert, mem_singleton, not_or, Prod.mk.injEq] at hpn
    by_cases hx : x = 1 ∨ x = 2 ∨ x = 4
    · by_cases hy : y = 1 ∨ y = 2 ∨ y = 4
      · exfalso
        rcases hx with rfl | rfl | rfl <;> rcases hy with rfl | rfl | rfl <;> simp_all
      · push Not at hy
        simp [m124_eq_zero hy.1 hy.2.1 hy.2.2]
    · push Not at hx
      simp [m124_eq_zero hx.1 hx.2.1 hx.2.2]

/-- The exponent of the cycle type `1^a 2^b 4^c` (any bound `N ≥ 4`). -/
theorem cClassical_m124 (N : ℕ) (hN : 4 ≤ N) (a b c : ℕ) :
    cClassical N (m124 a b c) =
      a * (a - 1) / 2 + b ^ 2 + 2 * c ^ 2 + a * b + a * c + 2 * b * c := by
  rw [cClassical, diag_sum_m124 N hN, offDiag_sum_m124 N hN, ← Nat.choose_two_right]
  have hb := two_mul_choose_two_add b
  have hc := two_mul_choose_two_add c
  zify at hb hc ⊢
  linear_combination hb + 2 * hc

/-! ### Cycle types and coefficients -/

/-- Cycle types `(m₁, m₂, m₄)` of permutations of `[n]` with `π⁴ = id`. -/
def triples124 (n : ℕ) : Finset (ℕ × ℕ × ℕ) :=
  ((range (n + 1)) ×ˢ (range (n + 1)) ×ˢ (range (n + 1))).filter
    (fun t => t.1 + 2 * t.2.1 + 4 * t.2.2 = n)

/-- Centralizer order `z = m₁! · 2^{m₂} m₂! · 4^{m₄} m₄!`. -/
def z124 (t : ℕ × ℕ × ℕ) : ℕ :=
  t.1 ! * 2 ^ t.2.1 * t.2.1 ! * 4 ^ t.2.2 * t.2.2 !

theorem two_pow_mul_factorial_dvd (b : ℕ) : 2 ^ b * b ! ∣ (2 * b)! := by
  induction b with
  | zero => simp
  | succ b ih =>
    have e : 2 * (b + 1) = (2 * b + 1) + 1 := by ring
    rw [e, Nat.factorial_succ (2 * b + 1), pow_succ, Nat.factorial_succ b]
    have h : 2 ^ b * 2 * ((b + 1) * b !) = (2 * b + 1 + 1) * (2 ^ b * b !) := by ring
    rw [h]
    exact mul_dvd_mul_left _ (ih.trans (Nat.factorial_dvd_factorial (by omega)))

theorem four_pow_mul_factorial_dvd (c : ℕ) : 4 ^ c * c ! ∣ (4 * c)! := by
  induction c with
  | zero => simp
  | succ c ih =>
    have e : 4 * (c + 1) = (4 * c + 3) + 1 := by ring
    rw [e, Nat.factorial_succ (4 * c + 3), pow_succ, Nat.factorial_succ c]
    have h : 4 ^ c * 4 * ((c + 1) * c !) = (4 * c + 3 + 1) * (4 ^ c * c !) := by ring
    rw [h]
    exact mul_dvd_mul_left _ (ih.trans (Nat.factorial_dvd_factorial (by omega)))

/-- Every coefficient `n!/z` of the formula is an exact integer. -/
theorem z124_dvd_factorial {n : ℕ} {t : ℕ × ℕ × ℕ} (ht : t ∈ triples124 n) : z124 t ∣ n ! := by
  obtain ⟨a, b, c⟩ := t
  simp only [triples124, mem_filter, mem_product, mem_range] at ht
  have hn : n = a + 2 * b + 4 * c := ht.2.symm
  have h1 : a ! * (2 * b)! * (4 * c)! ∣ n ! := by
    rw [hn]
    exact (mul_dvd_mul_right (Nat.factorial_mul_factorial_dvd_factorial_add a (2 * b)) _).trans
      (Nat.factorial_mul_factorial_dvd_factorial_add (a + 2 * b) (4 * c))
  have h2 : z124 (a, b, c) = a ! * (2 ^ b * b !) * (4 ^ c * c !) := by
    unfold z124
    ring
  rw [h2]
  exact (mul_dvd_mul (mul_dvd_mul_left _ (two_pow_mul_factorial_dvd b))
    (four_pow_mul_factorial_dvd c)).trans h1

theorem coefficient_exact {n : ℕ} {t : ℕ × ℕ × ℕ} (ht : t ∈ triples124 n) :
    n ! / z124 t * z124 t = n ! :=
  Nat.div_mul_cancel (z124_dvd_factorial ht)

/-! ### The two sides of Theorem 3.6's formula -/

/-- Burnside over cycle types: `∑_{λ ⊢ n, parts ∈ {1,2,4}} (n!/z_λ) · 2^{c(λ)}`.
(`max n 4` is only a range bound for `cClassical`; any bound `≥ n` gives the same value.) -/
def N4cycleIndex (n : ℕ) : ℕ :=
  ∑ t ∈ triples124 n, n ! / z124 t * 2 ^ cClassical (max n 4) (m124 t.1 t.2.1 t.2.2)

/-- The document's `O(n²)`-term double sum over `(m₄, m₂)`, with `m₁ = n − 2m₂ − 4m₄`. -/
def N4doubleSum (n : ℕ) : ℕ :=
  ∑ m4 ∈ range (n / 4 + 1), ∑ m2 ∈ range ((n - 4 * m4) / 2 + 1),
    n ! / ((n - 2 * m2 - 4 * m4)! * 2 ^ m2 * m2 ! * 4 ^ m4 * m4 !) *
      2 ^ ((n - 2 * m2 - 4 * m4) * (n - 2 * m2 - 4 * m4 - 1) / 2 + m2 ^ 2 + 2 * m4 ^ 2 +
        (n - 2 * m2 - 4 * m4) * m2 + (n - 2 * m2 - 4 * m4) * m4 + 2 * m2 * m4)

/-- **Theorem 3.6, formula part (`order4_formula_correct`).** -/
theorem order4_formula_correct (n : ℕ) : N4doubleSum n = N4cycleIndex n := by
  unfold N4doubleSum N4cycleIndex
  set r : Finset (ℕ × ℕ) := ((range (n / 4 + 1)) ×ˢ (range (n / 2 + 1))).filter
    (fun p => 4 * p.1 + 2 * p.2 ≤ n) with hr
  have hmem : ∀ p : ℕ × ℕ,
      p ∈ r ↔ p.1 ∈ range (n / 4 + 1) ∧ p.2 ∈ range ((n - 4 * p.1) / 2 + 1) := by
    intro p
    simp only [hr, mem_filter, mem_product, mem_range]
    constructor <;> intro h <;> omega
  rw [← sum_finset_product' r (range (n / 4 + 1)) (fun c => range ((n - 4 * c) / 2 + 1)) hmem]
  refine sum_nbij' (fun p => (n - 2 * p.2 - 4 * p.1, p.2, p.1)) (fun t => (t.2.2, t.2.1))
    ?_ ?_ ?_ ?_ ?_
  · intro p hp
    simp only [hr, mem_filter, mem_product, mem_range] at hp ⊢
    simp only [triples124, mem_filter, mem_product, mem_range]
    omega
  · intro t ht
    simp only [triples124, mem_filter, mem_product, mem_range] at ht
    simp only [hr, mem_filter, mem_product, mem_range]
    omega
  · intro p _
    rfl
  · intro t ht
    simp only [triples124, mem_filter, mem_product, mem_range] at ht
    obtain ⟨a, b, c⟩ := t
    simp only at ht ⊢
    have : n - 2 * b - 4 * c = a := by omega
    rw [this]
  · intro p _
    rw [cClassical_m124 _ (le_max_right n 4)]
    rfl

/-! ### Sanity checks against Test 7 of the Python suite -/

example : N4doubleSum 1 = 1 := by decide
example : N4doubleSum 4 = 232 := by decide
example : N4doubleSum 5 = 3504 := by decide

end GraphProof
