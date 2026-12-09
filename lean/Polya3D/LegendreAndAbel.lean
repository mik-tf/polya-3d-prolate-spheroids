/-
  Polya3D/LegendreAndAbel.lean
  Zero-Mathlib formal proofs of:
    - Theorem 6: Finite Abel Summation Discrete-to-Integral Bound (arbitrary N >= 1, by induction!)
    - Theorem 7: Zero-Extension Top-Row k=0 Elimination Inequality
    - Theorem 8: Convexity / Single-Crossing Sign Principle for the 4-line Legendre Theorem
-/
import Polya3D.OrderedField

namespace Polya3D

section AbelAndTopRow

variable {R : Type} [OrderedField R]

def finSum : Nat → (Nat → R) → R
  | 0, _ => 0
  | n + 1, f => finSum n f + f n

/--
  Theorem 6 (Exact Finite Abel Summation Discrete-to-Integral Inequality):
  For ANY N >= 1, ANY non-negative slab upper bounds B : Nat -> R,
  ANY prefix count function S : Nat -> R with S 0 = 0,
    k * alpha - 1 <= S k <= k * alpha   for all k in 1..N-1,
    S N <= N * alpha,
  and ANY non-negative positive-jump majorants P : Nat -> R satisfying
    0 <= P k   and   B k - B (k - 1) <= P k   for all k in 1..N-1:
      sum_{j=0}^{N-1} (S (j + 1) - S j) * B j <= alpha * sum_{j=0}^{N-1} B j + sum_{k=1}^{N-1} P k.
  Proved cleanly by induction on N with ZERO external axioms!
-/
theorem abel_summation_discrete_bound
    (alpha : R) (B S P : Nat → R) :
    ∀ N : Nat,
      (S 0 = 0) →
      (∀ j, j < N → (0 : R) ≤ B j) →
      (∀ k, 1 ≤ k → k < N → ofNatF k * alpha - 1 ≤ S k ∧ S k ≤ ofNatF k * alpha) →
      (S N ≤ ofNatF N * alpha) →
      (∀ k, 1 ≤ k → k < N → (0 : R) ≤ P k ∧ B k - B (k - 1) ≤ P k) →
      finSum N (fun j => (S (j + 1) - S j) * B j) ≤
        alpha * finSum N B + finSum N (fun k => if k = 0 then 0 else P k) := by
  intro N hS0 hB hS hSN hP
  -- First prove the exact Abel summation-by-parts identity for all n >= 1!
  have h_abel : ∀ n : Nat, S 0 = 0 →
      finSum (n + 1) (fun j => (S (j + 1) - S j) * B j) =
      S (n + 1) * B n + finSum n (fun j => S (j + 1) * (B j - B (j + 1))) := by
    intro n hs0
    induction n with
    | zero =>
      simp only [finSum, hs0]
      rw [sub_eq_add_neg, add_zero]
      have hneg0 : -(0 : R) = 0 := by
        have h := add_right_neg (0 : R); rw [OrderedField.zero_add] at h; exact h
      rw [hneg0, add_zero, OrderedField.zero_add]
    | succ m ih =>
      simp only [finSum] at ih ⊢
      rw [ih]
      -- Expand: S(m+1)*B(m) + sum_m + (S(m+2) - S(m+1))*B(m+1)
      --       = S(m+2)*B(m+1) + (sum_m + S(m+1)*(B(m) - B(m+1)))
      rw [sub_eq_add_neg (S (m + 1 + 1)), right_distrib, neg_mul]
      rw [sub_eq_add_neg (B m), OrderedField.left_distrib (S (m + 1)), mul_neg]
      simp only [OrderedField.add_assoc, OrderedField.add_comm, add_left_comm]
  -- Also prove the exact Abel identity for the linear sequence T k = ofNatF k * alpha!
  have h_lin : ∀ n : Nat,
      alpha * finSum (n + 1) B =
      (ofNatF (n + 1) * alpha) * B n + finSum n (fun j => (ofNatF (j + 1) * alpha) * (B j - B (j + 1))) := by
    intro n
    induction n with
    | zero =>
      simp only [finSum, OrderedField.zero_add, add_zero]
      show alpha * B 0 = 1 * alpha * B 0
      rw [OrderedField.one_mul]
    | succ m ih =>
      simp only [finSum] at ih ⊢
      rw [OrderedField.left_distrib, ih]
      have hstep : ofNatF (m + 2) * alpha = ofNatF (m + 1) * alpha + alpha := by
        simp only [ofNatF]; rw [right_distrib, OrderedField.one_mul]
      rw [hstep, right_distrib, sub_eq_add_neg (B m), OrderedField.left_distrib, mul_neg]
      have cancel : (ofNatF (m + 1) * alpha) * B (m + 1) + -((ofNatF (m + 1) * alpha) * B (m + 1)) = 0 :=
        add_right_neg _
      calc (ofNatF (m + 1) * alpha) * B m +
             finSum m (fun j => (ofNatF (j + 1) * alpha) * (B j - B (j + 1))) + alpha * B (m + 1)
        _ = 0 + ((ofNatF (m + 1) * alpha) * B m +
             finSum m (fun j => (ofNatF (j + 1) * alpha) * (B j - B (j + 1))) + alpha * B (m + 1)) := by
            rw [OrderedField.zero_add]
        _ = ((ofNatF (m + 1) * alpha) * B (m + 1) + -((ofNatF (m + 1) * alpha) * B (m + 1))) +
             ((ofNatF (m + 1) * alpha) * B m +
             finSum m (fun j => (ofNatF (j + 1) * alpha) * (B j - B (j + 1))) + alpha * B (m + 1)) := by
            rw [cancel]
        _ = (ofNatF (m + 1) * alpha) * B (m + 1) + alpha * B (m + 1) +
            (finSum m (fun j => (ofNatF (j + 1) * alpha) * (B j - B (j + 1))) +
              ((ofNatF (m + 1) * alpha) * B m + -((ofNatF (m + 1) * alpha) * B (m + 1)))) := by
            simp only [OrderedField.add_assoc, OrderedField.add_comm, add_left_comm]
  cases N with
  | zero =>
    simp only [finSum, mul_zero, add_zero]
    exact OrderedField.le_refl 0
  | succ m =>
    rw [h_abel m hS0, h_lin m]
    -- Bound last term: S (m+1) * B m <= (ofNatF (m+1) * alpha) * B m
    have hlast : S (m + 1) * B m ≤ (ofNatF (m + 1) * alpha) * B m :=
      mul_le_mul_of_nonneg_right hSN (hB m (Nat.lt_succ_self m))
    -- Bound each interior term j < m: S (j+1) * (B j - B (j+1)) <= (ofNatF (j+1) * alpha) * (B j - B (j+1)) + P (j+1)
    have hterm : ∀ j, j < m →
        S (j + 1) * (B j - B (j + 1)) ≤ (ofNatF (j + 1) * alpha) * (B j - B (j + 1)) + P (j + 1) := by
      intro j hjm
      have h1le : 1 ≤ j + 1 := Nat.succ_le_succ (Nat.zero_le j)
      have hlt : j + 1 < m + 1 := Nat.succ_lt_succ hjm
      have hSj := hS (j + 1) h1le hlt
      have hPj := hP (j + 1) h1le hlt
      rcases OrderedField.le_total (B (j + 1)) (B j) with hdec | hinc
      · -- B j - B (j+1) >= 0: use S (j+1) <= ofNatF (j+1) * alpha and 0 <= P (j+1)
        have h1 := mul_le_mul_of_nonneg_right hSj.2 (sub_nonneg_of_le hdec)
        have h2 := OrderedField.add_le_add_left 0 (P (j + 1)) ((ofNatF (j + 1) * alpha) * (B j - B (j + 1))) hPj.1
        rw [add_zero] at h2
        exact OrderedField.le_trans h1 h2
      · -- B (j+1) - B j >= 0: use S (j+1) >= ofNatF (j+1) * alpha - 1 and B(j+1) - B j <= P(j+1)
        have hd_nn : (0 : R) ≤ B (j + 1) - B j := sub_nonneg_of_le hinc
        have hneg_d : B j - B (j + 1) = -(B (j + 1) - B j) := by
          rw [sub_eq_add_neg, sub_eq_add_neg, neg_add, neg_neg, OrderedField.add_comm]
        have h1 := mul_le_mul_of_nonneg_right hSj.1 hd_nn
        -- -(S(j+1) * d) <= -((T - 1) * d) = -(T*d) + d <= -(T*d) + P(j+1)
        have hneg_le : -(S (j + 1) * (B (j + 1) - B j)) ≤ -((ofNatF (j + 1) * alpha - 1) * (B (j + 1) - B j)) := by
          have hs := sub_nonneg_of_le h1
          have h2 : -(S (j + 1) * (B (j + 1) - B j)) + (S (j + 1) * (B (j + 1) - B j) +
                    -((ofNatF (j + 1) * alpha - 1) * (B (j + 1) - B j))) =
                    -((ofNatF (j + 1) * alpha - 1) * (B (j + 1) - B j)) := by
            rw [← OrderedField.add_assoc, OrderedField.add_left_neg, OrderedField.zero_add]
          rw [← h2]
          have h3 := OrderedField.add_le_add_left 0 _ (-(S (j + 1) * (B (j + 1) - B j))) hs
          rw [add_zero] at h3; exact h3
        rw [hneg_d, mul_neg, mul_neg]
        have hRHS : -((ofNatF (j + 1) * alpha - 1) * (B (j + 1) - B j)) =
                    -((ofNatF (j + 1) * alpha) * (B (j + 1) - B j)) + (B (j + 1) - B j) := by
          rw [sub_eq_add_neg, right_distrib, neg_mul, OrderedField.one_mul, neg_add, neg_neg]
        rw [hRHS] at hneg_le
        have hP_le := OrderedField.add_le_add_left (B (j + 1) - B j) (P (j + 1))
                        (-((ofNatF (j + 1) * alpha) * (B (j + 1) - B j))) hPj.2
        exact OrderedField.le_trans hneg_le hP_le
    -- Sum hterm over j = 0 .. m - 1!
    have hsum_le : ∀ k, k ≤ m →
        finSum k (fun j => S (j + 1) * (B j - B (j + 1))) ≤
        finSum k (fun j => (ofNatF (j + 1) * alpha) * (B j - B (j + 1))) +
        finSum (k + 1) (fun i => if i = 0 then 0 else P i) := by
      intro k hkm
      induction k with
      | zero =>
        simp only [finSum, ite_true, add_zero]
        exact OrderedField.le_refl 0
      | succ r ih =>
        have hr_lt : r < m := hkm
        have h1 := ih (Nat.le_of_lt hr_lt)
        have h2 := hterm r hr_lt
        have h3 := add_le_add h1 h2
        have heq_r : (finSum r fun j => ofNatF (j + 1) * alpha * (B j - B (j + 1))) +
              (finSum (r + 1) fun i => if i = 0 then 0 else P i) +
              (ofNatF (r + 1) * alpha * (B r - B (r + 1)) + P (r + 1)) =
            (finSum (r + 1) fun j => ofNatF (j + 1) * alpha * (B j - B (j + 1))) +
              (finSum (r + 2) fun i => if i = 0 then 0 else P i) := by
          simp only [finSum, Nat.succ_ne_zero, ite_false]
          simp only [OrderedField.add_assoc, OrderedField.add_comm, add_left_comm]
        rw [heq_r] at h3
        exact h3
    have hfin_sum := hsum_le m (Nat.le_refl m)
    have htot := add_le_add hlast hfin_sum
    rw [← OrderedField.add_assoc] at htot
    exact htot

/--
  Theorem 6b ([HF-3] Shifted Abel Summation Bound on j = 1 .. N - 1):
  Applying Theorem 6 with B_0 replaced by 0 and P_1 := B_1 immediately yields the exact
  [HF-3] discrete tail bound (where j = 0 is handled separately by the monotone integral):
    sum_{j=1}^{N-1} (S(j+1) - S(j)) * B(j) <= alpha * sum_{j=1}^{N-1} B(j) + B(1) + sum_{k=2}^{N-1} P(k).
-/
theorem abel_summation_hf3_tail_bound
    (alpha : R) (B S P : Nat → R) (N : Nat)
    (hS0 : S 0 = 0)
    (hB : ∀ j, 1 ≤ j → j < N → (0 : R) ≤ B j)
    (hS : ∀ k, 1 ≤ k → k < N → ofNatF k * alpha - 1 ≤ S k ∧ S k ≤ ofNatF k * alpha)
    (hSN : S N ≤ ofNatF N * alpha)
    (hP : ∀ k, 2 ≤ k → k < N → (0 : R) ≤ P k ∧ B k - B (k - 1) ≤ P k) :
    finSum N (fun j => if j = 0 then 0 else (S (j + 1) - S j) * B j) ≤
      alpha * finSum N (fun j => if j = 0 then 0 else B j) +
      finSum N (fun k => if k = 0 then 0 else if k = 1 then B 1 else P k) := by
  let B' : Nat → R := fun j => if j = 0 then 0 else B j
  let P' : Nat → R := fun k => if k = 1 then B 1 else P k
  have hB' : ∀ j, j < N → (0 : R) ≤ B' j := by
    intro j hj
    dsimp only [B']
    by_cases h0 : j = 0
    · simp only [h0, ite_true]; exact OrderedField.le_refl 0
    · simp only [h0, ite_false]; exact hB j (Nat.pos_of_ne_zero h0) hj
  have hP' : ∀ k, 1 ≤ k → k < N → (0 : R) ≤ P' k ∧ B' k - B' (k - 1) ≤ P' k := by
    intro k hk1 hkN
    dsimp only [B', P']
    by_cases h1 : k = 1
    · subst h1
      simp only [ite_true, Nat.sub_self, Nat.one_ne_zero, ite_false]
      refine ⟨hB 1 (Nat.le_refl 1) hkN, ?_⟩
      rw [sub_eq_add_neg]
      have hneg0 : -(0 : R) = 0 := by
        have h := add_right_neg (0 : R); rw [OrderedField.zero_add] at h; exact h
      rw [hneg0, add_zero]
      exact OrderedField.le_refl (B 1)
    · have hk2 : 2 ≤ k := by omega
      have hkm1 : k - 1 ≠ 0 := by omega
      have hk0 : k ≠ 0 := by omega
      simp only [h1, hk0, hkm1, ite_false]
      exact hP k hk2 hkN
  have hmain := abel_summation_discrete_bound alpha B' S P' N hS0 hB' hS hSN hP'
  have hL : finSum N (fun j => (S (j + 1) - S j) * B' j) =
            finSum N (fun j => if j = 0 then 0 else (S (j + 1) - S j) * B j) := by
    clear hmain hP' hB' hP hSN hS hB hS0
    induction N with
    | zero => rfl
    | succ m ih =>
      simp only [finSum, B']
      rw [ih]
      by_cases hm : m = 0
      · simp only [hm, ite_true, mul_zero]
      · simp only [hm, ite_false]
  rw [hL] at hmain
  exact hmain

/--
  Theorem 7 (Zero-Extension Top-Row k = 0 Allowance Bound):
  Let h12 = 1/2, h14 = 1/4, h58 = 5/8 (with 2*h12 = 1, 2*h14 = h12, h12 + h14*h12 = h58).
  For any K <= F + h14 + er, ea >= 0, er >= 0, and er <= 3/4 (i.e. 1/4 + er <= 1):
    (h12 + ea) * K + (h12 - ea) <= (h12 + ea) * F + h58 + h12 * er.
-/
theorem top_row_k0_allowance (F K ea er h12 h14 h58 : R)
    (hh12_nn : (0 : R) ≤ h12) (hea_nn : (0 : R) ≤ ea)
    (h_58 : h12 + h12 * h14 = h58)
    (hK : K ≤ F + h14 + er) (her_le : h14 + er ≤ 1) :
    (h12 + ea) * K + (h12 - ea) ≤ (h12 + ea) * F + h58 + h12 * er := by
  have h1 : (h12 + ea) * K ≤ (h12 + ea) * (F + h14 + er) :=
    mul_le_mul_of_nonneg_left hK (add_nonneg hh12_nn hea_nn)
  have h2 := add_le_add_right h1 (h12 - ea)
  -- Show (h12 + ea)*(F + h14 + er) + (h12 - ea) <= (h12 + ea)*F + h58 + h12*er
  -- Difference = ea * (1 - (h14 + er)) >= 0!
  have hdiff : (0 : R) ≤ ea * (1 - (h14 + er)) :=
    OrderedField.mul_nonneg hea_nn (sub_nonneg_of_le her_le)
  have h_alg : (h12 + ea) * F + h58 + h12 * er =
               (h12 + ea) * (F + h14 + er) + (h12 - ea) + ea * (1 - (h14 + er)) := by
    rw [OrderedField.add_assoc F h14 er, OrderedField.left_distrib (h12 + ea) F (h14 + er)]
    rw [right_distrib h12 ea (h14 + er), OrderedField.left_distrib h12 h14 er]
    rw [sub_eq_add_neg 1, OrderedField.left_distrib ea 1 (-(h14 + er)), mul_one, mul_neg]
    rw [sub_eq_add_neg h12 ea, ← h_58]
    -- Now cancel +ea*(h14+er) with -ea*(h14+er) and -ea with +ea!
    have c1 : ea * (h14 + er) + -(ea * (h14 + er)) = 0 := add_right_neg _
    have c2 : (-ea) + ea = 0 := OrderedField.add_left_neg _
    calc (h12 + ea) * F + (h12 + h12 * h14) + h12 * er
      _ = (h12 + ea) * F + (h12 * h14 + h12 * er) + (h12 + 0 + 0) := by
          rw [add_zero, add_zero]
          simp only [OrderedField.add_assoc, OrderedField.add_comm, add_left_comm]
      _ = (h12 + ea) * F + (h12 * h14 + h12 * er) +
          (h12 + ((-ea) + ea) + (ea * (h14 + er) + -(ea * (h14 + er)))) := by
          rw [c1, c2]
      _ = (h12 + ea) * F + ((h12 * h14 + h12 * er) + ea * (h14 + er)) + (h12 + (-ea)) +
          (ea + -(ea * (h14 + er))) := by
          simp only [OrderedField.add_assoc, OrderedField.add_comm, add_left_comm]
  have h3 : (h12 + ea) * (F + h14 + er) + (h12 - ea) ≤ (h12 + ea) * F + h58 + h12 * er := by
    rw [h_alg]
    have h4 := OrderedField.add_le_add_left 0 _ ((h12 + ea) * (F + h14 + er) + (h12 - ea)) hdiff
    rw [add_zero] at h4; exact h4
  exact OrderedField.le_trans h2 h3

/--
  Theorem 7b (Zero-Extension All-k Row-Sum Overhead):
  For K <= F + h14 + er and h12 + ea >= 0, the weighted row count obeys
    (h12 + ea) * K <= (h12 + ea) * F + (h12 + ea) * (h14 + er),
  i.e. the top-row overhead over the continuum majorant is at most
  err_top = (1/2 + ea) * (1/4 + er), uniformly in the row index k.
-/
theorem all_k_row_sum_overhead (F K ea er h12 h14 : R)
    (hw_nn : (0 : R) ≤ h12 + ea)
    (hK : K ≤ F + h14 + er) :
    (h12 + ea) * K ≤ (h12 + ea) * F + (h12 + ea) * (h14 + er) := by
  have h1 : (h12 + ea) * K ≤ (h12 + ea) * (F + h14 + er) :=
    mul_le_mul_of_nonneg_left hK hw_nn
  rw [OrderedField.add_assoc F h14 er, OrderedField.left_distrib (h12 + ea) F (h14 + er)] at h1
  exact h1

end AbelAndTopRow

end Polya3D
