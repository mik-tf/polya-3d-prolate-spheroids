/-
  Polya3D/SchwarzianSOS.lean
  Zero-Mathlib formal proofs of the exact sum-of-squares Schwarzian, turning-point,
  and forbidden-zone algebraic theorems underlying Theorems A and B for 3D prolate spheroids.
-/
import Polya3D.OrderedField

namespace Polya3D

section Schwarzian

variable {R : Type} [OrderedField R]

private def two : R := 1 + 1
private def four : R := two + two
private def five : R := four + 1
private def nine : R := four + five
private def fourteen : R := nine + five

private theorem two_pos : (0 : R) < two := add_pos zero_lt_one zero_lt_one
private theorem four_pos : (0 : R) < four := add_pos two_pos two_pos
private theorem five_pos : (0 : R) < five := add_pos four_pos zero_lt_one
private theorem nine_pos : (0 : R) < nine := add_pos four_pos five_pos

/--
  Theorem 1 (Radial Sum-of-Squares Schwarzian Core, Theorem A):
  For p = s + 1 > 1, s > 0, and A < p^2:
    -((p^2 - A)^2 + 4 * s * A^2) < 0.
-/
theorem radial_schwarzian_sos_neg (s p A : R)
    (hs : (0 : R) < s) (hpA : A < p * p) :
    -((p * p - A) * (p * p - A) + four * s * (A * A)) < (0 : R) := by
  have h1 : (0 : R) < p * p - A := sub_pos_of_lt hpA
  have hsq1 : (0 : R) < (p * p - A) * (p * p - A) := mul_pos h1 h1
  have hsqA : (0 : R) ≤ A * A := sq_nonneg A
  have h4s : (0 : R) ≤ four * s := le_of_lt (mul_pos four_pos hs)
  have h2 : (0 : R) ≤ four * s * (A * A) := OrderedField.mul_nonneg h4s hsqA
  have hpos : (0 : R) < (p * p - A) * (p * p - A) + four * s * (A * A) :=
    add_pos_of_pos_of_nonneg hsq1 h2
  exact neg_lt_zero_of_pos hpos

/--
  Theorem 2 (Universal c-Independent Turning-Point Algebraic Bound, Theorem A):
  Formalizes the key inequality nu2 * (s + 1) <= s^2 + nu2 for 0 <= nu2 <= s.
  Combined with the radial turning-point equation (Theorem 2a), this yields both
    q_1 = 2*c^2*(s_*^2 + nu^2)*sqrt(1 + s_*) >= 2*m^2  (dropping s_*^2 >= 0, sqrt(1 + s_*) >= 1)
  and the radial rate bound epsilon^3 = 4*(1 + s_*)/(c^2*(s_*^2 + nu^2)) <= 4/m^2
  uniformly for ALL c > 0 and e in (0, 1).
-/
theorem radial_turning_point_q1_lb (s nu2 : R)
    (hnu : (0 : R) ≤ nu2) (hs : nu2 ≤ s) :
    nu2 * (s + 1) ≤ s * s + nu2 := by
  have hs0 : (0 : R) ≤ s := OrderedField.le_trans hnu hs
  have hdiff : (0 : R) ≤ s - nu2 := sub_nonneg_of_le hs
  have hprod : (0 : R) ≤ s * (s - nu2) := OrderedField.mul_nonneg hs0 hdiff
  have hid : s * s + nu2 - nu2 * (s + 1) = s * (s - nu2) := by
    rw [OrderedField.left_distrib nu2 s 1, mul_one, sub_eq_add_neg, neg_add]
    rw [sub_eq_add_neg, OrderedField.left_distrib s s (-nu2), mul_neg, OrderedField.mul_comm nu2 s]
    rw [OrderedField.add_assoc (s * s) nu2 (-(s * nu2) + (-nu2))]
    rw [OrderedField.add_comm (-(s * nu2)) (-nu2)]
    rw [← OrderedField.add_assoc nu2 (-nu2) (-(s * nu2)), add_right_neg, OrderedField.zero_add]
  exact le_of_sub_nonneg (hid ▸ hprod)

/--
  Theorem 2a (Discharge of nu^2 <= s_* from the Radial Turning-Point Equation):
  If s > 0 satisfies the radial turning-point equation s*(s + 1) = u*s + nu2 with nu2 <= u,
  then nu2 <= s.
-/
theorem radial_turning_point_ge_nu2 (s u nu2 : R)
    (hs_pos : (0 : R) < s) (hu : nu2 ≤ u) (heq : s * (s + 1) = u * s + nu2) :
    nu2 ≤ s := by
  have hs1_pos : (0 : R) < s + 1 := add_pos hs_pos zero_lt_one
  have hprod_eq : (s - nu2) * (s + 1) = (u - nu2) * s := by
    rw [sub_eq_add_neg, right_distrib, heq, neg_mul, OrderedField.left_distrib nu2 s 1, mul_one, neg_add]
    rw [sub_eq_add_neg u nu2, right_distrib, neg_mul, OrderedField.mul_comm nu2 s]
    calc u * s + nu2 + (-(s * nu2) + -nu2)
      _ = u * s + -(s * nu2) + (nu2 + -nu2) := by
          simp only [OrderedField.add_assoc, OrderedField.add_comm, add_left_comm]
      _ = u * s + -(s * nu2) := by rw [add_right_neg, add_zero]
      _ = u * s + -(nu2 * s) := by rw [OrderedField.mul_comm s nu2]
      _ = u * s + -(s * nu2) := by rw [OrderedField.mul_comm nu2 s]
  have hrhs_nn : (0 : R) ≤ (u - nu2) * s :=
    OrderedField.mul_nonneg (sub_nonneg_of_le hu) (le_of_lt hs_pos)
  have hlhs_nn : (0 : R) ≤ (s - nu2) * (s + 1) := hprod_eq.symm ▸ hrhs_nn
  have hmul := OrderedField.mul_nonneg hlhs_nn (le_of_lt (inv_pos hs1_pos))
  rw [OrderedField.mul_assoc, OrderedField.mul_inv_cancel (s + 1) (ne_zero_of_pos hs1_pos), mul_one] at hmul
  exact le_of_sub_nonneg hmul

/--
  Theorem 2b (Universal c-Independent Turning-Point Slope Identity from Equation, Theorem A):
  Directly from s > 0, 0 <= nu2 <= u, and s*(s + 1) = u*s + nu2:
    nu2 * (s + 1) <= s * s + nu2.
-/
theorem radial_turning_point_q1_from_eq (s u nu2 : R)
    (hs_pos : (0 : R) < s) (hnu : (0 : R) ≤ nu2) (hu : nu2 ≤ u) (heq : s * (s + 1) = u * s + nu2) :
    nu2 * (s + 1) ≤ s * s + nu2 :=
  radial_turning_point_q1_lb s nu2 hnu (radial_turning_point_ge_nu2 s u nu2 hs_pos hu heq)

/--
  Theorem 3 (Forbidden-Zone Universal Factor Bound, Theorem A):
  For s >= 0, b >= 0, and 0 <= x <= 1:
    x * (s + b) * (s * x + 1) <= (s * x + b) * (s + 1).
  Proof uses the exact decomposition:
    (s*x + b)*(s + 1) = x*(s + b)*(s*x + 1) + (1 - x)*(s*s*x + b*s*(1 + x) + b).
-/
theorem radial_forbidden_factor_ge (s b x : R)
    (hs : (0 : R) ≤ s) (hb : (0 : R) ≤ b) (hx0 : (0 : R) ≤ x) (hx1 : x ≤ 1) :
    x * (s + b) * (s * x + 1) ≤ (s * x + b) * (s + 1) := by
  have h1mx : (0 : R) ≤ 1 - x := sub_nonneg_of_le hx1
  have hx2 : x * x ≤ 1 := by
    have h1 := mul_le_mul_of_nonneg_left hx1 hx0
    rw [mul_one] at h1
    exact OrderedField.le_trans h1 hx1
  have t1 : s * s * (x * x) ≤ s * s * x := by
    have hxx : x * x ≤ x := by
      have h := mul_le_mul_of_nonneg_left hx1 hx0
      rw [mul_one] at h; exact h
    exact mul_le_mul_of_nonneg_left hxx (OrderedField.mul_nonneg hs hs)
  have t2 : b * s * (x * x) ≤ b * s := by
    have h := mul_le_mul_of_nonneg_left hx2 (OrderedField.mul_nonneg hb hs)
    rw [mul_one] at h; exact h
  have t3 : b * x ≤ b := by
    have h := mul_le_mul_of_nonneg_left hx1 hb
    rw [mul_one] at h; exact h
  have hsum := add_le_add (add_le_add (add_le_add t1 (OrderedField.le_refl (s * x))) t2) t3
  have hL : x * (s + b) * (s * x + 1) = ((s * s * (x * x) + s * x) + b * s * (x * x)) + b * x := by
    rw [OrderedField.left_distrib x s b, right_distrib, OrderedField.left_distrib (x * s),
        OrderedField.left_distrib (x * b), mul_one, mul_one]
    have e1 : x * s * (s * x) = s * s * (x * x) := by
      simp only [OrderedField.mul_comm, mul_left_comm]
    have e2 : x * s = s * x := OrderedField.mul_comm x s
    have e3 : x * b * (s * x) = b * s * (x * x) := by
      simp only [OrderedField.mul_comm, mul_left_comm]
    have e4 : x * b = b * x := OrderedField.mul_comm x b
    rw [e1, e2, e3, e4, ← OrderedField.add_assoc]
  have hR : (s * x + b) * (s + 1) = ((s * s * x + s * x) + b * s) + b := by
    rw [right_distrib, OrderedField.left_distrib (s * x), OrderedField.left_distrib b, mul_one, mul_one]
    rw [OrderedField.mul_comm (s * x) s, ← OrderedField.mul_assoc s s x, ← OrderedField.add_assoc]
  rw [hL, hR]
  exact hsum

/--
  Theorem 4 (Angular Sum-of-Squares Schwarzian Core, Theorem B):
  For ALL a > 0 and ALL t in [0, 1):
    a^2 * (2 - t) + 2 * a * (1 - t) * (1 - 2*t) + 5 * t * (1 - t)^2 > 0.
  Hence the angular Schwarzian numerator 4*Q*Q_{xx} - 5*Q_x^2 is strictly negative
  everywhere on the oscillatory region t in [0, t_*).
-/
theorem angular_schwarzian_sos_pos (a t : R)
    (ha : (0 : R) < a) (ht0 : (0 : R) ≤ t) (ht1 : t < 1) :
    (0 : R) < a * a * (two - t) + two * a * (1 - t) * (1 - two * t) + five * t * ((1 - t) * (1 - t)) := by
  have h1mt : (0 : R) < 1 - t := sub_pos_of_lt ht1
  have h2mt : (0 : R) < two - t := by
    have h : two - t = 1 + (1 - t) := by
      unfold two; rw [sub_eq_add_neg, OrderedField.add_assoc, ← sub_eq_add_neg]
    rw [h]; exact add_pos zero_lt_one h1mt
  rcases OrderedField.le_total (two * t) 1 with hle | hge
  · -- Case 1: t <= 1/2 -> all three terms are >= 0 and first term is strictly > 0!
    have ht1_pos : (0 : R) < a * a * (two - t) := mul_pos (mul_pos ha ha) h2mt
    have h1m2t : (0 : R) ≤ 1 - two * t := sub_nonneg_of_le hle
    have ht2_nn : (0 : R) ≤ two * a * (1 - t) * (1 - two * t) :=
      OrderedField.mul_nonneg
        (OrderedField.mul_nonneg (le_of_lt (mul_pos two_pos ha)) (le_of_lt h1mt)) h1m2t
    have ht3_nn : (0 : R) ≤ five * t * ((1 - t) * (1 - t)) :=
      OrderedField.mul_nonneg
        (OrderedField.mul_nonneg (le_of_lt five_pos) ht0) (sq_nonneg (1 - t))
    exact add_pos_of_pos_of_nonneg (add_pos_of_pos_of_nonneg ht1_pos ht2_nn) ht3_nn
  · -- Case 2: 1/2 <= t < 1 -> multiply by (2 - t) > 0 and complete the square!
    -- (2 - t) * Expr = (a*(2 - t) + (1 - t)*(1 - 2*t))^2 + (1 - t)^2 * (9*t*(1 - t) + (5*t - 1)) > 0!
    let expr := a * a * (two - t) + two * a * (1 - t) * (1 - two * t) + five * t * ((1 - t) * (1 - t))
    let u := a * (two - t)
    let v := (1 - t) * (1 - two * t)
    -- Step 2a: show 9*t*(1 - t) + (5*t - 1) > 0 for 2*t >= 1, t < 1
    have h5t1 : (0 : R) < five * t - 1 := by
      have h2t : (1 : R) ≤ two * t := hge
      have hsum : two * t + two * t ≤ five * t := by
        have h45 : (four : R) ≤ five := by
          unfold five
          have h := OrderedField.add_le_add_left (0 : R) 1 four (le_of_lt zero_lt_one)
          rw [add_zero] at h; exact h
        have h4t : four * t = two * t + two * t := by unfold four; rw [right_distrib]
        rw [← h4t]; exact mul_le_mul_of_nonneg_right h45 ht0
      have h12 : (1 : R) < two := by
        have h := add_lt_add_left (zero_lt_one (R := R)) (1 : R); rw [add_zero] at h; exact h
      have h2le : two ≤ two * t + two * t := by unfold two; exact add_le_add h2t h2t
      exact sub_pos_of_lt (lt_of_lt_of_le h12 (OrderedField.le_trans h2le hsum))
    have h9pos : (0 : R) ≤ nine * t * (1 - t) :=
      OrderedField.mul_nonneg (OrderedField.mul_nonneg (le_of_lt nine_pos) ht0) (le_of_lt h1mt)
    have hpoly_pos : (0 : R) < nine * t * (1 - t) + (five * t - 1) :=
      add_pos_of_nonneg_of_pos h9pos h5t1
    -- Step 2b: verify algebraic identity (2 - t)*5*t - (1 - 2*t)^2 = 9*t*(1 - t) + (5*t - 1)
    -- Wait: check! (2 - t)*5*t - (1 - 4*t + 4*t^2) = 10*t - 5*t^2 - 1 + 4*t - 4*t^2 = -9*t^2 + 14*t - 1
    -- AND 9*t*(1 - t) + (5*t - 1) = 9*t - 9*t^2 + 5*t - 1 = -9*t^2 + 14*t - 1! EXACT!!
    -- Verify the completing-the-square identity cleanly by direct expansion!
    have hdisc : (two - t) * (five * t) = (1 - two * t) * (1 - two * t) + (nine * t * (1 - t) + (five * t - 1)) := by
      -- Prove via: both sides equal 14*t - 9*t^2 - 1 + (1 - 4*t + 4*t^2) ... let's expand both sides to linear combo of 1, t, t^2!
      -- Even cleaner: write both in terms of t and t*t!
      have lhs_eq : (two - t) * (five * t) = (five + five) * t + -(five * (t * t)) := by
        unfold two
        rw [sub_eq_add_neg, right_distrib, right_distrib, OrderedField.one_mul, neg_mul,
            ← right_distrib, OrderedField.mul_comm t (five * t), OrderedField.mul_assoc five t t]
      have sq_eq : (1 - two * t) * (1 - two * t) = 1 + -(four * t) + four * (t * t) := by
        rw [sub_eq_add_neg, right_distrib, OrderedField.left_distrib 1, OrderedField.left_distrib (-(two * t)),
            OrderedField.one_mul, OrderedField.one_mul, mul_one, mul_neg, neg_mul, neg_neg]
        have h4 : two * t + two * t = four * t := by unfold four; rw [right_distrib]
        have h4t2 : two * t * (two * t) = four * (t * t) := by
          have ht22 : two * two = (four : R) := by unfold four two; rw [OrderedField.left_distrib, mul_one]
          calc two * t * (two * t) = (two * two) * (t * t) := by simp only [OrderedField.mul_assoc, OrderedField.mul_comm, mul_left_comm]
            _ = four * (t * t) := by rw [ht22]
        rw [h4t2, OrderedField.add_assoc 1 (-(two * t)), ← OrderedField.add_assoc (-(two * t)) (-(two * t)),
            ← neg_add, h4, ← OrderedField.add_assoc]
      have n9_eq : nine * t * (1 - t) = nine * t + -(nine * (t * t)) := by
        rw [sub_eq_add_neg, OrderedField.left_distrib, mul_one, mul_neg, OrderedField.mul_assoc nine t t]
      rw [lhs_eq, sq_eq, n9_eq]
      -- Now combine coefficients of 1, t, t*t!
      -- RHS = (1 + -(4*t) + 4*t^2) + ((9*t + -(9*t^2)) + (5*t + -1))
      -- Coeff of 1: 1 + (-1) = 0
      -- Coeff of t: -4 + 9 + 5 = 10 = 5 + 5
      -- Coeff of t^2: 4 + (-9) = -5!
      have h10 : -(four * t) + nine * t = five * t := by
        unfold nine; rw [right_distrib, ← OrderedField.add_assoc, OrderedField.add_left_neg, OrderedField.zero_add]
      have hm5 : four * (t * t) + -(nine * (t * t)) = -(five * (t * t)) := by
        unfold nine; rw [right_distrib, neg_add, ← OrderedField.add_assoc, add_right_neg, OrderedField.zero_add]
      -- Reassociate RHS cleanly
      calc (five + five) * t + -(five * (t * t))
        _ = (five * t + five * t) + (four * (t * t) + -(nine * (t * t))) := by rw [right_distrib, hm5]
        _ = ((-(four * t) + nine * t) + five * t) + (four * (t * t) + -(nine * (t * t))) := by rw [h10]
        _ = (1 + (-1)) + (((-(four * t) + nine * t) + five * t) + (four * (t * t) + -(nine * (t * t)))) := by
            rw [add_right_neg, OrderedField.zero_add]
        _ = (1 + -(four * t) + four * (t * t)) + ((nine * t + -(nine * (t * t))) + (five * t - 1)) := by
            rw [sub_eq_add_neg]
            simp only [OrderedField.add_assoc, OrderedField.add_comm, add_left_comm]
    -- Step 2c: (2 - t) * expr = (u + v)^2 + (1 - t)^2 * (9*t*(1 - t) + (5*t - 1)) > 0!
    have hprod_eq : (two - t) * expr = (u + v) * (u + v) + ((1 - t) * (1 - t)) * (nine * t * (1 - t) + (five * t - 1)) := by
      dsimp only [expr, u, v]
      rw [OrderedField.left_distrib (two - t), OrderedField.left_distrib (two - t)]
      have p1 : (two - t) * (a * a * (two - t)) = (a * (two - t)) * (a * (two - t)) := by
        simp only [OrderedField.mul_assoc, OrderedField.mul_comm, mul_left_comm]
      have p2 : (two - t) * (two * a * (1 - t) * (1 - two * t)) =
                (a * (two - t)) * ((1 - t) * (1 - two * t)) + ((1 - t) * (1 - two * t)) * (a * (two - t)) := by
        have ht : two * a = a + a := by unfold two; rw [right_distrib, OrderedField.one_mul]
        rw [ht, right_distrib, right_distrib, OrderedField.left_distrib (two - t)]
        congr 1 <;> simp only [OrderedField.mul_assoc, OrderedField.mul_comm, mul_left_comm]
      have p3 : (two - t) * (five * t * ((1 - t) * (1 - t))) =
                ((1 - t) * (1 - two * t)) * ((1 - t) * (1 - two * t)) +
                ((1 - t) * (1 - t)) * (nine * t * (1 - t) + (five * t - 1)) := by
        rw [← OrderedField.mul_assoc (two - t) (five * t), hdisc, right_distrib]
        congr 1 <;> simp only [OrderedField.mul_assoc, OrderedField.mul_comm, mul_left_comm]
      rw [p1, p2, p3]
      rw [right_distrib, OrderedField.left_distrib, OrderedField.left_distrib, OrderedField.left_distrib]
      simp only [OrderedField.add_assoc, OrderedField.add_comm]
    have hprod_pos : (0 : R) < (two - t) * expr := by
      rw [hprod_eq]
      exact add_pos_of_nonneg_of_pos (sq_nonneg (u + v)) (mul_pos (mul_pos h1mt h1mt) hpoly_pos)
    -- Divide by (two - t) > 0: expr = inv(two - t) * ((two - t) * expr) > 0
    have hinv_pos : (0 : R) < OrderedField.inv (two - t) := inv_pos h2mt
    have hm := mul_pos hinv_pos hprod_pos
    rw [← OrderedField.mul_assoc, OrderedField.mul_comm (OrderedField.inv (two - t)) (two - t),
        OrderedField.mul_inv_cancel (two - t) (ne_zero_of_pos h2mt), OrderedField.one_mul] at hm
    exact hm

/--
  Theorem 5 (Angular Root Lower Bound, Bottom-Strip Factor-1 Lemma):
  If u2^2 - (u + 1)*u2 + (u - nu2) = 0 with nu2 >= 0 and u2 >= 1 and u2 >= u,
  and in general (u2 - u) * (u2 - 1) = nu2 >= 0 with u2 >= 1 implies u2 >= u!
-/
theorem angular_u2_ge_u (u u2 nu2 : R)
    (hnu : (0 : R) ≤ nu2) (hu2_gt1 : (1 : R) < u2) (hroot : (u2 - u) * (u2 - 1) = nu2) :
    u ≤ u2 := by
  have h1 : (0 : R) < u2 - 1 := sub_pos_of_lt hu2_gt1
  have hprod : (0 : R) ≤ (u2 - u) * (u2 - 1) := hroot.symm ▸ hnu
  have hinv := inv_pos h1
  have hmul := OrderedField.mul_nonneg hprod (le_of_lt hinv)
  rw [OrderedField.mul_assoc, OrderedField.mul_inv_cancel (u2 - 1) (ne_zero_of_pos h1), mul_one] at hmul
  exact le_of_sub_nonneg hmul

end Schwarzian

end Polya3D
