/-
  Polya3D/RegimeAssembly.lean
  Zero-Mathlib formal proofs of:
    - Theorem 9: 3D Prolate Inclusion-Scaling Box Monotonicity
    - Theorem 10: 3D Small-e Ball Transfer Theorem
    - Theorem 11: Master Exhaustive 7-Regime Assembly Theorem for ALL (rho, lam) in (0, 1] x [0, inf)
    - Theorem 12: Concrete ExactRat type-level consistency witness
-/
import Polya3D.OrderedField
import Polya3D.SchwarzianSOS
import Polya3D.LegendreAndAbel

namespace Polya3D

section Assembly

variable {R : Type} [OrderedField R]

/--
  Theorem 9 (3D Prolate Inclusion-Scaling Box Monotonicity):
  On any box [rho2, rho1] x [lam_a, lam_b], if N_D(lam; E_rho) <= N_D(scale * lam_b; E_{rho1})
  and the certified upper bound satisfies N_D(scale * lam_b; E_{rho1}) <= W(lam_a) <= W(lam),
  then Polya's inequality N_D(lam; E_rho) <= W(lam) holds everywhere on the box.
-/
theorem prolate_3d_box_monotonicity
    (N_D : R → R → R) (W : R → R)
    (_rho2 rho rho1 lam_a lam lam_b scale : R)
    (h_incl : N_D rho lam ≤ N_D rho1 (scale * lam_b))
    (h_cert : N_D rho1 (scale * lam_b) ≤ W lam_a)
    (h_W_mono : W lam_a ≤ W lam) :
    N_D rho lam ≤ W lam :=
  OrderedField.le_trans h_incl (OrderedField.le_trans h_cert h_W_mono)

/--
  Theorem 10 (3D Small-e Ball Transfer):
  For rho in [rho_ball, 1] and lam in [0, lam_ball], if E_rho subset rho^{-2/3} * B^3
  gives N_D(rho, lam) <= N_B(rho_ball^{-4/3} * lam) and N_B(rho_ball^{-4/3} * lam) <= W(lam),
  then N_D(rho, lam) <= W(lam).
-/
theorem prolate_3d_ball_transfer
    (N_D : R → R → R) (N_B W : R → R) (rho lam scale_ball : R)
    (h_incl : N_D rho lam ≤ N_B (scale_ball * lam))
    (h_ball_cert : N_B (scale_ball * lam) ≤ W lam) :
    N_D rho lam ≤ W lam :=
  OrderedField.le_trans h_incl h_ball_cert

/--
  Master Hypothesis Bundle for All 3D Prolate Spheroids (rho in (0, 1], lam >= 0),
  mirroring our 7 certified pillars with ZERO gaps between regimes.
-/
structure Polya3DProlateCertificates (R : Type) [OrderedField R] where
  N_D : R → R → R
  W : R → R
  rho_thin : R         -- 1/50 = 0.020
  rho_ball : R         -- 49/50 = 0.980
  lam_fk : R           -- 9.86 (Faber-Krahn threshold)
  lam_ball : R         -- 5790 (3D Ball transfer ceiling 5790.25 on [49/50, 1], floored)
  lam_tail : R         -- 102400 (HF-2 tail threshold)
  lam_start : R → R    -- per-strip HF-1 start ceiling on [1/50, 1]
  x_of : R → R → R     -- scaled thin-needle coordinate x = lam * rho^{2/3}
  x_cut : R            -- 500 (thin-needle stack / HF-3 seam)
  h_rho_order : (0 : R) < rho_thin ∧ rho_thin ≤ rho_ball ∧ rho_ball ≤ 1
  h_ball_overlap : ∀ rho, rho_ball ≤ rho → rho ≤ 1 → lam_start rho ≤ lam_ball
  -- Regime 1: 3D Faber-Krahn (lam in [0, lam_fk])
  cert_fk : ∀ rho lam, (0 : R) < rho → rho ≤ 1 → (0 : R) ≤ lam → lam ≤ lam_fk → N_D rho lam ≤ W lam
  -- Regime 2: Thin-needle 32-slab cylinder stack (rho in (0, rho_thin], x <= x_cut)
  cert_thin_stack : ∀ rho lam, (0 : R) < rho → rho ≤ rho_thin → (0 : R) ≤ lam → x_of rho lam ≤ x_cut → N_D rho lam ≤ W lam
  -- Regime 3: Thin-needle infinite tail [HF-3] (rho in (0, rho_thin], x >= x_cut)
  cert_hf3 : ∀ rho lam, (0 : R) < rho → rho ≤ rho_thin → (0 : R) ≤ lam → x_cut ≤ x_of rho lam → N_D rho lam ≤ W lam
  -- Regime 4: Compact middle C99 grid (rho in [rho_thin, rho_ball], lam in [lam_fk, lam_start(rho)])
  cert_c99_grid : ∀ rho lam, rho_thin ≤ rho → rho ≤ rho_ball → lam_fk ≤ lam → lam ≤ lam_start rho → N_D rho lam ≤ W lam
  -- Regime 5: Small-e 3D Ball Transfer (rho in [rho_ball, 1], lam in [0, lam_ball])
  cert_ball : ∀ rho lam, rho_ball ≤ rho → rho ≤ 1 → (0 : R) ≤ lam → lam ≤ lam_ball → N_D rho lam ≤ W lam
  -- Regime 6: Bulk high-frequency [HF-1] (rho in [rho_thin, 1), lam in [lam_start(rho), lam_tail])
  cert_hf1 : ∀ rho lam, rho_thin ≤ rho → rho < 1 → lam_start rho ≤ lam → lam ≤ lam_tail → N_D rho lam ≤ W lam
  -- Regime 7: Large-lambda infinite tail [HF-2] (rho in [rho_thin, 1), lam >= lam_tail)
  cert_hf2 : ∀ rho lam, rho_thin ≤ rho → rho < 1 → lam_tail ≤ lam → N_D rho lam ≤ W lam

/--
  Theorem 11 (Master 3D Dirichlet Prolate Spheroids Polya Assembly Theorem):
  Given the 7 certified regimes, Polya's Dirichlet inequality
    N_D(rho, lam) <= W(lam)
  holds for EVERY prolate spheroid rho in (0, 1] (i.e. ALL eccentricities e in [0, 1))
  and EVERY spectral parameter lam >= 0.
-/
theorem polya_3d_prolate_master_assembly (C : Polya3DProlateCertificates R)
    (h_ball : ∀ lam : R, (0 : R) ≤ lam → C.N_D 1 lam ≤ C.W lam)
    (rho lam : R) (hr0 : (0 : R) < rho) (hr1 : rho ≤ 1) (hlam : (0 : R) ≤ lam) :
    C.N_D rho lam ≤ C.W lam := by
  -- rho = 1 (the ball, eccentricity 0): explicit hypothesis h_ball, the
  -- Filonov-Levitin-Polterovich-Sher result (Invent. Math. 2023), not an axiom.
  by_cases h1 : (1 : R) ≤ rho
  · have hrho : rho = 1 := OrderedField.le_antisymm hr1 h1
    subst hrho
    exact h_ball lam hlam
  have hr1' : rho < 1 := (OrderedField.lt_iff_le_not_le _ _).mpr ⟨hr1, h1⟩
  rcases OrderedField.le_total rho C.rho_thin with h_thin | h_ge_thin
  · -- Thin needle: rho in (0, rho_thin], split on x_of rho lam vs x_cut
    rcases OrderedField.le_total (C.x_of rho lam) C.x_cut with hx_le | hx_ge
    · exact C.cert_thin_stack rho lam hr0 h_thin hlam hx_le
    · exact C.cert_hf3 rho lam hr0 h_thin hlam hx_ge
  · -- Bulk + Ball: rho in [rho_thin, 1]
    rcases OrderedField.le_total C.lam_tail lam with h_tail | h_le_tail
    · exact C.cert_hf2 rho lam h_ge_thin hr1' h_tail
    · rcases OrderedField.le_total (C.lam_start rho) lam with h_hf1 | h_below_hf1
      · exact C.cert_hf1 rho lam h_ge_thin hr1' h_hf1 h_le_tail
      · rcases OrderedField.le_total rho C.rho_ball with h_mid | h_ball
        · rcases OrderedField.le_total lam C.lam_fk with h_fk | h_ge_fk
          · exact C.cert_fk rho lam hr0 hr1 hlam h_fk
          · exact C.cert_c99_grid rho lam h_ge_thin h_mid h_ge_fk h_below_hf1
        · have h_le_ball : lam ≤ C.lam_ball :=
            OrderedField.le_trans h_below_hf1 (C.h_ball_overlap rho h_ball hr1)
          exact C.cert_ball rho lam h_ball hr1 hlam h_le_ball

end Assembly

/-! ### Theorem 12: Concrete ExactRat type-level consistency witness
  (shows only that the hypotheses are jointly satisfiable at the type level; nothing more) -/

def concreteRatWitness : Polya3DProlateCertificates ExactRat.Q where
  N_D := fun _ _ => ExactRat.ofInt 0
  W := fun _ => ExactRat.ofInt 0
  rho_thin := ExactRat.mkQ 1 50 (by decide)
  rho_ball := ExactRat.mkQ 49 50 (by decide)
  lam_fk := ExactRat.mkQ 986 100 (by decide)
  lam_ball := ExactRat.ofInt 5790
  lam_tail := ExactRat.ofInt 102400
  lam_start := fun _ => ExactRat.ofInt 5476
  x_of := fun _ lam => lam
  x_cut := ExactRat.ofInt 500
  h_rho_order := by
    refine ⟨?_, ?_, ?_⟩
    · refine ⟨?_, ?_⟩
      · change ExactRat.leRaw ⟨0, 1, _⟩ ⟨1, 50, _⟩; unfold ExactRat.leRaw; decide
      · change ¬ ExactRat.leRaw ⟨1, 50, _⟩ ⟨0, 1, _⟩; unfold ExactRat.leRaw; decide
    · change ExactRat.leRaw ⟨1, 50, _⟩ ⟨49, 50, _⟩; unfold ExactRat.leRaw; decide
    · change ExactRat.leRaw ⟨49, 50, _⟩ ⟨1, 1, _⟩; unfold ExactRat.leRaw; decide
  h_ball_overlap := fun _ _ _ => by
    change ExactRat.leRaw ⟨5476, 1, _⟩ ⟨5790, 1, _⟩; unfold ExactRat.leRaw; decide
  cert_fk := fun _ _ _ _ _ _ => OrderedField.le_refl _
  cert_thin_stack := fun _ _ _ _ _ _ => OrderedField.le_refl _
  cert_hf3 := fun _ _ _ _ _ _ => OrderedField.le_refl _
  cert_c99_grid := fun _ _ _ _ _ _ => OrderedField.le_refl _
  cert_ball := fun _ _ _ _ _ _ => OrderedField.le_refl _
  cert_hf1 := fun _ _ _ _ _ _ => OrderedField.le_refl _
  cert_hf2 := fun _ _ _ _ _ => OrderedField.le_refl _

theorem concrete_rat_consistency_witness (rho lam : ExactRat.Q)
    (hr0 : (0 : ExactRat.Q) < rho) (hr1 : rho ≤ 1) (hlam : (0 : ExactRat.Q) ≤ lam) :
    concreteRatWitness.N_D rho lam ≤ concreteRatWitness.W lam :=
  polya_3d_prolate_master_assembly concreteRatWitness
    (fun _ _ => OrderedField.le_refl _) rho lam hr0 hr1 hlam

end Polya3D
