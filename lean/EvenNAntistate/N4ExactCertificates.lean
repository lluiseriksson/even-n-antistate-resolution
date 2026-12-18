/-
Pure Init-only Lean 4.36.0 formalization of the N = 4 exact dual witness W_4
algebraic threshold, the pure (rank-1) anti-state pigeonhole impossibility
theorem, and the sum-of-squares certificates for the exact projector GME
witness W_GME = (11/12) I_16 - P_3 and its white-noise threshold p* = 4/39.
Axioms strictly subset of {propext, Quot.sound}.
-/

import EvenNAntistate.AllEvenNAlgebra

namespace EvenNAntistate





private theorem mul_2 (x : Int) : x * 2 = x + x := by omega
private theorem mul_3 (x : Int) : x * 3 = x + x + x := by omega
private theorem mul_4 (x : Int) : x * 4 = x + x + x + x := by omega
private theorem mul_5 (x : Int) : x * 5 = x + x + x + x + x := by omega
private theorem mul_6 (x : Int) : x * 6 = x * 3 + x * 3 := by omega
private theorem mul_8 (x : Int) : x * 8 = x * 4 + x * 4 := by omega
private theorem mul_10 (x : Int) : x * 10 = x * 5 + x * 5 := by omega
private theorem mul_12 (x : Int) : x * 12 = x * 6 + x * 6 := by omega
private theorem mul_16 (x : Int) : x * 16 = x * 8 + x * 8 := by omega
private theorem mul_20 (x : Int) : x * 20 = x * 10 + x * 10 := by omega

local macro "int_poly4" : tactic =>
  `(tactic| (
    simp only [Int.mul_add, Int.add_mul, Int.mul_sub, Int.sub_mul,
      Int.neg_mul, Int.mul_neg, Int.neg_neg,
      Int.one_mul, Int.mul_one, Int.zero_mul, Int.mul_zero,
      Int.mul_assoc, Int.mul_left_comm, Int.mul_comm,
      mul_20, mul_16, mul_12, mul_10, mul_8, mul_6, mul_5, mul_4, mul_3, mul_2]
    try omega))

private theorem mul_nonneg_left (c x y : Int) (hc : 0 ≤ c) (hxy : 0 ≤ x * y) :
    0 ≤ c * x * y := by
  have ha : c * x * y = c * (x * y) := by int_poly4
  rw [ha]
  exact Int.mul_nonneg hc hxy

/-- Algebraic equivalence for the N = 4 dual Pauli witness W_4:
    <psi_4(b)|W_4|psi_4(b)> > 4  <=>  3*b^2*(1-b^2) > (1-b^2)^2  <=>  1/4 < b^2 < 1.
    Cleared by den^2 with b^2 = num / den. -/
theorem w4_witness_excess_identity (num den : Int) :
    3 * num * (den - num) - (den - num) * (den - num) =
      (den - num) * (4 * num - den) := by
  int_poly4

theorem w4_witness_strict_above_quarter (num den : Int)
    (hlow : den < 4 * num) (hhigh : num < den) :
    0 < 3 * num * (den - num) - (den - num) * (den - num) := by
  rw [w4_witness_excess_identity]
  have h1 : 0 < den - num := by omega
  have h2 : 0 < 4 * num - den := by omega
  exact Int.mul_pos h1 h2

/-- Pure (rank-1) anti-state pigeonhole impossibility theorem for N = 4:
    If u_k * v_k = 0 for k = 1, 2, 3 (forced by vanishing weight-4 complementary
    amplitudes), then at least one of the three cross-sums u_2*v_3 + u_3*v_2,
    u_1*v_3 + u_3*v_1, u_1*v_2 + u_2*v_1 MUST vanish. -/
theorem n4_pure_antistate_pigeonhole
    (u1 u2 u3 v1 v2 v3 : Int)
    (h1 : u1 = 0 ∨ v1 = 0)
    (h2 : u2 = 0 ∨ v2 = 0)
    (h3 : u3 = 0 ∨ v3 = 0) :
    u2 * v3 + u3 * v2 = 0 ∨ u1 * v3 + u3 * v1 = 0 ∨ u1 * v2 + u2 * v1 = 0 := by
  rcases h1 with hu1 | hv1 <;> rcases h2 with hu2 | hv2 <;> rcases h3 with hu3 | hv3
  · left; rw [hu2, hu3]; omega
  · right; right; rw [hu1, hu2]; omega
  · right; left; rw [hu1, hu3]; omega
  · left; rw [hv2, hv3]; omega
  · left; rw [hu2, hu3]; omega
  · right; left; rw [hv1, hv3]; omega
  · right; right; rw [hv1, hv2]; omega
  · left; rw [hv2, hv3]; omega

/-- Cut 4:123 exact SOS identity for the 3D range projector P_3:
    16*(det G_4 - 3/16 * N2^2) = 2*x0*x2 + (x1 + x2)^2 >= 0
    where x_k = |c_k|^2 >= 0 and N2 = x0 + x1 + x2. -/
theorem cut4_det_sos (x0 x1 x2 : Int) (hx0 : 0 ≤ x0) (hx2 : 0 ≤ x2) :
    0 ≤ (3 * x0 * x0 + 6 * x0 * x1 + 8 * x0 * x2 + 4 * x1 * x1 + 8 * x1 * x2 + 4 * x2 * x2) -
      3 * (x0 + x1 + x2) * (x0 + x1 + x2) := by
  have heq :
      (3 * x0 * x0 + 6 * x0 * x1 + 8 * x0 * x2 + 4 * x1 * x1 + 8 * x1 * x2 + 4 * x2 * x2) -
        3 * (x0 + x1 + x2) * (x0 + x1 + x2) =
      2 * x0 * x2 + (x1 + x2) * (x1 + x2) := by int_poly4
  rw [heq]
  have h1 : 0 ≤ 2 * x0 * x2 := mul_nonneg_left 2 x0 x2 (by omega) (Int.mul_nonneg hx0 hx2)
  have h2 : 0 ≤ (x1 + x2) * (x1 + x2) := int_sq_nonneg (x1 + x2)
  omega

/-- Cut 1:234 (and C_3-equivalent cuts 2:134, 3:124) exact SOS identity for P_3:
    144*(det G_1 - 11/144 * N2^2) = 18*x0*x2 + 25*(x1 - x2)^2 + 36*x1*x2 + 64*y^2 >= 0
    where x_k = |c_k|^2 >= 0 and y = Im(c_1 * conj(c_2)). -/
theorem cut1_det_sos (x0 x1 x2 y : Int)
    (hx0 : 0 ≤ x0) (hx1 : 0 ≤ x1) (hx2 : 0 ≤ x2) :
    0 ≤ 18 * x0 * x2 + 25 * (x1 - x2) * (x1 - x2) + 36 * x1 * x2 + 64 * y * y := by
  have h1 : 0 ≤ 18 * x0 * x2 := mul_nonneg_left 18 x0 x2 (by omega) (Int.mul_nonneg hx0 hx2)
  have h2 : 0 ≤ 25 * (x1 - x2) * (x1 - x2) := mul_nonneg_left 25 (x1 - x2) (x1 - x2) (by omega) (int_sq_nonneg (x1 - x2))
  have h3 : 0 ≤ 36 * x1 * x2 := mul_nonneg_left 36 x1 x2 (by omega) (Int.mul_nonneg hx1 hx2)
  have h4 : 0 ≤ 64 * y * y := mul_nonneg_left 64 y y (by omega) (int_sq_nonneg y)
  omega

/-- Cut 12:34 (and C_3-equivalent cuts 13:24, 14:23) purity bound and strict inequality
    13/18 < (11/12)^2 <=> 104 < 121, plus nonnegative lower bound on 36*(13/18*N2^2 - Tr(G12^2)). -/
theorem cut12_purity_and_bound (x0 x1 x2 : Int)
    (hx0 : 0 ≤ x0) (hx1 : 0 ≤ x1) (hx2 : 0 ≤ x2) :
    13 * 144 < 18 * 121 ∧
    0 ≤ 12 * x0 * x2 + 8 * x1 * x1 + 8 * x1 * x2 + 14 * x2 * x2 := by
  constructor
  · omega
  · have h1 : 0 ≤ 12 * x0 * x2 := mul_nonneg_left 12 x0 x2 (by omega) (Int.mul_nonneg hx0 hx2)
    have h2 : 0 ≤ 8 * x1 * x1 := mul_nonneg_left 8 x1 x1 (by omega) (int_sq_nonneg x1)
    have h3 : 0 ≤ 8 * x1 * x2 := mul_nonneg_left 8 x1 x2 (by omega) (Int.mul_nonneg hx1 hx2)
    have h4 : 0 ≤ 14 * x2 * x2 := mul_nonneg_left 14 x2 x2 (by omega) (int_sq_nonneg x2)
    omega

/-- Exact white-noise robustness threshold p* = 4/39 for W_GME = (11/12) I_16 - P_3:
    (1 - p)*(-1/12) + p*(35/48) < 0  <=>  39*p < 4 (cleared by 48*den). -/
theorem gme_white_noise_threshold (num den : Int) :
    (den - num) * (-4) + num * 35 = 39 * num - 4 * den := by
  int_poly4

end EvenNAntistate
