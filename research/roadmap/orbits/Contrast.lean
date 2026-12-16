import Std

/- Roadmap 05. Rational fluxes in noise units. Fixed timing and one common
   depth under the half-period rival. A and B are the remaining squared
   template weights for the two eclipse types after whole-block deletions. -/
namespace Contrast

theorem square (x : Rat) : 0 ≤ x^2 := by
  by_cases h : 0 ≤ x
  · exact Rat.pow_nonneg h
  · have hn : 0 ≤ -x := by grind
    have q : 0 ≤ (-x)^2 := Rat.pow_nonneg hn
    grind

def loss (A B p s t : Rat) := A*(p-t)^2 + B*(s-t)^2

theorem decompose (A B p s t : Rat) :
    (A+B)*loss A B p s t =
    A*B*(p-s)^2 + ((A+B)*t-(A*p+B*s))^2 := by
  unfold loss
  grind

theorem profile {A B t : Rat} (p s u : Rat) (pos : 0 < A+B)
    (fit : (A+B)*t = A*p+B*s) :
    (A+B)*loss A B p s t = A*B*(p-s)^2 ∧ loss A B p s t ≤ loss A B p s u := by
  have x := decompose A B p s t
  rw [fit] at x
  have y := decompose A B p s u
  have sq : 0 ≤ ((A+B)*u-(A*p+B*s))^2 := square _
  have diff : (A+B)*loss A B p s t ≤ (A+B)*loss A B p s u := by grind
  exact ⟨by grind, Rat.le_of_mul_le_mul_left diff pos⟩

-- Deleting more total weight of either parity cannot worsen the minimum.
theorem deletion {A B C D t : Rat} (p s u : Rat) (pos : 0 < A+B)
    (fit : (A+B)*t = A*p+B*s) (first : A ≤ C) (second : B ≤ D) :
    loss A B p s t ≤ loss C D p s u := by
  have a := Rat.mul_le_mul_of_nonneg_right first (show 0 ≤ (p-u)^2 by exact square _)
  have b := Rat.mul_le_mul_of_nonneg_right second (show 0 ≤ (s-u)^2 by exact square _)
  exact Rat.le_trans (profile p s u pos fit).2 (by unfold loss; grind)

-- On the common good samples, a shared observation forces squared
-- separation at most four times the allowed per-model energy.
def energy : List (Rat × Rat × Rat) → (Rat → Rat → Rat → Rat) → Rat
  | [], _ => 0
  | (x,y,z)::xs, f => (f x y z)^2 + energy xs f

theorem common (xs : List (Rat × Rat × Rat)) (e : Rat)
    (hx : energy xs (fun x _ z => x-z) ≤ e)
    (hy : energy xs (fun _ y z => y-z) ≤ e) :
    energy xs (fun x y _ => x-y) ≤ 4*e := by
  have aux : energy xs (fun x y _ => x-y) + energy xs (fun x y z => x+y-2*z) =
      2*energy xs (fun x _ z => x-z) + 2*energy xs (fun _ y z => y-z) ∧
      0 ≤ energy xs (fun x y z => x+y-2*z) := by
    clear hx hy
    induction xs with
    | nil => simp [energy]
    | cons a xs ih =>
      obtain ⟨x,y,z⟩ := a
      have sq : 0 ≤ (x+y-2*z)^2 := square _
      simp only [energy]
      grind
  grind

#print axioms profile
#print axioms deletion
#print axioms common
end Contrast
