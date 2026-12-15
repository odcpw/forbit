import Std

/- Each row is an exposure, with a centred time, the fraction of the trial
   dip seen during that exposure and an exclusion bit from the known clock.
   Variance comparisons assume equal, independent errors. Only the algebra
   of the sum of squares is formalized. -/
namespace Exposure

structure Sample where
  time : Rat
  box : Rat
  blocked : Bool

abbrev Weight := Sample → Rat

def total (f : Weight) : List Sample → Rat
  | [] => 0
  | a::xs => f a + total f xs

def safe (w : Weight) : Prop := ∀ a, a.blocked = true → w a = 0

def calibrated (w : Weight) (xs : List Sample) : Prop :=
  safe w ∧ total w xs = 0 ∧ total (fun a => w a*a.time) xs = 0 ∧
  total (fun a => w a*a.box) xs = 1

def projected (u v k : Rat) (a : Sample) : Rat :=
  if a.blocked then 0 else u + v*a.time + k*a.box

def energy (w : Weight) := total (fun a => w a*w a)

-- Arbitrary errors on excluded exposures, exact affine trend elsewhere.
theorem signal (w y : Weight) (a b d : Rat)
    (hw : safe w) (hy : ∀ x : Sample, x.blocked = false → y x = a + b*x.time + d*x.box)
    (xs : List Sample) :
    total (fun x => w x*y x) xs =
    a*total w xs + b*total (fun x => w x*x.time) xs + d*total (fun x => w x*x.box) xs := by
  induction xs with
  | nil => simp [total] <;> grind
  | cons x xs ih =>
    simp only [total]
    cases h : x.blocked with
    | true => have p := hw x h; grind
    | false => have p := hy x h; grind

theorem exactDepth {w : Weight} {xs : List Sample} (hw : calibrated w xs)
    (y : Weight) (a b d : Rat)
    (hy : ∀ x : Sample, x.blocked = false → y x = a + b*x.time + d*x.box) :
    total (fun x => w x*y x) xs = d := by
  rw [signal w y a b d hw.1 hy xs,hw.2.1,hw.2.2.1,hw.2.2.2]
  grind

theorem difference (w g : Weight) (xs : List Sample) :
    energy g xs = energy (fun x => g x-w x) xs - energy w xs +
    2*total (fun x => g x*w x) xs := by
  unfold energy
  induction xs with
  | nil => simp [total] <;> grind
  | cons _ _ ih => simp only [total]; grind

theorem squareNonneg (w : Weight) (xs : List Sample) : 0 ≤ energy w xs := by
  unfold energy
  induction xs with
  | nil => simp [total] <;> grind
  | cons x xs ih =>
    simp only [total]
    by_cases h : 0 ≤ w x
    · have p := Rat.mul_nonneg h h
      grind
    · have hn : 0 ≤ -w x := by grind
      have p := Rat.mul_nonneg hn hn
      grind

-- The projection condition describes an affine combination of the template
-- and the local trend on clean rows. The three moment equations determine
-- its normalization. Existence requires a nondegenerate design.
theorem variancePrice {u v k : Rat} {xs : List Sample}
    (fit : calibrated (projected u v k) xs)
    (g : Weight) (other : calibrated g xs) :
    energy (projected u v k) xs = k ∧
    energy g xs = k + energy (fun x => g x-projected u v k x) xs ∧
    k ≤ energy g xs := by
  have shape : ∀ x : Sample, x.blocked = false →
      projected u v k x = u + v*x.time + k*x.box := by
    intro x h
    simp [projected,h]
  have f : energy (projected u v k) xs = k :=
    exactDepth fit (projected u v k) u v k shape
  have cross := exactDepth other (projected u v k) u v k shape
  have z := difference (projected u v k) g xs
  rw [f,cross] at z
  have s := squareNonneg (fun x => g x-projected u v k x) xs
  grind

#print axioms exactDepth
#print axioms variancePrice
end Exposure
