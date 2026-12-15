import Std
/- One local fit with retained offsets [-3,-2,4,5,8].
   Deficits are positive. Only the final sample sees the real source.
   The absent event template has one exposed sample at -2. Its effective
   depth x equals its physical fitted depth times the exposure fraction. -/
namespace Leakage

def normal (h a b x : Rat) : Prop :=
  (a-3*b) + (a-2*b+x) + (a+4*b) + (a+5*b) + (a+8*b-h) = 0 ∧
  -3*(a-3*b) - 2*(a-2*b+x) + 4*(a+4*b) + 5*(a+5*b) + 8*(a+8*b-h) = 0 ∧
  a-2*b+x = 0

theorem forced (h a b x : Rat) (n : normal h a b x) :
    130*x=17*h ∧ 130*a=h ∧ 130*b=9*h := by
  unfold normal at n
  grind

theorem witness (z : Rat) : normal (130*z) z (9*z) (17*z) := by
  unfold normal
  grind

def sq (x : Rat) := x*x
def loss (h a b x : Rat) : Rat :=
  sq (a-3*b) + sq (a-2*b+x) + sq (a+4*b) + sq (a+5*b) + sq (a+8*b-h)

theorem splitLoss (h a b x u v w : Rat) (n : normal h a b x) :
    loss h u v w = loss h a b x + loss 0 (u-a) (v-b) (w-x) := by
  have f := forced h a b x n
  unfold loss sq
  grind

theorem nonneg : ∀ t : Rat, 0 ≤ sq t := by
    intro t
    unfold sq
    by_cases h : 0 ≤ t
    · exact Rat.mul_nonneg h h
    · have neg : 0 ≤ -t := by grind
      have h2 := Rat.mul_nonneg neg neg
      grind

theorem onlyZero (t : Rat) (h : sq t = 0) : t = 0 := by
  simpa [sq, Rat.mul_eq_zero] using h

theorem optimum (h a b x u v w : Rat) (n : normal h a b x) :
    loss h a b x ≤ loss h u v w := by
  rw [splitLoss h a b x u v w n]
  unfold loss
  grind [nonneg]

theorem unique (h a b x u v w : Rat) (n : normal h a b x)
    (best : loss h u v w ≤ loss h a b x) : u=a ∧ v=b ∧ w=x := by
  rw [splitLoss h a b x u v w n] at best
  unfold loss at best
  have z1 : sq ((u-a)-3*(v-b)) = 0 := by grind [nonneg]
  have z2 : sq ((u-a)-2*(v-b)+(w-x)) = 0 := by grind [nonneg]
  have z3 : sq ((u-a)+4*(v-b)) = 0 := by grind [nonneg]
  have h1 := onlyZero _ z1
  have h2 := onlyZero _ z2
  have h3 := onlyZero _ z3
  grind

def fraction : Rat := (832/10000) / (2*(176546/8640000)) - 3/2
theorem positive : 0 < fraction ∧ fraction < 1 := by unfold fraction; grind
theorem depth (d : Rat) (a b : Rat) (n : normal 10000 a b (d*fraction)) :
    2439 < d ∧ d < 2441 := by
  have eq := (forced _ _ _ _ n).1
  unfold fraction at eq
  grind

theorem falseDepth (a b d : Rat)
    (best : ∀ u v w, loss 10000 a b (d*fraction) ≤ loss 10000 u v w) :
    2439 < d ∧ d < 2441 := by
  have n : normal 10000 (10000/130) (9*(10000/130)) (17*(10000/130)) := by
    unfold normal
    grind
  have h := unique _ _ _ _ a b (d*fraction) n (best _ _ _)
  apply depth d a b
  rw [h.1, h.2.1, h.2.2]
  exact n

#print axioms falseDepth
#print axioms unique
#print axioms forced
#print axioms witness
#print axioms depth
#print axioms optimum
end Leakage
