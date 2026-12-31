
namespace CollatzResearch

/-- At these peak ratios every divisor-two date precedes a B.
The one-bit transfer must still allow 2 after *two* divisor-four dates. -/
theorem transfer_mask (k c d lo : Nat) (divisor : k=2 ∨ k=4)
    (value : c=1 ∨ c=2 ∨ c=4) (next : d=1 ∨ d=2 ∨ d=4)
    (base : lo=1 ∨ lo=2) (admissible : lo ≤ d)
    (calendar : k=2 → lo=2) :
    2*c ≤ k*d ↔ c≠4 ∨ lo<d ∨ (k=4 ∧ lo=2) := by
  rcases divisor with a|a <;> rw [a] <;> omega

/-- A face carry advances by an integer exactly in the residue class
used in the table for each of the two divisors. -/
theorem transfer_residue (k h z : Int) (divisor : k=2 ∨ k=4) :
    (3*h+z)%k=0 ↔ h%k=z%k := by
  rcases divisor with a|a <;> rw [a] <;> omega

/-- The suffix congruence with an incoming carry. The multiplier t
of the first digit is the power of three of the remaining suffix. -/
theorem transfer_suffix (k h z t v g m : Int) (nonzero : k≠0)
    (update : k*g=3*h+z) :
    k*m ∣ (3*t*h+t*z+k*v) ↔ m ∣ t*g+v := by
  have eq : 3*t*h+t*z+k*v = k*(t*g+v) := by
    have := congrArg (fun a : Int => t*a) update
    grind only
  rw [eq]
  constructor
  · rintro ⟨x,hx⟩
    exact ⟨x,Int.eq_of_mul_eq_mul_left nonzero (by rw [hx,Int.mul_assoc])⟩
  · rintro ⟨x,hx⟩
    exact ⟨x,by rw [hx,Int.mul_assoc]⟩

/-- The three opposite faces are determined by the four stored coordinates. -/
theorem transfer_faces (a b c d e f g h : Int) :
    let u := d-b-c+a
    let v := f-b-e+a
    let w := g-c-e+a
    let s := h-b-c-e+2*a
    (s-v-w=h-f-g+e) ∧ (s-u-w=h-d-g+c) ∧ (s-u-v=h-d-f+b) := by
  dsimp only
  omega

/-- Subtracting the unique affine cube matching four vertices leaves
the stored discrepancies at the four other vertices. -/
theorem transfer_representative (a b c d e f g h : Int) :
    d=a+(b-a)+(c-a)+(d-b-c+a) ∧
    f=a+(b-a)+(e-a)+(f-b-e+a) ∧
    g=a+(c-a)+(e-a)+(g-c-e+a) ∧
    h=a+(b-a)+(c-a)+(e-a)+(h-b-c-e+2*a) := by omega

/-- A factor times the rounded table value covers the unnormalized bound. -/
theorem transfer_roundup (a s f : Nat) (pos : 0<f) :
    a*s ≤ ((a*s+f-1)/f)*f := by
  have u := Nat.mod_add_div (a*s+f-1) f
  have v := Nat.mod_lt (a*s+f-1) pos
  rw [Nat.mul_comm _ f]
  omega

/-- Each upper bound is valid where the transfer takes their minimum. -/
theorem transfer_combine (x a b : Nat) (direct : x ≤ a) (mixed : x ≤ b) :
    x ≤ min a b := by omega

/-- With the short length taken on [b,b+a), the next long run
begins in [0,a) and stops on first crossing b. -/
theorem transfer_run (a b x : Rat) (low : 23*a < b) (high : b < 24*a)
    (left : 0 ≤ x) (right : x < a) :
    x+22*a < b ∧ b < x+24*a ∧ x+23*a < a+b := by grind only

theorem transfer_frequency (g : Rat) :
    665*(485-306*g)+306*(665*g-1054)=1 := by grind only

theorem transfer_groups (q : Nat) (h : q=23 ∨ q=24) :
    q=8+8+7 ∨ q=8+8+8 := by omega

/-- Bound on the intermediate products in the fixed denominator recurrence. -/
theorem transfer_width :
    729*(2^25:Nat)^2+729*2^25 < 2^64 ∧
    49999*(200001 : Nat) < 100000*100000 := by decide

end CollatzResearch

theorem ordinary_peak (m x : Nat) (h : 58207*m < 10000*x) :
    174621*m < 10000*(3*x+1) := by omega

theorem peak_exponent : 999999 * 2000001 < 2000000 * 1000000 := by decide
