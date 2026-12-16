import Init

/- Kernel certificate of a strict power comparison. Each recurrence step
   takes floors, so rounding is always outwards. The two exponents are
   read in parallel to keep the represented ratio within a modest range.
   This module does not certify the automaton or the asymptotic bridge. -/

namespace EditPower
set_option autoImplicit false

def low (Q X T D : Nat) : Nat → Nat → Nat → Nat
  | 0, a, b => if a+b = 0 then Q else 0
  | k+1, a, b =>
    let z := low Q X T D k (a/2) (b/2)
    (z*z / Q) * (X^(a%2)*T^(b%2)) / (D^(a%2)*D^(b%2))

private theorem binary (X a : Nat) :
    X^a = (X^(a/2) * X^(a/2)) * X^(a%2) := by
  calc
    _ = X ^ (2*(a/2)+a%2) := by rw [Nat.div_add_mod]
    _ = _ := by rw [Nat.pow_add, Nat.mul_comm 2 (a/2), Nat.pow_mul, Nat.pow_two]

private theorem step {z Q u v w d : Nat} (hQ : 0 < Q) (h : z * d ≤ Q * w) :
    ((z*z / Q)*u / v) * ((d*d)*v) ≤ Q * ((w*w)*u) := by
  have m : (z*z / Q) * (d*d) ≤ Q * (w*w) := by
    apply Nat.le_of_mul_le_mul_left _ hQ
    calc
      _ = (z*z / Q * Q) * (d*d) := by ac_rfl
      _ ≤ z*z * (d*d) := Nat.mul_le_mul_right _ (Nat.div_mul_le_self _ _)
      _ = (z*d) * (z*d) := by ac_rfl
      _ ≤ (Q*w) * (Q*w) := Nat.mul_le_mul h h
      _ = _ := by ac_rfl
  calc
    _ = ((z*z / Q)*u / v * v) * (d*d) := by ac_rfl
    _ ≤ (z*z / Q)*u * (d*d) := Nat.mul_le_mul_right _ (Nat.div_mul_le_self _ _)
    _ = (z*z / Q)*(d*d) * u := by ac_rfl
    _ ≤ Q*(w*w)*u := Nat.mul_le_mul_right _ m
    _ = _ := by ac_rfl

theorem low_sound (Q X T D k a b : Nat) (hQ : 0 < Q) :
    low Q X T D k a b * (D^a * D^b) ≤ Q * (X^a*T^b) := by
  induction k generalizing a b with
  | zero =>
    rw [low]; split
    · rename_i he
      have ha : a=0 := by omega
      have hb : b=0 := by omega
      simp [ha,hb]
    · simp
  | succ k ih =>
    have m := step (u:=X^(a%2)*T^(b%2)) (v:=D^(a%2)*D^(b%2)) hQ (ih (a/2) (b/2))
    have regroup (Y Z : Nat) :
        Y^a*Z^b =
        ((Y^(a/2)*Z^(b/2))*(Y^(a/2)*Z^(b/2))) * (Y^(a%2)*Z^(b%2)) := by
      rw [binary Y a, binary Z b]
      ac_rfl
    rw [regroup X T,regroup D D,low]
    exact m

theorem certify (Q X T D k a b : Nat) (hq : 0 < Q) (hd : 0 < D)
    (ok : Q < low Q X T D k a b) : D^a*D^b < X^a*T^b := by
  have e := Nat.mul_lt_mul_of_pos_right ok
    (Nat.mul_pos (Nat.pow_pos (n:=a) hd) (Nat.pow_pos (n:=b) hd))
  exact Nat.lt_of_mul_lt_mul_left (Nat.lt_of_lt_of_le e (low_sound Q X T D k a b hq))

set_option maxRecDepth 2048 in
set_option maxHeartbeats 500000 in
theorem span_five :
    (100000000000000:Nat)^200000000 * 100000000000000^27294639 <
      110342309509522^200000000 * 48619421019999^27294639 :=
  certify (10^30) 110342309509522 48619421019999 100000000000000 29
    200000000 27294639 (by decide) (by decide) (by decide)

#print axioms span_five
set_option maxRecDepth 2048 in
set_option maxHeartbeats 500000 in
theorem rectangular :
    (100000000000000:Nat)^200000000 * 100000000000000^27390482 <
      109946328950897^200000000 * 50038727275730^27390482 :=
  certify (10^30) 109946328950897 50038727275730 100000000000000 29
    200000000 27390482 (by decide) (by decide) (by decide)
#print axioms rectangular

set_option maxRecDepth 2048 in
set_option maxHeartbeats 500000 in
theorem square :
    (100000000000000:Nat)^200000000 * 100000000000000^27503791 <
      109503325911791^200000000 * 51676780790085^27503791 :=
  certify (10^30) 109503325911791 51676780790085 100000000000000 29
    200000000 27503791 (by decide) (by decide) (by decide)
#print axioms square
end EditPower
