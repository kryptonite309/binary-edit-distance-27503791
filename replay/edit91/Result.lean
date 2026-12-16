import Exponent
import Finite

/- Conditional implication. The cut and product identity for actual edit
   inputs must still be supplied. The numeric grid point below is slightly
   stronger than 27503791/10^8, so passage to a limit does not lose the
   strict inequality in the headline. -/
namespace EditEndpoint
set_option autoImplicit false

set_option maxRecDepth 4096 in
set_option maxHeartbeats 600000 in
theorem extra_digit :
    (100000000000000:Nat)^2000000000 * 100000000000000^275037911 <
      109503325911791^2000000000 * 51676780790085^275037911 :=
  EditPower.certify (10^30) 109503325911791 51676780790085 100000000000000 32
    2000000000 275037911 (by decide) (by decide) (by decide)

private theorem transfer {B v X T D p q r : Nat} (S : Nat → Nat)
    (eq : r=2*q) (bp : 0 < B) (dp : 0 < D) (td : T ≤ D)
    (hp : D^r*D^p < X^r*T^p)
    (h : ∀ n, 0 < n → PrefixMass.Represents B v X T D n (S n)) :
    ∃ N, ∀ n, N < n → p*n*2^(2*n) < S n*q := by
  rw [eq,← Nat.pow_add] at hp
  exact PrefixMass.eventual S bp dp td hp h

theorem separated :
    (27503791:Nat)*1000000000 < 275037911*100000000 := by decide

/-- S n is intended to be the sum of the edit distances of the ordered
    length-n pairs. S n / (n * 4^n) is then the normalized mean. -/
theorem square_eventual (S : Nat → Nat)
    (h : ∀ n, 0 < n → PrefixMass.Represents (2^48) 17771921473420501
          109503325911791 51676780790085 100000000000000 n (S n)) :
    ∃ N, ∀ n, N < n → 275037911*n*2^(2*n) < S n*1000000000 :=
  transfer (r:=2000000000) (p:=275037911) (q:=1000000000) (B:=2^48)
    (D:=100000000000000) (v:=17771921473420501) (T:=51676780790085) (X:=109503325911791)
    S (by decide) (by decide) (by decide) (by decide) extra_digit h

#print axioms extra_digit
#print axioms separated
#print axioms square_eventual
end EditEndpoint
