import Init

/- Finite dyadic arithmetic for the prefix argument. All data below are
   natural numbers. No asymptotic or automaton correctness is assumed by
   the inductive lemmas. The combined theorem states its inputs explicitly. -/
namespace PrefixMass
set_option autoImplicit false

private theorem cross (s d : Nat) :
    4 * (s * (s+d)) ≤ (s+(s+d))^2 := by
  simp only [Nat.pow_two,Nat.add_mul,Nat.mul_add]
  rw [Nat.mul_comm d s]
  omega

theorem two (s t : Nat) : 4*(s*t) ≤ (s+t)^2 := by
  rcases Nat.le_total s t with h | h
  · obtain ⟨d, e⟩ := Nat.exists_eq_add_of_le h
    rw [e]
    exact cross s d
  · obtain ⟨d, e⟩ := Nat.exists_eq_add_of_le h
    rw [Nat.mul_comm s t,Nat.add_comm s t,e]
    exact cross t d

/-- A balanced binary reduction of a list of nonnegative values, tracking
    the number, sum and product. The length is necessarily a power of two. -/
inductive Fold : Nat → Nat → Nat → Prop where
  | leaf (v : Nat) : Fold 1 v v
  | pair {n s t p q : Nat} : Fold n s p → Fold n t q → Fold (n+n) (s+t) (p*q)

theorem mean {n s p : Nat} (f : Fold n s p) : n^n*p ≤ s^n := by
  induction f with
  | leaf v => simp
  | @pair n s t p q _ _ a b =>
    have h := Nat.mul_le_mul a b
    calc
      _ = 4^n*((n^n*p)*(n^n*q)) := by
        rw [show n+n=2*n from by omega,Nat.pow_mul,Nat.mul_pow,Nat.mul_pow,
          show (2:Nat)^2=4 from by decide,Nat.pow_two,Nat.mul_pow]
        ac_rfl
      _ ≤ 4^n*(s^n*t^n) := Nat.mul_le_mul_left _ h
      _ = (4*(s*t))^n := by rw [Nat.mul_pow,Nat.mul_pow]
      _ ≤ ((s+t)^2)^n := Nat.pow_le_pow_left (two s t) n
      _ = (s+t)^(n+n) := by rw [← Nat.pow_mul, Nat.two_mul]

theorem balance (r : Nat) (xs : List Nat) (h : xs.length = 2^r) :
    Fold (2^r) xs.sum xs.prod := by
  induction r generalizing xs with
  | zero =>
    obtain ⟨x,rfl⟩ := List.length_eq_one_iff.mp (by simpa using h)
    simpa using Fold.leaf x
  | succ r ih =>
    rw [Nat.pow_succ] at h
    have a : (xs.take (2^r)).length = 2^r := by rw [List.length_take]; omega
    have b : (xs.drop (2^r)).length = 2^r := by rw [List.length_drop]; omega
    have v := Fold.pair (ih _ a) (ih _ b)
    rw [← List.sum_append,← List.prod_append,List.take_append_drop] at v
    rw [Nat.pow_succ,Nat.mul_two]
    exact v

private theorem sumMap (q : Nat) (xs : List Nat) :
    (xs.map (q * ·)).sum = q * xs.sum := by
  induction xs with
  | nil => simp
  | cons x xs h => simp [h, Nat.mul_add]

private theorem prodMap (q : Nat) (xs : List Nat) :
    (xs.map (q * ·)).prod = q ^ xs.length * xs.prod := by
  induction xs with
  | nil => simp
  | cons x xs h =>
    simp only [List.map_cons,List.prod_cons,List.length_cons,h,Nat.pow_succ]
    ac_rfl

/-- A finite cut in the tree of extensions. The two indices count,
respectively, the remaining powers of B in the row budget and in the
edge-product scale. Both are k at every completed vertex. A selected
leaf contributes B^k. An unused subtree contributes nothing. For an
arc with rational weight a/b, the test B*a ≤ q*b certifies its price q.
Multiplicities matter, even when several children encode the same state.

The last four fields are the available integer budget v, a list of
scaled leaf masses, and the numerator and denominator of the product of
the selected paths' exact weights. -/
inductive Cut (B : Nat) : Nat → Nat → Nat → List Nat → Nat → Nat → Prop where
  | empty (k v : Nat) : Cut B k k v [] 1 1
  | stop (k v : Nat) (hv : 0 < v) : Cut B k k v [B^k] 1 1
  | join {k l v w a b c d : Nat} {xs ys : List Nat} :
      Cut B k l v xs a b → Cut B k l w ys c d →
      Cut B k l (v+w) (xs++ys) (a*c) (b*d)
  | price {k l v a b q u d : Nat} {xs : List Nat} :
      Cut B k l v xs a b → B*u ≤ q*d → 0 < d →
      Cut B k (l+1) (q*v) (xs.map (q * ·)) (u^xs.length*a) (d^xs.length*b)
  | row {k l v w a b : Nat} {xs : List Nat} :
      Cut B k l v xs a b → v ≤ B*w → Cut B (k+1) l w xs a b

theorem budget {B k l v a b : Nat} {xs : List Nat} (c : Cut B k l v xs a b) :
    xs.sum ≤ B^k*v := by
  induction c with
  | empty => simp
  | stop k v hv =>
    simp only [List.sum_cons,List.sum_nil,Nat.add_zero]
    simpa using Nat.mul_le_mul_left (B^k) (show 1 ≤ v from hv)
  | join _ _ h g =>
    rw [List.sum_append,Nat.mul_add]
    exact Nat.add_le_add h g
  | @price k l v a b q u d xs _ _ _ h =>
    rw [sumMap]
    exact Nat.le_trans (Nat.mul_le_mul_left q h) (Nat.le_of_eq (by ac_rfl))
  | @row k l v w a b xs _ e h =>
    rw [Nat.pow_succ,Nat.mul_assoc]
    exact Nat.le_trans h (Nat.mul_le_mul_left _ e)

theorem product {B k l v a b : Nat} {xs : List Nat} (c : Cut B k l v xs a b) :
    (B^l)^xs.length * a ≤ xs.prod*b := by
  induction c with
  | empty => simp
  | stop => simp
  | join _ _ h g =>
    rw [List.length_append,List.prod_append,Nat.pow_add]
    have e := Nat.mul_le_mul h g
    exact Nat.le_trans (Nat.le_of_eq (by ac_rfl))
      (Nat.le_trans e (Nat.le_of_eq (by ac_rfl)))
  | @price k l v a b q u d xs _ e _ h =>
    rw [List.length_map,prodMap,Nat.pow_succ,Nat.mul_pow]
    have z := Nat.pow_le_pow_left e xs.length
    rw [Nat.mul_pow,Nat.mul_pow] at z
    have m := Nat.mul_le_mul h z
    exact Nat.le_trans (Nat.le_of_eq (by ac_rfl))
      (Nat.le_trans m (Nat.le_of_eq (by ac_rfl)))
  | row _ _ h => exact h

theorem denominator {B k l v a b : Nat} {xs : List Nat} (c : Cut B k l v xs a b) :
    0 < b := by
  induction c with
  | empty | stop => decide
  | join _ _ h g => exact Nat.mul_pos h g
  | price _ _ e h => exact Nat.mul_pos (Nat.pow_pos e) h
  | row _ _ h => exact h

/-- A prefix cut with dyadically many leaves bounds their geometric mean.
The integer ratio a/b is the product of the *exact* weights, with no
rounding, and v is the scaled potential at the root. -/
theorem mass {B k v a b r : Nat} {xs : List Nat} (bp : 0 < B)
    (c : Cut B k k v xs a b) (h : xs.length = 2^r) :
    (2^r)^(2^r)*a ≤ v^(2^r)*b := by
  have prod := product c
  rw [h] at prod
  have m := Nat.le_trans (mean (balance r xs h)) (Nat.pow_le_pow_left (budget c) (2^r))
  apply Nat.le_of_mul_le_mul_left _ (Nat.pow_pos (a:=B^k) (n:=2^r) (Nat.pow_pos bp))
  calc
    _ = (2^r)^(2^r) * ((B^k)^(2^r)*a) := by ac_rfl
    _ ≤ (2^r)^(2^r) * (xs.prod*b) := Nat.mul_le_mul_left _ prod
    _ = ((2^r)^(2^r)*xs.prod)*b := by ac_rfl
    _ ≤ (B^k*v)^(2^r)*b := Nat.mul_le_mul_right _ m
    _ = _ := by rw [Nat.mul_pow]; ac_rfl

/-- The hypotheses on a fixed length are an actual prefix tree and the
product identity. The latter follows on paper by summing costs over
pairs and cancelling the gap and Walsh factors. -/
def Represents (B v X T D n S : Nat) : Prop :=
  ∃ (k a b : Nat) (xs : List Nat), Cut B k k v xs a b ∧
    xs.length = 2^(2*n) ∧
    a*(D^(2*n*2^(2*n)+S)*(2^(2*n))^(2^(2*n))) =
    b*(X^(2*n*2^(2*n))*T^S)

theorem finite {B v X T D n S : Nat} (bp : 0 < B)
    (h : Represents B v X T D n S) :
    X^(2*n*2^(2*n))*T^S ≤ D^(2*n*2^(2*n)+S)*v^(2^(2*n)) := by
  obtain ⟨k,a,b,xs,hc,hlen,hprod⟩ := h
  apply Nat.le_of_mul_le_mul_left _ (denominator hc)
  rw [← hprod]
  have z := Nat.mul_le_mul_left (D^(2*n*2^(2*n)+S)) (mass bp hc hlen)
  exact Nat.le_trans (Nat.le_of_eq (by ac_rfl))
    (Nat.le_trans z (Nat.le_of_eq (by ac_rfl)))

#print axioms finite

/-- A strictly larger positive base eventually beats any constant.
This intentionally crude bound suffices for the asymptotic step. -/
private theorem escape {a b : Nat} (bp : 0 < b) (h : b < a)
    (n K : Nat) (big : b*K < n) : b^n*K < a^n := by
  have g (m : Nat) : b^m * (b+m) ≤ b*a^m := by
    induction m with
    | zero => simp
    | succ m ih =>
      have h1 : b*(b+(m+1)) ≤ (b+m)*a := by
        calc
          _ ≤ (b+m)*(b+1) := by
            rw [← Nat.add_assoc,Nat.mul_add b (b+m),Nat.mul_add (b+m),
              Nat.mul_comm b (b+m),Nat.mul_one,Nat.mul_one]
            omega
          _ ≤ _ := Nat.mul_le_mul_left _ h
      rw [Nat.pow_succ,Nat.pow_succ]
      calc
        _ = b^m*(b*(b+(m+1))) := by ac_rfl
        _ ≤ b^m*((b+m)*a) := Nat.mul_le_mul_left _ h1
        _ = (b^m*(b+m))*a := by ac_rfl
        _ ≤ (b*a^m)*a := Nat.mul_le_mul_right _ ih
        _ = _ := by ac_rfl
  apply Nat.lt_of_mul_lt_mul_left (a:=b)
  calc
    _ = b^n*(b*K) := by ac_rfl
    _ < b^n*(b+n) := Nat.mul_lt_mul_of_pos_left (by omega) (Nat.pow_pos bp)
    _ ≤ _ := g n

private theorem lift {X T D p q n M v S : Nat} (td : T ≤ D)
    (e : X^(2*n*M)*T^S ≤ D^(2*n*M+S)*v^M) (s : S*q ≤ p*n*M) :
    ((X^(2*q)*T^p)^n)^M ≤ ( (D^(2*q+p))^n * v^q )^M := by
  let z := p*n*M - S*q
  have hz : S*q+z = p*n*M := Nat.add_sub_of_le s
  have h := Nat.mul_le_mul (Nat.pow_le_pow_left e q) (Nat.pow_le_pow_left td z)
  rw [Nat.mul_pow,Nat.mul_pow,← Nat.pow_mul,← Nat.pow_mul,← Nat.pow_mul,
      ← Nat.pow_mul] at h
  have ex : 2*n*M*q = 2*q*n*M := by ac_rfl
  have ed : (2*n*M+S)*q+z = (2*q+p)*n*M := by
    rw [Nat.add_mul (2*n*M),Nat.add_assoc,hz,ex,Nat.add_mul (2*q),Nat.add_mul (2*q*n)]
  calc
    _ = X^(2*n*M*q) * (T^(S*q)*T^z) := by
      rw [ex,← Nat.pow_add,hz,Nat.mul_pow,Nat.mul_pow,← Nat.pow_mul,← Nat.pow_mul,
        ← Nat.pow_mul,← Nat.pow_mul]
      simp only [Nat.mul_assoc]
    _ = X^(2*n*M*q)*T^(S*q)*T^z := by ac_rfl
    _ ≤ D^((2*n*M+S)*q)*v^(M*q)*D^z := h
    _ = D^((2*n*M+S)*q+z)*v^(M*q) := by rw [Nat.pow_add]; ac_rfl
    _ = _ := by
      rw [ed,Nat.mul_pow,← Nat.pow_mul,← Nat.pow_mul,← Nat.pow_mul,Nat.mul_comm M q]
      simp only [Nat.mul_assoc]

/-- With the same root potential for all n, a strict power test implies
an eventual lower bound for the mean cost. No logarithms are needed. -/
theorem eventual {B v X T D p q : Nat} (S : Nat → Nat) (bp : 0 < B)
    (dp : 0 < D) (td : T ≤ D) (hp : D^(2*q+p) < X^(2*q)*T^p)
    (h : ∀ n, 0 < n → Represents B v X T D n (S n)) :
    ∃ N, ∀ n, N < n → p*n*2^(2*n) < S n*q := by
  refine ⟨D^(2*q+p)*v^q, ?_⟩
  intro n big
  have en := escape (Nat.pow_pos dp) hp n (v^q) big
  have pos : 0 < n := Nat.lt_of_le_of_lt (Nat.zero_le _) big
  apply Nat.lt_of_not_ge
  intro hbad
  have up := lift td (finite bp (h n pos)) hbad
  have ne : 2^(2*n) ≠ (0:Nat) := Nat.ne_of_gt (Nat.pow_pos (by decide))
  exact Nat.not_lt_of_ge ((Nat.pow_le_pow_iff_left ne).mp up) en

#print axioms eventual

end PrefixMass
