import Std

/- Integer interface to the continuous proof. Voltages at fronts are in pV.
   The C++/calculus premises are one-sided implications on a single strip.
   No axiom of continuous dynamics is introduced here. -/
namespace Race
def goal : Nat := 480000000000
def initial : Nat := 10000000000

def rel (upper : Bool) (actual front : Nat) : Prop :=
  if upper then actual ≤ front else front ≤ actual ∨ goal ≤ actual

def bill (upper : Bool) (d f g k : Nat) : Prop :=
  if upper then g*d ≤ f*d + k + d else f*d + k ≤ g*d + d

-- Initial front, initial observation, terminal front, terminal observation,
-- sum of rate times width, number of roundings.
inductive Chain (u : Bool) (d : Nat) :
    Nat → Nat → Nat → Nat → Nat → Nat → Prop where
  | stop (a f) : Chain u d f a f a 0 0
  | step {a b c f g h k m n : Nat}
      (localRule : rel u a f → rel u b g) (charge : bill u d f g k)
      (rest : Chain u d g b h c m n) : Chain u d f a h c (k+m) (n+1)

theorem transport {u d f a g b m n} (h : Chain u d f a g b m n) :
    rel u a f → rel u b g := by
  induction h with
  | stop => exact id
  | step rule _ _ ih => exact fun x => ih (rule x)

theorem upperSum {d f a g b m n} (h : Chain true d f a g b m n) :
    g*d ≤ f*d + m + n*d := by
  induction h with
  | stop => simp
  | step _ pay _ ih =>
    simp only [bill, if_true] at pay
    rw [Nat.add_mul, Nat.one_mul]
    omega

theorem lowerSum {d f a g b m n} (h : Chain false d f a g b m n) :
    f*d + m ≤ g*d + n*d := by
  induction h with
  | stop => simp
  | step _ pay _ ih =>
    simp [bill] at pay
    rw [Nat.add_mul, Nat.one_mul]
    omega

structure Limit where
  lo : Nat
  hi : Nat
  clock : Nat
  n : Nat
  m : Nat
  cut : Nat
  steps : Nat
  mass : Nat
  den : Nat
  deriving Repr

-- t is the ceiling of the first virtual event time in 10^-12 ps.
-- z measures the other drop 2*q.steps/q.den ps later, saturated at goal.
-- The arithmetic front g always includes the full last increment.
def Evidence (u : Bool) (q : Limit) (t z : Nat) : Prop :=
  ∃ a b f g, rel u a initial ∧ t ≤ q.clock ∧
    Chain u 1000000 initial a f b q.m q.n ∧
    Chain u q.den f b g z q.mass q.steps

def safe (q : Limit) : Bool :=
  decide (0 < q.den ∧ q.steps = q.den ∧ q.clock ≤ 13929857472107 ∧
    initial*1000000 + q.m + q.n*1000000 ≤ q.cut*1000000 ∧
    q.cut*q.den + q.mass + q.steps*q.den < goal*q.den)

def fails (q : Limit) : Bool :=
  decide (0 < q.den ∧ q.steps ≤ q.den ∧
    q.cut*1000000 + q.n*1000000 ≤ initial*1000000 + q.m ∧
    goal*q.den + q.steps*q.den ≤ q.cut*q.den + q.mass)

theorem success {q t z} (ok : safe q = true) (e : Evidence true q t z) :
    t ≤ 13929857472107 ∧ z < goal := by
  unfold safe at ok
  obtain ⟨_, _, clock, first, last⟩ := of_decide_eq_true ok
  obtain ⟨a,b,f,g,h,ht,A,B⟩ := e
  have hz : z ≤ g := transport B (transport A h)
  have s := upperSum A
  have v := upperSum B
  have hf : f ≤ q.cut := by omega
  have u := Nat.mul_le_mul_right q.den hf
  have hg : g < goal := Nat.lt_of_mul_lt_mul_right (by omega : g*q.den < goal*q.den)
  exact ⟨Nat.le_trans ht clock, Nat.lt_of_le_of_lt hz hg⟩

theorem failure {q t z} (bad : fails q = true) (e : Evidence false q t z) :
    goal ≤ z := by
  unfold fails at bad
  obtain ⟨pos, _, first, last⟩ := of_decide_eq_true bad
  obtain ⟨a,b,f,g,h,_,A,B⟩ := e
  have hz : g ≤ z ∨ goal ≤ z := transport B (transport A h)
  have s := lowerSum A
  have v := lowerSum B
  have hf : q.cut ≤ f := by omega
  have u := Nat.mul_le_mul_right q.den hf
  have hg : goal ≤ g := Nat.le_of_mul_le_mul_right (by omega : goal*q.den ≤ g*q.den) pos
  omega

structure Band where
  lo : Nat
  hi : Nat
  maxY : Nat
  limits : List Limit

-- Ceilings of continuous coordinates. Except at the global lower limit
-- each cell owns its right edge and excludes the left edge.
def inside (base l r x : Nat) : Prop :=
  (l < x ∨ (x = l ∧ l = base)) ∧ x ≤ r

def loads : Nat → List Limit → Bool
  | l, [] => l == 10500000
  | l, q::qs => decide (l = q.lo ∧ l < q.hi) && safe q && loads q.hi qs

def bands : Nat → List Band → Bool
  | l, [] => l == 930000
  | l, b::bs =>
    decide (l = b.lo ∧ l < b.hi ∧ min 666050 (b.hi - 167900) ≤ b.maxY)
    && loads 9500000 b.limits && bands b.hi bs

theorem findLoad {c l qs} (ok : loads l qs = true)
    (inC : inside 9500000 l 10500000 c) :
    ∃ q ∈ qs, inside 9500000 q.lo q.hi c ∧ safe q = true := by
  induction qs generalizing l with
  | nil =>
    simp [loads] at ok
    unfold inside at inC
    omega
  | cons q qs ih =>
    simp only [loads, Bool.and_eq_true, decide_eq_true_eq] at ok
    unfold inside at inC
    by_cases p : c ≤ q.hi
    · exact ⟨q, List.mem_cons_self, by unfold inside; omega, ok.1.2⟩
    · obtain ⟨a,h,i,s⟩ := ih ok.2 (by unfold inside; omega)
      exact ⟨a,List.mem_cons_of_mem _ h,i,s⟩

def fits (x y c : Nat) (b : Band) (q : Limit) : Prop :=
  inside 683950 b.lo b.hi x ∧ y ≤ b.maxY ∧ inside 9500000 q.lo q.hi c

theorem locate {x y c l bs} (ok : bands l bs = true)
    (inX : inside 683950 l 930000 x) (inY : y ≤ 666050 ∧ y + 167900 ≤ x)
    (inC : inside 9500000 9500000 10500000 c) :
    ∃ b ∈ bs, ∃ q ∈ b.limits, fits x y c b q ∧ safe q = true := by
  induction bs generalizing l with
  | nil =>
    simp [bands] at ok
    unfold inside at inX
    omega
  | cons b bs ih =>
    simp only [bands, Bool.and_eq_true, decide_eq_true_eq] at ok
    unfold inside at inX
    by_cases p : x ≤ b.hi
    · obtain ⟨q,h,i,s⟩ := findLoad ok.1.2 inC
      exact ⟨b,List.mem_cons_self,q,h,⟨by unfold inside; omega,by omega,i⟩,s⟩
    · obtain ⟨a,h,q,k,i,s⟩ := ih ok.2 (by unfold inside; omega)
      exact ⟨a,List.mem_cons_of_mem _ h,q,k,i,s⟩

set_option maxRecDepth 10000
set_option maxHeartbeats 4000000

-- LEDGER

theorem checked : bands 683950 table = true := by decide +kernel
theorem rejected : fails witness = true := by decide +kernel
theorem aperture : witness.steps = 24998 ∧ witness.den = 25000 ∧
    100000 * 2 * witness.steps = 199984 * witness.den := by decide +kernel

/-- All effective gate ceilings (µV), and A load ceilings (micro-fF).
The gate conditions follow from d ≥ 227.9 mV and the physical mismatch box. -/
theorem all_inputs (x y c t z : Nat)
    (hx : 683950 ≤ x ∧ x ≤ 930000) (hy : 420000 ≤ y ∧ y ≤ 666050)
    (joint : y + 167900 ≤ x) (hc : 9500000 ≤ c ∧ c ≤ 10500000)
    (physics : ∀ b ∈ table, ∀ q ∈ b.limits, fits x y c b q → Evidence true q t z) :
    t ≤ 13929857472107 ∧ z < 480000000000 := by
  obtain ⟨b,h,q,k,i,s⟩ := locate (x:=x) (y:=y) (c:=c) checked
    (by unfold inside; omega) ⟨hy.2,joint⟩ (by unfold inside; omega)
  exact success s (physics b h q k i)

theorem bad_input {t z} (physics : Evidence false witness t z) :
    480000000000 ≤ z ∧ 100000 * 2 * witness.steps = 199984 * witness.den :=
  ⟨failure rejected physics, aperture.2.2⟩

-- These damaged certificates must not validate.
theorem gap_rejected : bands 683950 table.tail = false := by decide +kernel
theorem erased_progress_rejected : fails { witness with mass := 0 } = false := by
  decide +kernel
theorem overload_rejected :
    (table.head?.bind (fun b => b.limits.head?)).map
      (fun q => safe { q with clock := 30000000000001 }) = some false := by
  decide +kernel

#print axioms all_inputs
#print axioms bad_input
end Race
