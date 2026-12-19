import Std

/-!
Logic of saturation and the tower thresholds. The geometric inputs are supplied
as hypotheses, not asserted as results of this file. A generically zero section
is zero by torsion-freeness. Membership in the generic subspace means that a
nonzero denominator can clear it into the submodule. Saturation removes it.
-/
namespace Standalone117
universe u v w
structure LatticeData (F : Type u) (G : Type v) (R : Type w) where
  zeroF : F
  zeroG : G
  generic : F → G
  action : R → F → F
  nonzero : R → Prop
  fieldMem : F → Prop
  genericMem : G → Prop
  faithful : ∀ x, generic x = zeroG → x = zeroF
  compatible : ∀ x, fieldMem x → genericMem (generic x)
  canClear : ∀ x, genericMem (generic x) → ∃ a, nonzero a ∧ fieldMem (action a x)
  saturated : ∀ a x, nonzero a → fieldMem (action a x) → fieldMem x

def ZeroSpace {F G R} (L : LatticeData F G R) : Prop := ∀ y, L.genericMem y → y = L.zeroG
def FullSpace {F G R} (L : LatticeData F G R) : Prop := ∀ y, L.genericMem y

theorem zero_branch {F G R} (L : LatticeData F G R) (hz : ZeroSpace L) :
    ∀ x, L.fieldMem x → x = L.zeroF := by
  intro x hx
  exact L.faithful x (hz (L.generic x) (L.compatible x hx))

theorem full_branch {F G R} (L : LatticeData F G R) (hf : FullSpace L) :
    ∀ x, L.fieldMem x := by
  intro x
  obtain ⟨a, ha, hx⟩ := L.canClear x (hf (L.generic x))
  exact L.saturated a x ha hx

theorem matched_alternatives {F G E H R} (L : LatticeData F G R) (S : LatticeData E H R)
    (simple : ZeroSpace L ∨ FullSpace L)
    (matchingZero : ZeroSpace L → ZeroSpace S) (matchingFull : FullSpace L → FullSpace S) :
    ((∀ x, L.fieldMem x → x = L.zeroF) ∧ (∀ x, S.fieldMem x → x = S.zeroF)) ∨
    ((∀ x, L.fieldMem x) ∧ (∀ x, S.fieldMem x)) := by
  rcases simple with hz | hf
  · exact Or.inl ⟨zero_branch L hz, zero_branch S (matchingZero hz)⟩
  · exact Or.inr ⟨full_branch L hf, full_branch S (matchingFull hf)⟩

/-- The first index present in each tower. These four closure requirements are
    the actual four nonzero charge spans, once established geometrically. -/
def TailClosed (b s v : Nat) : Prop :=
  (∀ n, v ≤ n → s ≤ n) ∧ (∀ n, s ≤ n → b ≤ n) ∧
  (∀ n, s ≤ n → v ≤ n+1) ∧ (∀ n, b ≤ n → s ≤ n+1)

theorem tail_classification (b s v : Nat) :
    TailClosed b s v ↔ ∃ i j : Nat, i ≤ 1 ∧ j ≤ 1 ∧ s = b+i ∧ v = s+j := by
  constructor
  · rintro ⟨h1,h2,h3,h4⟩
    have h₁ := h1 v (Nat.le_refl v)
    have h₂ := h2 s (Nat.le_refl s)
    have h₃ := h3 s (Nat.le_refl s)
    have h₄ := h4 b (Nat.le_refl b)
    exact ⟨s-b,v-s,by omega,by omega,by omega,by omega⟩
  · rintro ⟨i,j,hi,hj,hs,hv⟩
    unfold TailClosed
    exact ⟨by omega,by omega,by omega,by omega⟩

theorem four_form_suffices (b s v : Nat) (h : TailClosed b s v) (present : v = 0) :
    b = 0 ∧ s = 0 := by
  rcases (tail_classification b s v).mp h with ⟨i,j,hi,hj,hs,hv⟩
  omega
end Standalone117
