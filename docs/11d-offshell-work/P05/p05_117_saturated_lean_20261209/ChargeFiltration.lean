import Std

/-! A directed edge denotes inclusion of the entire target summand in the
span of charges on the source summand. This convention is justified by
rotation stability and multiplicity one. The length-33 condition is supplied
by the exterior algebra of the 32 charges on the zero-momentum fibre. -/
namespace WaveVertex
inductive V | form | spin | tensor deriving DecidableEq
open V
def odd : V → Bool | spin => true | _ => false
inductive Path (edge : V → V → Prop) : Nat → V → V → Prop
  | here (u) : Path edge 0 u u
  | step {k u v w} : edge u v → Path edge k v w → Path edge (k+1) u w

theorem cycling {edge : V → V → Prop} {u v : V}
    (go : edge u v) (back : edge v u) (k : Nat) :
    Path edge (2*k+1) u v := by
  induction k with
  | zero => exact .step go (.here v)
  | succ k ih =>
    have h := Path.step go (Path.step back ih)
    rw [show 2*(k+1)+1 = 2*k+1+1+1 by omega]; exact h

def allowed : V → V → Prop
  | form, spin => True
  | spin, tensor => True
  | _, _ => False

theorem exact_edges {edge : V → V → Prop}
    (nil33 : ∀ u v, ¬Path edge 33 u v)
    (parity : ∀ u v, edge u v → odd u ≠ odd v)
    (fs : edge form spin) (st : edge spin tensor) :
    ∀ u v, edge u v ↔ allowed u v := by
  have nsf : ¬edge spin form := fun sf => nil33 form spin (cycling fs sf 16)
  have nts : ¬edge tensor spin := fun ts => nil33 spin tensor (cycling st ts 16)
  intro u v
  cases u <;> cases v <;> simp_all [allowed] <;> exact fun h => parity _ _ h rfl


def Reach (e : V → V → Prop) : Nat → V → V → Prop
  | 0, x, y => x = y
  | k+1, x, y => ∃ t, e x t ∧ Reach e k t y

theorem reach_path {e : V → V → Prop} {k u v} :
    Reach e k u v ↔ Path e k u v := by
  induction k generalizing u v with
  | zero => constructor
            · intro h; change u = v at h; subst v; exact .here u
            · intro h; cases h; rfl
  | succ k ih =>
    constructor
    · rintro ⟨_,a,p⟩; exact .step a (ih.mp p)
    · intro h; cases h with | step a p => exact ⟨_,a,ih.mpr p⟩

theorem exists_vertex {p : V → Prop} : (∃ u, p u) ↔ p form ∨ p spin ∨ p tensor := by
  constructor
  · rintro ⟨u,h⟩; cases u <;> simp_all
  · rintro (h|h|h)
    · exact ⟨form,h⟩
    · exact ⟨spin,h⟩
    · exact ⟨tensor,h⟩

theorem exact_layers (e : V → V → Prop) (he : ∀ u v, e u v ↔ allowed u v) :
    (∀ v, (∃ u, Path e 1 u v) ↔ (v = spin ∨ v = tensor)) ∧
    (∀ v, (∃ u, Path e 2 u v) ↔ v = tensor) ∧
    (∀ u v, ¬Path e 3 u v) := by
  refine ⟨?_,?_,?_⟩
  · intro v; cases v <;> simp [← reach_path, Reach, exists_vertex, he, allowed]
  · intro v; cases v <;> simp [← reach_path, Reach, exists_vertex, he, allowed]
  · intro u v; cases u <;> cases v <;> simp [← reach_path, Reach, exists_vertex, he, allowed]
end WaveVertex
