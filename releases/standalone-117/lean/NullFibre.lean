import Std

/- A Smith diagonal over the pinned DVR has already been supplied by the
   mathematical argument. On the divisor its unit block is the identity
   and its uniformizer block is zero. Here we prove what its kernel is;
   we do not assume that an arbitrary change of fibre preserves a kernel. -/
namespace Standalone117.NullFibre

variable {k : Type} [Zero k]

abbrev Field (k : Type) (u n : Nat) := (Fin u → k) × (Fin n → k)

def reduced {u n : Nat} (x : Field k u n) : Field k u n := (x.1, fun _ => 0)

def Kernel (k : Type) [Zero k] (u n : Nat) :=
  { x : Field k u n // reduced x = ((fun _ => 0), (fun _ => 0)) }

def fromWave {u n : Nat} (w : Fin n → k) : Kernel k u n :=
  ⟨((fun _ => 0), w), rfl⟩

def toWave {u n : Nat} (x : Kernel k u n) : Fin n → k := x.val.2

theorem to_from {u n : Nat} (w : Fin n → k) :
    toWave (fromWave (u := u) w) = w := rfl

theorem from_to {u n : Nat} (x : Kernel k u n) :
    fromWave (toWave x) = x := by
  apply Subtype.ext
  apply Prod.ext
  · exact (congrArg Prod.fst x.property).symm
  · rfl

theorem kernel117 (x : Kernel k 73400064 256) : fromWave (toWave x) = x :=
  from_to x

#print axioms kernel117
end Standalone117.NullFibre
