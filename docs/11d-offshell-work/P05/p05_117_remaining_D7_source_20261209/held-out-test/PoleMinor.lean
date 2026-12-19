import Std
/- Arithmetic only. The signed physical inputs, coefficient-map reduction,
   and the geometric implications are external to this check. -/
namespace Standalone117.PoleMinor
def p : Nat := 65521
def pivots : List Nat :=
  [44728, 52030, 63006, 10843, 53340, 59632, 20524, 51124, 497, 49112,
   63018, 38340, 53229]
theorem retained : (pivots.foldl Nat.mul 1) % p = 61590 := by decide
theorem oldPivot : (61590 * 841) % p = 35600 := by decide
theorem heldValue : (52326 + 21827) % p = 8632 := by decide
theorem signedSchur : (22132 + 41695) % p = 63827 := by decide
theorem nonzeroMinor : ((pivots.foldl Nat.mul 1) * (22132 + 41695)) % p = 41493 ∧
    ((pivots.foldl Nat.mul 1) * (22132 + 41695)) % p ≠ 0 := by decide
end Standalone117.PoleMinor
