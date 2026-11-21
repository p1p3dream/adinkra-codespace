# Left-D scalar filters: precise generic stopping argument

Date: 2026-10-31. This is an analytic scope audit, not a new matrix calculation.

At generic nonnull momentum, the saved rank-120 projector selects one copy `W` of the irreducible Spin(10) three-form representation `Lambda³(10)`, dimension 120, from the two equivalent `q=±6` copies. The full image is `W tensor R`, where `R` is the spectator factor of dimension 65,536. The rank and one-copy claim are established by the exact projector identity and trace in the [rank-120 proof](adynkra-11d-scalar-120-quotient-preflight-proof-20260913.md).

Any polynomial built only from Lorentz-scalar left-D operators such as `B8(D,p)`, `q²(D,p)`, and `s=p²` acts at fixed nonnull momentum as `T tensor 1_R`. It is Spin(10)-equivariant. The restriction `T:W→Cl(D)` is either zero or injective, since its kernel is a Spin(10) subrepresentation of irreducible `W`. If `T` is injective, then `T tensor 1_R` is injective. Hence annihilating **any nonzero generic image vector** forces `T` to annihilate the entire generic rank-120 image. This conclusion does not require `T` to preserve `W`; equivalent 120 copies in the target do not change the kernel argument.

The statement has a strict limit. A map can be nonzero and injective generically but have a nontrivial kernel after reduction modulo the null uniformizer `s`. Generic Schur theory alone therefore cannot rule out a filter that kills the scalar **only in the intrinsic null fiber** while retaining another reduced type. To obtain that stronger result, one must show the operator preserves the integral image lattice and acts there by a single `O`-scalar, or compute its induced Smith action on `I/sI`. This matters particularly for `B8`, which may mix the selected 120 copy with another equivalent 120 copy. The operators `q²` and `s` are scalar on the generic selected copy, but `B8` requires an exact multiplicity-space check.

A bounded next computation is the `2×2` exact `B8` matrix on the `q=±6` Spin(10) 120 multiplicity space at `p²=1`, using one highest vector in each copy. Test whether the selected `Fhat` line is invariant and, if it is, determine its scalar eigenvalue and integral `s` valuation. If it is not invariant, compute the resulting two-line lattice map before claiming a null stopping theorem.

This argument concerns left-D scalar filters only. It does not exclude right-charge or spectator operators, source submodules, gauge/equation quotients, or a different image carrier.
