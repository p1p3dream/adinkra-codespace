# P05: Exact chiral completion criterion for an unbalanced four-slot capacity

For capacity (3,1) or (1,3), a given off-diagonal X admits a trace-free Hermitian chiral lift **if and only if** the two spectator slices have common internal support of dimension at most two. This is an isolated completion: the constructed diagonal entries need not solve the other tensor or Schur equations.

Let f be the rank of the vertical stack of X0 and X1. Necessity follows from the [signed support bound](p05_doublet_carrier_exterior_signed_support-20261202.md). Its stated assumption rank(X) ≥ 2 does not leave another case: if rank(X) ≤ 1, each slice has rank at most one, so f ≤ 2 automatically.

For sufficiency, choose any four-by-two matrix V whose columns span a two-plane containing the images of both slice adjoints. No orthonormalization is required. In spectator order put D=diag(V,V); return its rows to the literal order for the right tensor. Then C=X D(D†D)⁻¹ satisfies X=C D†. On the four-dimensional two-spectator, two-internal space take

* J=I−2oo†, o=(1,0,0,1)ᵀ, for signature (3,1);
* its negative for signature (1,3);
* J=diag(I₂,−I₂) for signature (2,2).

All three J have zero partial trace. In the first case the two diagonal two-by-two blocks sum to 2I₂−2I₂. Now put L=[C J⁻¹; D] (vertical stacking) and H=L J L†. Its off-diagonal is C D†=X; its bottom block has partial trace V Tr_sp(J) V†=0. Since D has full column rank, H has exactly the inertia of J on its image.

This also proves sufficiency for balanced capacity on f≤2. It does not claim that f≤2 is necessary in the balanced case. Semidefinite capacity, by contrast, requires X=0.

[Constructive checker](../../../scripts/offshell11/p05_six_chiral_small_support.py) · [Exact witnesses in both spectator orderings](six-chiral-small-support-20261202.json)
