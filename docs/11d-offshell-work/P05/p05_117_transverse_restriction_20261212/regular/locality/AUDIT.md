# Two independent locality controls

The [first check](window.rs) reads the signed-degree support from the archived Bott table and the slot dimensions from the ordinary comparator. It enumerates all allowed intervals of width at most seven, rejects the incorrect unshifted dual, and checks the Hom extension bounds. It does not perform a physical rank replay.

## A proof without any Bott computation

The ordinary polynomial complex B gives a nonzero punctured hypercohomology class of degree 1: in degree 1 take a constant nonzero vector in the metric-gauge dual slot. The outgoing map sees only the two-form part. The incoming map has entries in the maximal ideal, so the class is nonzero on the affine base. It stays nonzero on the puncture since the first local cohomology of B can only begin at degree 11−4=7. In the dual B^∨ the same argument on the corresponding dualized vector slot gives degree 2 (the cokernel of the transpose into the gauge slot, with outgoing map supported only on the two-form slot). Local support there starts at 11−3=8.

Any other finite free F in [l,r] of width ≤7 realizing M has l ≤ 0 ≤ r. If r=0 then punctured degree 1 is impossible since 10+l ≥ 3. If l ≥ −1 then its dual cannot have punctured degree 2 since 10−r ≥ 3. Thus l ≥ −6 and r ≤ 5 as well. In both directions between F and B the least Hom degree is at least −9. Lift the two inverse maps as in the main proof. Their composite on B is homotopic to the identity, so B is at least a retract. Reduction modulo the maximal ideal forces F to cover every nonzero degree of B. This leaves only [−4,3]. This second proof needs no assumption of self-duality of the bundle, only the ordinary punctured comparison. The [independent calculation](independent.rs) checks all 36 intervals including the impossible l=0 ones and rebuilds the dimensions from the tensor types, not the archived dimension list.

## Short obstruction specific to a single free matrix

Such a square matrix would have determinant a unit times δ^256 over the regular local ring by the prescribed divisor and generic length. Its cokernel has depth at least ten by the free resolution, so equals the direct image of its restriction off zero by local cohomology. That image is the reflexive wave hull. Its minimal generator count is 1144+1408+330=2882 from the three bottom weights. After unit cancellation the resulting matrix would have size 2882 with entries in the maximal ideal. Its determinant must vanish to order at least 2882, contradicting order 512. This argument does not extend to arbitrary complexes with ghosts or nonfree terms.

Reproduce the integer checks with `sh check.sh`. The [second output](independent.log) records the exclusions. The inputs, the ordinary normal comparison hypothesis and the precise limits are in [the main note](README.md).
