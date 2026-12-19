# The literal metric has no pure degree-five radical annihilator

**Result.** The full scalar-coefficient \(\Lambda^5(16)\) map \(a\mapsto a\,d_kx\) is injective, where \(x=\Phi(\ell^2)\) is the actual metric representative. A compact orbit calculation reaches rank \(4368/4368\) from the degree-six Euler seed at one active pure point. Thus **no linear combination of pure five-letter radical words** is genuine gauge on this metric class. This does not resolve relations with active-matrix coefficients.

## Actual output and the compact orbit

As in the [literal five-radical certificate](p05_full32_nonminimal_metric_five_radical_euler-20261203.md), \(d_k R_J x=-R_Jd_kx\) for five letters. Count zero has no \(H^3\), so the Euler kernel is exactly the genuine gauge criterion. The active-only \(\lambda\) ring is the one-quadratic coordinate ring, as all mixed and radical terms of the pure-spinor equations vanish there. The smaller map tested here retains only the degree-one theta output of the five derivatives, obtained from the \(\theta^6\) Euler seed. Higher momentum orders would have higher theta degree and cannot change this projection. Injectivity of this smaller map implies injectivity of the whole degree-five pure word map.

Keep the Majorana archive frame and \(\lambda_*=e_{16}+i e_{18}\). The exact six-block seed evaluation gives the 16 covector rows in the active theta slot, each indexed by the 4368 exterior words. We do not read the value in a basis of all fields. We instead close the row span under the actual transverse compact Lie algebra. The metric tensor \(\ell^2\), its Euler source, the fixed momentum and the active-only restriction are compact-covariant, with \(\ell^2\) a compact scalar. The theta-one projection is also equivariant. Hence its kernel is compact-stable. All compact translates of the evaluated covectors annihilate that kernel; full span proves zero kernel.

## Finite certificate and characteristic-zero implication

Work modulo \(65521\) with \(i=24297\); the active point remains pure. On the radical charge spinor, choose the four commuting Cartan operators \(i\Gamma_2\Gamma_3,\ldots,i\Gamma_8\Gamma_9\). Their simultaneous eigenlines give the signed weights \((\pm1,\pm1,\pm1,\pm1)\). The checker constructs the basis and its inverse from the Cartan projectors and verifies they are inverse modulo the prime. The sixteen degree-one output rows are transformed into the exterior basis at once.

Projection to the exact Cartan weights of \(\Lambda^5(16)\) yields 512 weight blocks and initial span of rank 192. For each of the eight positive and negative simple roots, project the literal compact bivector matrices to the corresponding root weight and use the resulting exterior word map between the weight blocks. The resulting stabilized rank is **4368**, with every block full. No test of isolated five-letter input words is being substituted for the span test.

The computation is an exact characteristic-zero *lower* bound. All seed coefficients are reductions of the same algebraic evaluation on the pure point. The omitted common scales in that coefficient circuit and the Cartan projector denominators are units at the chosen prime. Projecting to weights, applying the compact generators, and taking linear combinations are all operations with lifts over the localized Gaussian coefficient ring. In particular the higher exterior Cartan weights lie between \(-5\) and \(5\) in each coordinate, so the weight separation denominators are units. The row-space certificate is full over the residue field, hence the corresponding span has full rank over characteristic zero. No upper rank inference is taken from a modular deficit. There is no nontrivial pure relation at this degree to test against the cubic kernel.

## Scope of the active-matrix continuation

This result is for scalar coefficients multiplying the pure radical words, not for the full degree-five left ideal over the active \({\rm Mat}_{256}\). The latter really is a different, larger problem. For example, the count-zero complex reduces after one active corner to 256 coefficient copies of the single active-quadric ring \(R_a\). The active differential is a linear Clifford matrix factorization; before reduction \(d_{\rm act}^2\) is the active quadric times a unit. It is exact over the quadric: if \(d_{\rm act}\tilde y=f z\) for the nonzero quadric \(f\), then applying \(d_{\rm act}\) and cancelling \(f\) gives \(\tilde y=d_{\rm act}z\) in a normalization with square \(f\). Thus the image of the ghost-three differential in that corner has dimension
\[
 256\big(\dim (R_a)_3-\dim (R_a)_2+\dim (R_a)_1-\dim (R_a)_0\big)
 =256(800-135+16-1)=174080 .
\]
The domain with one active matrix row and all five-words has dimension \(256\cdot4368=1118208\). Hence the mixed kernel in that row has dimension **at least 944128**. This is a dimension bound, not a certified mixed relation or a rank calculation of that kernel. The pure result and the previous sixth-power cubic-compatible construction remain distinct from any such mixed continuation or from simultaneous covariance for nine rotations.

[Exact compact orbit certificate](p05_full32_nonminimal_metric_pure_degree5_annihilator-20261203.json) |
[Checker](../../../scripts/offshell11/p05_full32_nonminimal_metric_pure_degree5_annihilator.py).
