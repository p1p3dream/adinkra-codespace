# A uniform vertex bound for physical reachability on arbitrary coefficient modules

20 November 2026. Keep the unchanged frozen source and the actual selected equation operator. On **any** central coefficient module \(B\), the failure of the frozen curvature extraction to reach all selected equation solutions is killed by \((q)+\mathfrak m^{31}\), where \(q=p^2\) and \(\mathfrak m=(p)\). The exponent is a uniform upper bound, not a claim of sharpness. A related intermediate module has exactly **98** vertex torsion classes and sharp annihilator \(\mathfrak m^2\).

The [direct curvature-domain factorization](physical-fk-frozen-arbitrary-base-direct-bound-20261120.md) improves the reachability exponent from 31 to 20. The intermediate 98-class calculation and the independent central stable-identity estimate below retain their original scope.

## The modules and the defect on arbitrary \(B\)

Take \(S=\mathbf Q(i)[p_0,\ldots,p_{10}]\), \(R=S/(q)\), the literal ordinary extraction \(F:H\to P\), and the selected equation map \(E:P\to Q\). Put \(C_F=\operatorname{coker}F\), \(C_{EF}=\operatorname{coker}(EF)\), \(C=\operatorname{coker}E\), \(\mathcal T=C[q]\), and \(\bar C=C/\mathcal T\). The ambient \(P,Q\) are finite free central PBW coefficient modules. The [polynomial factorization](physical-fk-selected-equation-q-factorization-20261120.md) gives \(HE=qI_P\); \(q\,I_{\bar C}\) factors through a free central module.

The actual reachability boundary is
\[
\delta_B:\operatorname{Tor}_1^S(C,B)=\ker(E\otimes B)
       \longrightarrow C_F\otimes B.
\]
It comes from \(0\to C_F\to C_{EF}\to C\to0\). Its image is exactly the quotient of all ambient selected solutions by the curvatures actually produced by the frozen source on \(B\). No flatness of \(B\) is assumed. The identity \(HE=qI_P\) kills every such ambient solution by \(q\). It does not by itself remove the reachability defect at the vertex.

## Exactly 98 vertex classes after reducing the saturated quotient

The free presentation of \(C\) has length one, so \(H^1_{\mathfrak m}(C)=H^2_{\mathfrak m}(C)=0\). The sequence \(0\to\mathcal T\to C\to\bar C\to0\) gives
\[
H^1_{\mathfrak m}(\bar C)\simeq H^2_{\mathfrak m}(\mathcal T).
\]
The right side is killed by \(q\). Since \(\bar C\) is torsion-free and \(q\) is a nonzerodivisor on it, the sequence for reduction modulo \(q\) identifies \(H^0_{\mathfrak m}(\bar C/q\bar C)\) with this same module, up to the normal grading shift.

By the [actual top exterior isomorphism](physical-fk-frozen-null-top-volume-readout-20261119.md), \(H^2_{\mathfrak m}(\mathcal T)\) is the direct sum of the first sheaf cohomologies of the three ordinary bundles on the projective quadric. The [complete Weyl-wall calculation](adynkra-11d-physical-module-regularity-20260912.md#2-complete-cohomology-with-a-finite-wall-argument) gives no Maxwell space, a single 32-dimensional Rarita space, and two consecutive Einstein spaces of dimensions 11 and 55. Thus the total dimension is \(98\) and \(\mathfrak m^2\) kills it.

The exponent two is sharp. Graded local duality pairs the two Einstein spaces with the top \(\operatorname{Ext}^9_S\) of the ordinary Weyl module. The [finite Weyl resolution](adynkra-11d-weyl-finite-gauge-resolution-20260912.md) is linear and has its sole last free generator band of dimension 55. The top dual Ext is therefore generated in the corresponding **single** degree. Its independent 11-dimensional adjacent band cannot be a second primitive generator; multiplication by the linear momenta onto it is nonzero. Dualizing back, multiplication from the vector 11 to the adjoint 55 is nonzero, and equivariance makes it the exterior product \(V\otimes V\to\Lambda^2 V\) up to a nonzero scalar. Irreducibility of the linear momenta excludes any nonzero linear annihilator, giving the exact ideal \(\mathfrak m^2\). These 98 classes belong to \(\bar C/q\bar C\), not to the ordinary \(256\)-state physical fibre or to \(\mathcal T\) itself.

## A degree-23 central factorization through a free module

Let \(N=\ker(Q\to\bar C)\). Because \(q\) is injective on \(\bar C\), the reduced sequence \(0\to N_R\to Q_R\to\bar C_R\to0\) is exact. Here a subscript \(R\) denotes reduction modulo \(q\). It is locally split as central modules at each nonzero null point by the actual normal equation calculation. In particular the reduced kernel bundle is transported by Lorentz transformations on the punctured cone.

At the reference null point choose a constant linear projector on the free coefficient space \(Q_*\) with kernel \(N_*\) and inducing the identity on its quotient. On a chart \(a=(p_0+p_1)/2\ne0\), transport it by \(g(a,z)\Pi_*g(a,z)^{-1}\) using the [literal null chart matrices](physical-fk-selected-S0-global-lift-20261120.md#a-regular-chart-identity). This uses the chart matrices as a change of tensor coordinates, not the changed retained-S0 equations. Set \(\tau^2=a\). Each vector exterior factor costs at most \(\tau^{-2}\) in either direction, since the polar part of the vector matrix has rank one. Each spinor factor costs at most \(\tau^{-1}\). The external equation rows contain at most two vector factors and one spinor factor, including the double-form metric selector. The coefficient part is a Weyl PBW exterior power on 32 spinors, so the pole is bounded by \(\tau^{-\min(i,32-i)}\) in PBW degree \(i\), using exterior duality and determinant one. Each side of the conjugation therefore costs at most \(\tau^{-21}\). Averaging the two signs of \(\tau\) descends to the chart, and multiplication by \(a^{21}\) gives a polynomial matrix \(L\) on \(Q_R\).

The matrix \(L\) kills \(N_R\) globally: its restriction does so on \(a\ne0\), and its values are in the free module \(Q_R\) over the domain \(R\). On the quotient, its difference from multiplication by \(a^{21}\) is killed by a power of \(a\). Since \(\bar C_R\) is locally free on the punctured cone, this difference has image in its vertex torsion. Multiplication by any \(b\in\mathfrak m^2\) kills that error. Thus \(bL\) gives a central factorization of multiplication by \(b a^{21}\) on \(\bar C_R\) through \(Q_R\).

This factorization lifts in the sense of the stable identity over \(S\). Let \(e\) be the class of \(0\to N\to Q\to\bar C\to0\). Reduction identifies the pushout of \(e\) to \(N_R\) with the class of the reduced sequence in
\[
\operatorname{Ext}_S^1(\bar C,N_R)\simeq
\operatorname{Ext}_R^1(\bar C_R,N_R).
\]
One can compute this by reducing the [finite central free resolution](physical-fk-saturated-selected-central-resolution-20261120.md), which remains exact because \(q\) is a nonzerodivisor on \(\bar C\). The kernel of this map from \(\operatorname{Ext}_S^1(\bar C,N)\) is its \(q\)-multiple by the coefficient exact sequence. That multiple is zero: \(q I_{\bar C}\) already factors through a free module and hence acts by zero on every positive \(\operatorname{Ext}_S(\bar C,-)\). Therefore \(b a^{21} e=0\) over \(S\). Equivalently, multiplication by \(b a^{21}\) on \(\bar C\) factors through \(Q\).

By covariance, \(a\) ranges over all null linear forms. Their degree-21 powers span the degree-21 shell coordinate space by the [harmonic pairing argument](physical-fk-selected-null-commutant-20261120.md#a-finite-bound-on-both-vertex-defects). Together with \(q\) and the quadratic multipliers \(b\), these give every degree-23 monomial modulo \(q\). Thus \(\mathfrak m^{23}\) kills the central stable identity of \(\bar C\), and in particular every positive \(\operatorname{Tor}_i^S(\bar C,B)\) for every \(B\). This is a **central** assertion; the separate right-PBW stable annihilator is exactly \((q)\).

## The arbitrary-base frozen reachability bound

The sequence \(0\to\mathcal T\to C\to\bar C\to0\) now shows that multiplying any element of \(\operatorname{Tor}_1(C,B)\) by \(\mathfrak m^{23}\) puts it in the image of \(\operatorname{Tor}_1(\mathcal T,B)\). The independent [source extension bound](physical-fk-frozen-central-null-nonsplitting-20261120.md#4-the-frozen-extension-is-killed-by-the-eighth-origin-power) gives a central lift of multiplication by each element of \(\mathfrak m^8\) from \(\mathcal T\) into \(C_{EF}[q]\). Applying Tor, those multipliers send the previous image into the image of \(\operatorname{Tor}_1(C_{EF},B)\). Hence \(\mathfrak m^{31}\operatorname{im}\delta_B=0\), uniformly in \(B\).

In particular the frozen source reaches every selected equation solution on \(B\) whenever \(C_F\otimes B\) has no vertex-supported torsion. The nonzero 4,026-dimensional ambient defect at \(B=S/\mathfrak m\) is consistent with the theorem. The bound does not prove general arbitrary-base surjectivity or supply an independent ordinary source gauge map.

[Exact wall, transport and exponent replay](../results/fk_eq40_20261031/physical-fk-frozen-arbitrary-base-vertex-20261120/exact.json).
