# Exact first vertex syzygies of the selected physical equation quotient

20 November 2026. Removing the verified massless module from the ambient equation cokernel leaves a torsion-free module with a new, explicit hierarchy of relations at the momentum origin. Over the full central polynomial ring, its first two Betti numbers are **6,908 and 11,309**. Over the regular right-PBW algebra they are **1,804 and 9,152**, with at least **129,701** generators in the third syzygy step. These are local algebraic counts at the vertex, not physical polarization counts or a new gauge arrow.

## Rings and the actual inclusion

Let \(S=\mathbf Q(i)[p_0,\ldots,p_{10}]\), \(q=p^2\), \(\mathfrak m=(p)\), and let \(\mathcal A\) be the regular supertranslation PBW algebra over \(S\). Write \(k\) for the vertex residue field, with the charges acting by zero when working over \(\mathcal A\). View all modules over the local ring at \(\mathfrak m\). The finite algebra over that central local ring has the same single simple residue module: modulo \(\mathfrak m\) it is the exterior algebra on 32 charges, whose positive exterior ideal is nilpotent.

Let \(E:P\to Q\) be the literal selected equation operator on free ambient curvature and equation modules. Its [full central torsion calculation](physical-fk-frozen-physical-cokernel-total-torsion-20261120.md) proves \(E\) is injective, \(C=\operatorname{coker}E\) has all torsion in \(\mathcal T=C[q]\), and the inclusion \(j:\mathcal T\hookrightarrow C\) is the normal connecting map. Put \(\bar C=C/\mathcal T\). For a polynomial lift \(\widetilde z\in P\) of a shell generator \(z\), the actual formula for \(j(z)\) is the class of \(E\widetilde z/q\).

One may choose the lifts of the 330 minimal right generators in \(\mathfrak m^2 P\). Their only momentum-order-two coefficients are the top exterior \(G_4\) coefficients; their Rarita and Riemann coefficients start in order three. These assertions follow from the exact homogeneous weights of the lift and do not depend on numerical base change. The same is true of a generating set using all 2,882 minimal central generators: the additional 1,408 and 1,144 are homogeneous right descendants of strictly higher relative weight and can be chosen with coefficients starting in order three.

The map \(j\) vanishes on vertex residue. Indeed \(E\widetilde z\in\mathfrak m^3Q\): the zeroth-momentum term of the left charge on the order-two top exterior coefficient is zero, all other coefficients already start in order three, and the ordinary \(G_4\) Bianchi and Euler rows carry momentum. Thus \(E\widetilde z/q\) lies in \(\mathfrak m Q\).

## The first Tor map is also zero

Let \((r_i)\) be a column in a minimal first-relation presentation of \(\mathcal T\). The numerator \(\sum_i\widetilde z_i r_i\) belongs to \(qP\), since it is zero in the actual shell submodule of \(P/qP\). The chain comparison to \(P\xrightarrow{E}Q\) therefore has degree-one column
\[
\phi_1((r_i))=\frac{\sum_i \widetilde z_i r_i}{q},
\qquad
E\phi_1((r_i))=\sum_i (E\widetilde z_i/q) r_i .
\]
Over \(S\) the relation coefficients lie in \(\mathfrak m\), so their numerator lies in \(\mathfrak m^3P\). Over \(\mathcal A\) the [exact right-charge presentation](physical-fk-selected-null-right-charge-presentation-20261119.md) has all first relations linear in the charges. Modulo \(\mathfrak m\), right multiplication by a charge is exterior insertion and kills the top exterior degree, so the momentum-order-two part of the numerator is again zero. Since \(q\) is homogeneous of degree two, in both categories \(\phi_1\) lands in \(\mathfrak m P\). Thus \(\operatorname{Tor}_1(j,k)=0\) in both categories. This is a property of the actual inclusion, not just of the support of its domain.

Since \(C\) has a length-one free resolution in either category, the exact sequence now gives
\[
\begin{aligned}
\operatorname{Tor}_2(\bar C,k)&\simeq \operatorname{Tor}_1(\mathcal T,k),\\
0\longrightarrow \operatorname{Tor}_1(C,k)&\longrightarrow
\operatorname{Tor}_1(\bar C,k)\longrightarrow\mathcal T\otimes k\longrightarrow0,\\
\operatorname{Tor}_i(\bar C,k)&\simeq\operatorname{Tor}_{i-1}(\mathcal T,k)\qquad(i\ge3).
\end{aligned}
\]
The first isomorphism holds at the momentum vertex, where the earlier smooth-normal calculation does not apply.

## All first central relations are already linear in momentum

The ordinary sector modules are the three sequences \(\bigoplus_{n\ge0} V_{\lambda+n\omega_1}\) with the Cartan product, in their three different initial momentum degrees. The doubled highest weights \(\lambda\) are \((2,2,2,2,0)\), \((3,3,1,1,1)\) and \((4,4,0,0,0)\). Previously the first relation argument used the shell ring, where traces of pairs of momentum slots are already removed. Over the **full** polynomial ring, even these traces follow from the first relations:

* Dualizing the quotient by first relations in degree \(n\) gives tensors in \(\operatorname{Sym}^n V\otimes V_\lambda\) in the Cartan summand on each indicated vector and \(V_\lambda\) pair. The pair Casimir \(\Omega_{i,\lambda}\) has the same eigenvalue \(c=(\omega_1,\lambda)>0\) on each such pair, in the convention \(\Omega_{i,\lambda}=(C_{i,\lambda}-C_i-C_\lambda)/2\). Type \(B_5\) representations are self-dual, so the same statement applies to the dual pairing.
* For any two vector slots \(i,j\), contraction with the invariant vector metric kills \(\Omega_{i,\lambda}+\Omega_{j,\lambda}\). This is invariance under the diagonal Lie action on the vector pair. On the allowed tensors that sum is multiplication by \(2c\), so their pair trace is zero.
* Symmetry and the vanished trace put each vector pair in its own Cartan summand. The sum of pair Casimirs then puts the full tensor in the unique highest summand \(V_{\lambda+n\omega_1}\): its total Casimir is the Cartan value and is strictly larger than the value on each proper dominant summand. Thus every later relation, including multiplication by \(q\), is generated by the first relation space.

It follows from the literal Weyl dimensions that the central first relation numbers are \(627,5{,}248,5{,}434\), totaling **11,309**, while there are **2,882** central generators. The [ambient \(p=0\) kernel](physical-fk-global-normal-torsion-filtration-20261120.md#4-the-ambient-zero-momentum-fibre-has-exactly-4026-unreachable-directions) gives \(\dim\operatorname{Tor}_1^S(C,k)=4{,}026\). This proves the central counts for \(\bar C\).

## Right-PBW residue and the first second syzygies

For the right-PBW residue one sets both \(p\) and all charges to zero, rather than retaining the exterior coefficient algebra. In \(E\otimes_{\mathcal A}k\), the algebraic Einstein and Riemann Bianchi rows leave the ordinary 1,144-dimensional Weyl tensor. The matter descendant and Rarita trace rows force the spinor two-form to zero, by injectivity of the Clifford wedge square on the tracefree domain. The 330 four-form components are unrestricted. Hence \(\dim\operatorname{Tor}_1^{\mathcal A}(C,k)=1{,}474\).

For \(\mathcal T\), the exact right presentation gives 330 generators and 9,152 first relations. At relative internal degree two, the first-relation free module has dimension \(9{,}152\cdot32\). The relation image in the generator module has dimension \(330(\binom{32}{2}+11)-4{,}147\), since \(4{,}147\) is the already verified degree-two selected quotient. The degree-two kernel therefore has dimension **129,701**. There are no degree-one syzygies between these minimal first relations, so all these degree-two kernel vectors are minimal second syzygies. This calculation does not exclude additional minimal second syzygies in higher internal degree.

| Local vertex invariant | Central \(S\) | Right PBW \(\mathcal A\) |
|---|---:|---:|
| \(\beta_0(\mathcal T)\) | 2,882 | 330 |
| \(\beta_1(\mathcal T)\) | 11,309 | 9,152 |
| \(\beta_1(C)\) | 4,026 | 1,474 |
| \(\beta_1(\bar C)\) | 6,908 | 1,804 |
| \(\beta_2(\bar C)\) | 11,309 | 9,152 |

The [coefficient and arithmetic replay](../results/fk_eq40_20261031/physical-fk-selected-vertex-torsion-Betti-20261120/exact.json) authenticates the three prior inputs and separately checks the Weyl dimensions, the top exterior action and the \(6{,}655\) vector-pair trace identities. The Tor comparison above is a proof for the actual modules, not an extrapolation from normal ranks. Neither torsion removal nor these syzygies constructs a regular independent off-shell matter \(K\).
