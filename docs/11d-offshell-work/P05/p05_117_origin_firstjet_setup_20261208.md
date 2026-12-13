# Ordinary Maxwell 330: Cartan first-jet gate at the origin

**Result.** The specified comparison is Spin(11)-covariant; the first-order primitive problem reduces to an exact finite Cartan Koszul product/augmentation. I checked the dimensions of the relevant multiplicity blocks. The needed differential/product ranks and the literal Cartan image of the ordinary antifield head are not in the archives inspected. Thus no first-order pass or obstruction is certified here.

## The actual comparison and first-order class

The archived D(lambda,p) is Lorentz-equivariant in its bound components, including its lifted blocks by the uniqueness argument in the complete curved-resolution proof, section 4. The finite comparison is Phi(p)=epsilon sum_j (-h V(p))^j i. The Euler contraction h, constant inclusion i, scalar projection modulo the invariant quadrics epsilon, the Koszul operator, and the momentum wedge are equivariant for the simultaneous action on p, variables and components. Hence Phi and its induced cohomology map are Spin-equivariant under the same bound ordinary polynomial comparison. The Cartan quotient pi is Spin-equivariant and commutes with Q. This is not a claim of rigid-supercharge chain equivariance.

The ordinary z(p,v)=i_p v is closed (i_p^2=0 in the Maxwell Noether arrow). Its linear pure-spinor head is pi Phi(0)(i_p v). It lies in bidegree lambda^4 theta^6 by the bound F-index 6 and internal degree 10 for the three-form antifield. Write K_(i,j)=B_(j-i) tensor Lambda^i(theta), with Q0 lowering i at fixed j. Projecting the two jet equations retains exactly the relevant blocks:
    w0 in K_(5,8) at ghost 3, Q0 w0=0,
    w1 in K_(7,10) at ghost 3, Q0 w1-t(p)w0=pi Phi(0)(i_p v).
Other bidegrees do not affect the right-hand-side block. The class tau(p)=[t(p)] is the vector class in Tor_(1,2)(B), as t is the Koszul cycle of the vector quadric; the independent Cartan bivector quadrics do not make those vector generators redundant. Since Q0t=0 on the quotient, replacing w0 by a Q0 boundary only adds a boundary to t w0. Keeping *all* closed w0 is therefore equivalent to allowing all of Tor_(5,8)(B). Existence is exactly membership of the linear class in the image of the common product map [w0] -> -tau(p)[w0]. Semisimplicity permits this test on Spin intertwiners: any solution for one nonzero v would imply a solution for all v, since the allowable inputs form an invariant subspace of the irreducible 330, and the finite parameter systems then split equivariantly. No independent w0 may be fitted for each momentum coefficient.

## Small exact character bounds (dimensions, not differential ranks)

Using the Cartan coefficient B_l=V_(l omega_5) and the exact Weyl alternant on B_l tensor Lambda^i 32 gives the adjacent values below, with exterior degree displayed in the order of the Q0 maps. The private char.py computes these with integer weight multiplicities and signed B5 Weyl permutations.

* 330 inside the source Koszul degree j=8, i=6 -> 5 -> 4: 7 -> 7 -> 2.
* 165 (Lambda^3) inside target j=10, i=7 -> 6 -> 5: 10 -> 5 -> 0.
* 462 (Lambda^5) in the same target: 15 -> 7 -> 2.
* 3003 (traceless (2,1,1,1) hook) in the same target: 35 -> 14 -> 1.

Here 165+462+3003 = the momentum-vector tensor 330. The right hand side factors only through the 165 contraction. A choice of w0 must also have zero cohomology read in the other two channels, rather than choosing separate solutions.

The first specific missing target column is the class of pi epsilon(-h D0)^6 i(a#_234) in the 165 block, i.e. its reduction in the five-dimensional target modulo the actual 10-to-5 incoming map. Here a#_234 is the archived unit ordinary equation row and D0=D(lambda,0). One can access that row with v=dx^0 wedge dx^2 wedge dx^3 wedge dx^4 and a momentum basis vector with dx^0(p)=1. The source still also needs the genuine 330 Q0 ring kernel modulo incoming boundaries, and multiplication by tau into the three targets on one common source. The nonzero-momentum 6-by-10 compact boundary and ordinary normal detector do not bind these origin coefficients.

No full T/Z, harmonic sweep, pinned replay or release changes. A future vanishing of this cokernel class would pass the first-order Cartan restriction test only, not higher-order existence or specific-117 membership.
