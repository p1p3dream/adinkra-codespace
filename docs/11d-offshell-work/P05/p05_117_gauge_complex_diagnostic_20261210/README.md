# Which gauge-complex pairing does the selected 117 admit?

## Scope and previous result

Fix the two opposite smooth nonzero-null normal traits, the same normal parameter δ, the archive's splitting field and its graded linear spin reversal. Write C_s=[F_s→S_s] (degrees 3,4) for the actual selected map D_s after quotienting by its genuine incoming gauge. Here F_s and S_s are free. The kernel over the trait is zero and W_s=coker D_s is killed by δ. The Bockstein β_s:P_s→W_s, P_s=ker(D_s mod δ), is an isomorphism of the 256-dimensional special wave. The nondegenerate opposite form B is on P, not on the entire field lattice. These statements use the characteristic-zero identifications in the [selected archive](../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md), [kinetic audit](../p05_117_kinetic_test_20261209/README.md), and [minimal response](../p05_117_onshell_complex_20261209/response/README.md). Generic simplicity is joint simplicity over the *original fraction field* for all charges and the connected little group, not absolute simplicity. No proper nonzero saturated subcarrier with that same rational action exists inside F_s: its generic span would be the whole simple and its torsion-free quotient would have rank zero. The null field module is not itself simple: it contains the proper invariant P_s.

## A strict obstruction for a complex, not merely a middle matrix

Suppose C is a bounded, generically exact complex of finite free lattices on the trait. Its differentials are strict intertwiners for the active algebra, two radical labels a,b and the compact swap. Write T=ab and T²=κδT, κ a unit. On each degree take the integral intersections C_i^0,C_i^1 with the two generic T-eigenspaces. These are subcomplexes. The proof in the [index audit](../p05_117_coupled_aux_gate_20261209/theorem/index-audit.md) gives length(C_i/(C_i^0+C_i^1))=rank(T_i mod δ)=r_i. Apply additivity of Euler characteristic to this short exact sequence of complexes. In the convention χ=Σ(-1)^i length H^i, the result is
     
    χ(C) = 2χ(C^0) + Σ (-1)^i r_i.

The compact swap identifies the two eigencomplexes. The active matrix algebra on every finite-length cohomology layer makes χ(C^0) divisible by 256. A degreewise **perfect**, strictly Ward, opposite pairing in degrees i and 7-i, with the specified opposite transport of C, implies r_i=r_(7-i): transpose reverses ab to ba, equal up to a sign on the special fibre. Those terms cancel since 7 is odd. Therefore χ(C)=0 mod 512. This rules out such a perfect pairing on any bounded generically acyclic strict gauge resolution quasi-isomorphic to the actual selected C_s, for which χ=256. Adding contractible gauge pairs cannot change χ. We do not assume an unverified odd pairing on an entire ambient complex with free generic cohomology, or infer the same congruence merely from a pairing on special cohomology.

## Constructive alternative, and its price

Dualize with the equation parity shift, opposite momentum and the positive transposed middle differential. Write a superscript v for this linear dual; in the transported wave coordinates the central parity in the spin reversal accounts for the graded exchange sign. Restriction to P_- identifies coker(D_-^v) with P_-^v (ordinary DVR Smith form with only simple nonunit factors). Thus w maps to j_+(w): v ↦ B(β_+^-1 w,v), defining a strict residue-module isomorphism W_+→coker(D_-^v); define j_- by opposite reciprocity. No equivariant section of this surjection is assumed.

For each sign s, form the integral common refinement:

    Y_s = { (u,l) in S_s ⊕ F_-s^v : [l]=j_s([u]) },
    X_s = F_s ⊕ S_-s^v,
    d'_s(f,a) = (D_s f, D_-s^v a) in Y_s.

It uses actual lattices and residue maps; defining the fibre product requires no division by momentum. X,Y are finite free over the DVR, stable under the joint actions. Projection to C_s or to the opposite dual complex is a strict quasi-isomorphism: each is surjective degreewise and its kernel is an isomorphism complex. H^4 is the graph of j_s on residues, H^3 over the trait is zero, and the fibre has the original 256 waves. This is a *comparison presentation* of the same complex, not a proposal to add physical auxiliaries.

One projection followed by the dual of the opposite other projection, and its opposite adjoint, give two strict Ward chain maps to the opposite dual of the refinement. Their average is reciprocal. In degree four it pairs (u,l) with (f,a) at the opposite sign by (l(f)+a(u))/2. In a normalized crossing block use graph coordinates (u,Bu+δt). A fibre cycle obeys a=B^sharp f in these coordinates. The two evaluations on the residue are both B, not negatives: the two Bocksteins use the same δ, and the physical graded transpose includes the spin reversal. The average induces the nonzero B on cohomology and is a quasi-isomorphism. The formula computes the induced *selected* response; the ordinary +2 component and -4 raw conventions are separate controls.

The pairing is not a degreewise perfect lattice pairing. In one crossing block the graph inclusion has index length one, so its degree-four comparison loses one special-fibre rank per wave. If one simply treats the averaged middle Hessian on X as the equations, it is the off-diagonal sum of D_s and D_-s^v up to a unit: it has **512** null field directions. The equation d'_s into the graph lattice has only **256**. Replacing those equations by that Hessian is invalid after specialization. The constructed derived pairing is not a strict action on the original fields. This reconciles the construction with the obstruction, with no seventh-order calculation.

## What would be new on the original lattice

For an original strictly intertwining comparison inducing j_+, not just a roof, one must lift the fixed residue map j_+π:S_+→coker(D_-^v) to S_+→F_-^v in the actual joint symmetry category. Its obstruction is the pullback of the exact extension 0→S_-^v→F_-^v→coker(D_-^v)→0 along j_+π. A lift gives the field component by factoring its composition with D_+ through the injective D_-^v. Reciprocity additionally relates the two signs; the generic two-dimensional Hom count does not prove the lift. This is a concrete remaining test. Even a successful quasi-isomorphism on the original presentation would not, by itself, make its middle Hessian have exactly 256 null directions.

All statements are on the documented trait; no ambient vertex identification, spacetime action or global irreducibility theorem follows.

## Parallel diagnostics and next discriminating test

The ambient degree-five relations on this trait have 17,408 factors of order one and 2,560 of order two, hence total length 22,528 = 44·512, under the archived graph and five-family identifications. See [proof](adjacent/PROOF.md). These are not 19,968 new physical waves. This ambient group is absent in the selected window by selection, not by contracting it or by a new action. Its total length alone cannot offset 256 modulo 512.

On the original two-term complex there is a smaller gate than constructing all Hom generators. In the [signed-branch test](original/branch.md), one nonzero selected wave w in the image of T=Q₀Q₁₅ on the null *selected field quotient* proves that no original regular Ward comparison induces the physical pairing, even when extra null fields in its Hessian are tolerated. The signed larger-Cartan preimage from the [ordered-product control](../p05_full32_cartan_ordered_product_obstruction-20261203.md) has not been shown to be selected. The test is to find an actual selected preimage modulo the declared gauge, or a genuine selected linear separator. A negative preimage test clears this obstruction only. [Independent original-Hom lifting criterion](original/lift-criterion.md); [signed refinement audit](../p05_117_onshell_complex_20261209/complex/fiber-pair-audit/README.md).
