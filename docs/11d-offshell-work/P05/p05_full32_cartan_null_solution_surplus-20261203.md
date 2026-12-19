# Null solution cohomology: exact reduction to a Cartan quotient

**Result.** Specializing first at the nonzero null point gives a short exact sequence from the Cartan parameter cokernel to the pullback solutions and then to the ordinary wave. The actual five parameter families and five field families are independent in their respective Cartan cohomologies. The new compact tests bound particular sectors of the remaining Cartan \(H^2\), not the full cohomology. No atlas, bracket, or kinetic test is used.

## The specialized long exact sequence

Write
\[
 J_k=A_k\times_{B_k}L_k,\qquad
 0\longrightarrow J_k\longrightarrow A_k\oplus L_k
       \xrightarrow{\ \pi-f\ } B_k\longrightarrow0 .
\]
This is the specialization of the degreewise split sequence, because the fixed coefficient quotient \(\pi:A\to B\) has a linear section in every degree. On \(L_k\) all length-one and length-two differentials are zero, so \(H^2(L_k)=L_k^2\) and \(H^3(L_k)=L_k^3\); in particular the regular injectivity of \(d_L\) cannot be used after specialization.

The archived [component comparison and free gauge pivots](p05_full32_pure_spinor_full_first_normal_transport-20261203.md) identify \(H^2(A_k)=0\) and \(H^3(A_k)\) with the ordinary \(44+84\mid128\) wave in the minimal **polynomial** complex, with the stated resolution completeness premise. The archived physical column has \(\pi X=d_Bb\) in the full Cartan ring. Restriction commutes with the active charges, which generate the old wave from this corner, so the full ordinary image in \(H^3(B_k)\) is zero.

## Actual parameter and field images

All counts refer to the radical count preserved by \(d_k\), and all types are in the multiplicity after the common active Clifford simple is separated. They refer to the actual leading columns of \(f\), not to an inventory of available representations.

| Input family | Parameter in \(H^2(B_k)\): count, type | Field in \(H^3(B_k)\): count, type |
|---|---|---|
| Vector | \(z:(2,9)\) | \(\omega_v:(6,9)\) |
| Scalar | \(\sigma:(1,1)\) | \(\omega_s:(5,1)\) |
| Vector-family spinor | \(p_v:(3,16)\) | \(\chi_v:(5,16)\) |
| Scalar-family spinor | \(p_s:(2,16)\) | \(\chi_s:(4,16)\) |
| Antisymmetric 36 | \(T:(3,36)\) | \(\Omega:(5,36)\) |

The vector parameter has the literal augmented nonboundary minor and its field has the unit second-normal detector. The scalar parameter is the literal nonboundary trace; its field represents the known nonzero count-five line, with the saved coefficient. The two spinor fields use the sealed leading trace and scalar-descendant nonboundaries in different counts. The 36 field is the literal nonboundary that appears in the first-Bockstein receipt. For each length-one family, \(d(\delta)p=\delta\chi\) (or \(d(\delta)T=\delta\Omega\)) with nonboundary leading field implies a nonboundary leading parameter: if the leading parameter were exact, subtract a lift of its boundary, divide the now divisible parameter by \(\delta\), and the leading field would be exact. This uses free coefficient modules on the pinned trait. Each family is a nonzero map on an irreducible multiplicity type. The counts and types distinguish all five parameter families and, separately, all five field families.

Thus \(P=\operatorname{im}(H^2(A_k)\oplus H^2(L_k)\to H^2(B_k))\) is exactly the five parameter images above, of dimension \(78\) after the active reduction, or \(19968\) with the left active simple. This specifies \(P\), not necessarily the full multiplicities of \(H^2(B_k)\) in those same sectors. The map from \(H^3(L_k)\) is injective, and the ordinary image is zero. The specialized long exact sequence therefore gives
\[
 0\longrightarrow H^2(B_k)/P
 \longrightarrow H^3(J_k)
 \longrightarrow (44+84\mid128)_{\rm ordinary}
 \longrightarrow 0 .
\]
No equivariant splitting is inferred. A nonboundary in a count and type absent from \(P\) settles surplus, and an additional copy within a listed sector would do the same after removing its actual parameter image.

## Compact tests and remaining bound

The companion checker uses the archived compact character formula and dense Cartan orbit. In each tested bidegree it reconstructs the exact stabilizer kernel and matches its dimension to the independent global character count. Thus the bases are genuine global cochains in the specified equivariant sector, not merely null-point vectors in an unrelated slice. It applies the actual \(d_k\) from ghost one and ghost two and checks \(d_k^2=0\). In sectors where the two good-prime rank lower bounds sum to the ghost-two dimension, this proves exact characteristic-zero vanishing in that sector. Neither a larger restored matrix nor a parameter count is used as a substitute for those ranks.

All **30 tested count/type sectors** have \(H^2(B_k)=0\); none is a type/count of \(P\). In particular the count-two \(432\) has dimensions \(23\to55\to55\) at ghosts \(1,2,3\). Its incoming rank is exactly \(20\): the archived good-prime minor provides the lower bound, and the three-dimensional ghost-zero source injects because degree-one lambdas are independent and the active Clifford operators have no common kernel. The new ghost-two differential has rank at least \(35\), matching the square-zero upper bound. Thus this \(432\) does not produce surplus.

This leaves precise unbounded sectors. For example the **count-three \(432\)** has dimensions \(50\to137\to163\) at ghosts \(1,2,3\), with \(P=0\) there; the incoming and outgoing ranks in that sector were not computed. Within the types of \(P\), the **count-three \(36\)** has \(24\to54\to45\) and one certified \(P\)-copy. Exhaustion of that sector would require the two ranks to sum to \(53\); the current work does not certify it. Thus neither a surplus solution nor its absence is proved. Run the local checker with the option --all to reproduce the three disjoint compact panels in one invocation.

[Exact receipt](p05_full32_cartan_null_solution_surplus-20261203.json) |
[Checker](../../../scripts/offshell11/p05_full32_cartan_null_solution_surplus.py).
