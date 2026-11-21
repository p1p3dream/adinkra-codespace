# Grade-26 unrestricted four-form source obstruction

The homogeneous grade-26 Lorentz-equivariant polynomial maps from an unrestricted four-form (A\in\Lambda^4 V) to the scalar-source module have no nonzero image in either constrained branch (C_+\) or (C_-\). This is a bounded statement about the entire grade-26 Hom space, not an exclusion of the physical on-shell 84, other grades, compensators, or an off-shell supergravity construction.

## Complete source family

Write (L) for the invariant two-form, (Z_r) for the correctly raised (r)-form gamma source, (p) for momentum, and use grade (n-2q=26). The independently checked character inventory gives dimensions (1,1,2,0) at (q=0,1,2,3), respectively. A geometric basis is

| (q) | theta level | map |
|---:|---:|---|
| 0 | 26 | ((L^2/2)\wedge Z_4(A)) |
| 1 | 28 | (L\wedge Z_3(i_p A)) |
| 2 | 30 | (p^2 Z_4(A)) |
| 2 | 30 | (Z_4(p\wedge i_p A)) |

There is no theta-32 (q=3) channel. The two (q=2) maps are independent on unrestricted (A), although they coincide for the longitudinal test below at (p^2=1). The exact Hom inventory is in `actual-image-curvature-fourform-grade26-hom-independent.json`.

## Transverse 210

At (p=z), (z^2=1), take the Spin(10) transverse highest vector (A=v_1\wedge v_2\wedge v_3\wedge v_4). The (q=1) and second (q=2) maps vanish. The exact complete-weight source test found (M_+=M_-=0) and (N_{\rm old}(q_0)=11N_{\rm old}(q_{2,p^2})) on every cell. Hence constrained membership on this input requires the coefficient relation (c_{2,p^2}=-11c_0). This slice alone produces a nonzero constrained image, with 80 nonzero (\widehat F) cells; it is not a full four-form map. The transverse receipt is `actual-image-curvature-fourform-grade26-transverse-join.json`.

## Longitudinal 120

Take (A=z\wedge v_1\wedge v_2\wedge v_3). Then (i_zA=v_1\wedge v_2\wedge v_3), and both (q=2) maps equal (Z_4(A)). The exact source export has 182, 28, and 2 terms for (q=0,1,2); the index adapters satisfy (B_4Z_4=-16) and (B_3Z_3=16). The GPU stream evaluates all 1,639,960 cells in the only nonzero Fock degree-shift block for the tested highest weight. Exhaustive enumeration of all 65,536 Fock states gives zero cells in every other allowed shift.

For (C_+\), the following (M_+\) and (N_{\rm old}\) rows, ordered by (q_0,q_1,q_2\), form a nonzero minor:

| operator/cell | (q_0) | (q_1) | common (q_2) |
|---|---:|---:|---:|
| (M_+\), 740788 | -2882880 | 443520 | -31680 |
| (N_{\rm old}\), 13884 | -16640 | 66560 | -16640 |
| (N_{\rm old}\), 16139 | 416000 | 133120 | 16640 |

Its determinant is (-11578858536960000). In (C_-\), the first row changes sign and the determinant is (+11578858536960000). Thus the longitudinal response has rank three in each branch. It forces (c_0=c_1=0) and (c_{2,p^2}+c_{2,p\wedge i_p}=0). The transverse relation then forces (c_{2,p^2}=0), hence also (c_{2,p\wedge i_p}=0). No nonzero map in the complete grade-26 family lands in either constrained source branch.

Normal, replay, memcheck, and synccheck GPU reports were byte-identical, with zero sanitizer errors. A one-coefficient mutation changed both a displayed (M_+\) value and an (N_{\rm old}\) value. The bound seal is `actual-image-curvature-fourform-grade26-full-hom-no-go.json`; an independent row/Hom audit is `actual-image-curvature-fourform-grade26-full-hom-independent-audit.json`.

The fixed-frame scalar unit found for the raw (q=0) source remains a valid overlap in the full intrinsic scalar lattice. This calculation shows that the unit-producing grade-26 unrestricted (A_{330}) source cannot be made globally constrained by any of its same-grade Lorentz-equivariant polynomial correction channels. It does not exclude a source defined only on an on-shell or constrained four-form domain.
