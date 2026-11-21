# Null-DVR scalar overlap of the grade-24 four-form map

The newly constructed polynomial (A_{330}\) source map has an exact nonzero overlap with the intrinsic physical 84 line at the generic null frame. The computation does **not** show that its entire image class lies in the physical superspin selector kernel.

Take (p(s)=v_1+s w_1\), so (p(s)^2=s\), and (A(s)=p(s)\wedge B\) with (B=v_2\wedge v_3\wedge v_4\). The sealed six-channel coefficients ((-3,-10,-2,26,0,154)) give the exact source polynomial

```
-3 (L^3/3!) Z4(A(s))
-10 s (L^2/2!) Z3(B)
+24 s L Z4(A(s))
+154 s^2 Z3(B).
```

The coefficient support at orders (s^0,s^1,s^2) is respectively 364, 560, and 16 terms. Their radical-degree sets are ({3}\), ({1,3,5}\), and ({1,3}\). The gamma sources use the same raised-index adapter as the generic-nonnull map: (Z_4(v_1\wedge B)=-16D_{30}D_{31}), (Z_4(w_1\wedge B)=-16D_{14}D_{15}), and (Z_3(B)) has two exact bivector terms.

The complete 143,360-entry scalar beta covector acts on the constant (N=3) source term. Its 256-component Fock row has eight nonzero entries, first ((86,-1152,0)). The earlier preflight accidentally counted all 256 two-element *lists* as nonzero; the corrected count is eight. The nonzero row is a unit in the scalar source lattice. The saved scalar image calculation places its image generator at ambient (s^3). There is no lower-order cancellation: the scalar source inventory has no (N=1) type, and for the (N=13) scalar image output the exact matrix exponent is (8+(l-13)/2). The (s^0N=3) term contributes at (s^3); (s^1N=3) starts at (s^4), and (s^1N=5) starts at (s^5). Thus this scalar-isotypic component has a nonzero intrinsic class modulo (s). This is not an assertion that the whole (\widehat F\) image first appears at order (s^3); other types may have lower-order ambient terms.

The beta-to-physical right-factor adapter was checked by reproducing all 256 entries of its archived control. Its pinned formula is

```
P_i = sum_j cf(j) J[i,j] beta[j xor 255],
cf(j)=(-1)^popcount(j & 170),
```

with complex multiplication and the archived row-major `FK256J01` matrix. For the actual coefficient (-3\), the transformed row has exactly three nonzero entries, physical indices 48, 95, and 118, each ((0,+18432)). These indices lie in the 84 band, 44 through 127; the 44 and odd-128 bands vanish. A direct (J\beta\) multiplication without the complement and phase has a different sign convention and is not the saved physical adapter.

This provides a fixed-frame intrinsic physical-84 **overlap**. Full selector membership requires an exact image-lattice jet for the entire source, followed by the radical-slash and corrected null-rotation equations on its class. The beta covector tests one scalar Morita component, not the other components that might survive. Curvature-generator relations and a supersymmetry chain map also remain open.

Receipt: [`actual-image-curvature-fourform-grade24-null84-scalar-gate.json`](actual-image-curvature-fourform-grade24-null84-scalar-gate.json), SHA-256 `8cc0a2fb03c2f43671ee11f0b3c928e67cae715850dc5139d9d41da2b091bb36`.
