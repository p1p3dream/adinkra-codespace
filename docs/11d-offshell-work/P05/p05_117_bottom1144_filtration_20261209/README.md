# Bottom 1144: raw filtration and exact scope of the negative test

Source-only qualification. This does not construct the ordinary 352-slot TT comparator, open the selected seed, or evaluate any row.

## Weyl input and the ordinary implication

Let (T=mathcal W(V_{11})) be the Ricci-free algebraic curvature representation and (U=\langle k,\ell\rangle^\perp). The marked input is (V_*=(\ell\wedge x)^{\otimes2}), with (k\cdot\ell=1), (x^2=0), and (x\in U). It lies in (T) since the bivector is simple and has totally isotropic supporting plane. There is no factor of (1/2) for its symmetric pair ordering. The ordinary evaluation is the class of (R(k,\cdot,k,\cdot)) in the trace-free symmetric square of (k^\perp/k), so (V_*) maps to (x^2). Trace-freeness follows from Ricci and pair alternation; the null rotations fixing (k) act trivially on (k^\perp/k). The raising null-rotation algebra and the compact group generate (T) from its bottom boost piece by PBW, with the opposite null rotations killing that piece. Thus there is only one such transverse 44 functional up to scalar.

If the lowest 1144 is included in the actual matched image (C\subset W), then its evaluation on the puncture is nonzero by transitivity and injection into sections. Its evaluation on the marked (V_*) is nonzero by that uniqueness and the irreducibility of the compact 44. To infer the existence of a *raw* candidate, use an actual regular closed equation lift: the map from regular matched equations (S) to its image (C) must be the algebraic Spin-equivariant surjection on the relevant sections. For the affine image this lifts the finite-dimensional (T\to C) equivariantly by characteristic-zero linear reductivity (take finite orbit spans of preimages and split the finite representation). An arbitrary vector satisfying the generic Casimir eigenvalue, or a Laurent retraction into the isotype, is not this hypothesis.

The [matched divided-normal argument](../p05_117_selected_two_column_null_exclusion_20261208.md) fixes the ordinary class at raw count five, including the 44: the known regular standalone wave has that first-normal count, and the active null Clifford orbit spans the whole 256-dimensional ordinary equation quotient and preserves raw count. It is not necessary to identify a particular TT normalization to rule out all count-five constants by full rank. A rank-deficient test followed by an ordinary detector *does* require that detector in the correct matched quotient, with boundaries killed and normalization bound.

## Generic source and marked projections

At (p=k-2\ell), put (n=k+2\ell), so (p^2=-4,n^2=4,p\cdot n=0). Under the non-null stabilizer the Weyl module is (770\oplus320\oplus54). All three projections of (V_*) are nonzero:

- The double-(p) contraction is (x^2), determining the 54 component.
- With (a,b,c\perp p), (V_*(p,a,b,c)=x(a)(n\wedge x)(b,c)/4) is a nonzero trace-free hook, the 320 projection.
- On (W_p=p^\perp) the restriction is ((n\wedge x)^2/16), with Ricci (x^2/4). Subtract (g_{W_p}\owedge x^2/32), with the Kulkarni convention in which its Ricci on a traceless tensor is (8x^2). The resulting 770 is nonzero, e.g. on ((y,z,y,z)) for (x\cdot y=1) and transverse unit (z\perp x,y,n).

Since the three summands are distinct and occur once, the marked input generates the generic source under the stabilizer. This does not assert that a chosen set of raw pole rows separates generic intertwiners.

The [exact character roster](../p05_117_generic_bottom_characters_20261209/results.txt) gives 40 generic directions on a fixed sheet, 20 per geometric factor. Degree reversal and geometry exchange pair them, with no grade 8. Using the low creator representatives, the free ranks are:

| Creator degree | Geometry 0 | Geometry 1 | Total |
|---|---:|---:|---:|
| 1 | 1 | 1 | 2 |
| 3 | 3 | 2 | 5 |
| 5 | 3 | 3 | 6 |
| 7 | 4 | 3 | 7 |
| Total | 11 | 9 | 20 |

The labels 0 and 1 are character labels, not an unverified physical center convention. Building actual maps requires normalized source highest/sheet embeddings, genuine geometric 560 vacuum transport, native creator commutators and the full independent highest systems for all allowed ranks. The earlier gamma-traceless spinor calculations show why a 120 map valid at degree two cannot be reused as a degree-one exterior basis conversion. In particular none of the previous even-creator 1408 templates suffices; this roster is all **odd** creator grades. Conversely no ordinary 44 projection should be used to omit the 770 or 320 columns from necessary regularity tests.

## Boost and deck grading

The weight dimensions follow literally from (mathrm{Sym}^2(\Lambda^2 V)-\Lambda^4 V-\mathrm{Sym}^2 V) with vector boost weights (-1,0^9,+1). The full decomposition and first potentially forbidden slots are:

| (μ) | Compact Spin(9) types | J-positive parity of count d | Negative d at invariant order 0 |
|---:|---|---|---|
| −2 | 44 | odd | 1, 3 |
| −1 | 231 + 9 | even | 0, 2 |
| 0 | 495 + 44 + 36 + 1 | odd | 1 |
| +1 | 231 + 9 | even | 0 |
| +2 | 44 | odd | none |

The table lists 12 compact-isotypic blocks, not 12 scalar tests. At (t^2=\delta) use (B_t k=t^{-1}k, B_t\ell=t\ell), so (p_\delta=t B_t p_1), and the actual raw conjugation (T_t\) is multiplication by (t^d). The pinned constant-reference normalization for a covariant is (F_\delta=t^{-3}T_t F_1 B_t^{-1}). Since (B_t^{-1}) contributes (t^\mu), the raw exponent is (d+\mu-3), fixed by the count-five (V_*) equation at exponent zero. This exponent presumes the literal raw Fock chart conjugation already established for the actual selected copy, not arbitrary point arrays.

Deck sends (t\mapsto-t), implementing (J(F)=SFC), with (S=(-1)^d) and (C=(-1)^{\mu-3}). It exchanges compact-normal chiral geometry factors and complementary Fock grades; it has 20 fixed and 20 anti-fixed directions because there are no self-paired degrees. A rational generic section has a J-positive Laurent series in (\delta) and (t) times a J-negative Laurent series. On the fixed-mark (V_*) ((\mu=-2)), odd (d) only sees the positive series; the negative series has even (d), regardless of invariant order. For any fixed raw grade and parity, an invariant order (n) always contributes the single exponent (d+\mu-3+2n), plus one in the negative series. Thus no other invariant order can cancel the pole of the positive order-zero vector on these **same** raw components. In particular (d=1,3) impose exponent (-4,-2) conditions for this vector, and only its order zero can deliver the visible (d=5) constant. All arguments use regularity in the actual raw ideal module in an unramified frame, where a Laurent cancellation arising from a quotient representative is not silently allowed.

## Exact scope of a negative result

If 20 actual pole covectors at the marked input, on (d=1,3) of this basis and in the pinned raw chart, give a nonzero 20-by-20 minor, then the positive order-zero vector is zero. A good-prime witness suffices only with a common integral model for the *actual* seed, complete physically bound source basis, Ward/creator maps, and rows. Exact character dimensions or abstract source independence are insufficient; no such determinant was computed here. Given these hypotheses, no other boost grade, detector normalization, finite source price, or higher invariant order is needed for the negative inference. With less than full rank, either obtain more genuine rows or show that the correct count-five matched detector annihilates the kernel. To prove a positive result, the marked subset is not enough: check every forbidden grade on the appropriate compact highest inputs (or prove equivalent regularity), bind regular matched descent, and verify a nonzero ordinary class.

The source-only Rust control `marked_weyl.rs` checks the algebraic curvature and Ricci identities, the three nonzero generic projections, boost dimensions and the twelve-block roster. Compile with `rustc --edition=2024 -O marked_weyl.rs -o /tmp/marked-weyl`; output matches `marked-weyl.log`. The check does not implement the ordinary TT comparator or evaluate a selected-copy coefficient.
