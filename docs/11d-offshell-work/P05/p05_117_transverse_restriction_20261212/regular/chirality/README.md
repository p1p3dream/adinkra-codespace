# One eight can retain the wave as a quotient, not as a submodule

This decision uses the **inherited** 32 charges and transverse Spin(8) fixing the ninth axis, over the original pinned characteristic-zero fraction field K. It concerns the actual single117 matched pair U and its [eight-sector quotient](../extension/README.md) C, not all possible integral presentations. It does not use the reassigned 4C₂ = 45 rotations.

| Object or operation | Smallest generic multiplicity carrying the original wave | Rank per term |
| --- | ---: | ---: |
| Saturated matched subpair of U with inherited Spin(8) and charges | 128 | 8,388,608 |
| Saturated matched subpair of C with these actions | 16 | 1,048,576 |
| Matched quotient of C with these actions | 8 | 524,288 |

The last row is **absolutely irreducible generically for the joint inherited action**, not for the charges alone. Neither of the first two rows admits a generically joint-simple wave-bearing subpair. The same 256 states are compared by inclusion or projection, not summed across presentations.

## 1. An exact kernel, not a modular nullity guess

Use the [archived count frame](../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests/clifford/PROOF.md), after active removal and t² = δ. Let Z be the odd-count, corrected Spin(8)-invariant reference equation space of the full U. Count reflection exchanges the two geometric sheets and commutes with the corrected compact action. Projection of the odd part onto either one is an isomorphism: the second component is fixed by the first and the negative reflection. On one sheet the only matching radical chirality is X, the vector-spinor 128. Its restriction is one each of 8s, 8c, 56s and 56c. The geometric 560 contains one each of the two eights and two each of the 56s, plus 160s that cannot couple. Thus dim Z = 6. See the [branching calculation](../extension/AUDIT.md). The other radical chirality 44 + 84 is tensorial and cannot couple to a spinorial multiplicity.

Write v for the marked coevaluation and w for the same center-free geometric mixed square as in the [four-column decision](../extension/README.md). Write A,B for the two 56 projectors and P,Q for the corresponding eights on X, using complementary summands of the two 64-dimensional parity sectors. Test the columns

    8Av, 8Bv, 8Aw, 8Bw, 8Pv, 8Qv.

These are invariant, odd and genuine. Append just the address (0,47,65327) to the four saved count-three addresses. The two minors, keeping the first four columns and then respectively Pv or Qv at the indicated scale, are:

| prime | first four plus P | first four plus Q |
| ---: | ---: | ---: |
| 65521 | 4685 | 60836 |
| 65537 | 4996 | 60541 |

Consequently the **entire** count-three map on Z has characteristic-zero rank at least five. Its kernel contains v because the marked equation starts at count five. As dim Z = 6, the kernel is **exactly k v** over the split reference field k. The upper bound uses the global seed, not a zero on sampled rows. The [independent whole-sector audit](AUDIT.md) checks both minors without the fifth-column formulas.

## 2. Why a moving subpair in U still needs 128 copies

Let a generic charge and Spin(8) submodule have a matched subpair with nonzero ordinary image. The induced map of cokernels into the parent is injective by uniqueness of the generic preimage. Pass to the regular active corner and take corrected Spin(8) invariants of an integral equation representative with nonzero read. This preserves the read, which is a trivial line, by characteristic-zero reductivity (equivalently use compatible projections on the jets).

Undo count scaling T_t and take odd count. Write the result as Σ t^n z_n with z_n in Z. Integrality in raw count three forces z_n to be a multiple of v for n < -3. Raw count five forces z_n = 0 for n < -5. The ordinary read sees precisely count five at exponent -5. Hence after multiplication by t^5 the leading tensor is c v for c nonzero. Its rank across the radical-simple versus geometric-multiplicity factors is 128, since v pairs X perfectly with the marked 128 graph. A unit minor gives Laurent rank at least 128.

**The odd projection need not preserve the proposed submodule.** To bound its rank, in the active corner let r act by (-1)^count. It negates every radical charge and fixes the active charges. Let Γ be radical Clifford parity, +1 on X and -1 on its partner. It has the same conjugation on the charges, so r Γ acts solely on the multiplicity by an involution R. The involutions commute since Γ is a product of even number-projector expressions. Before the odd projection an invariant tensor lies in X tensor the proposed multiplicity space: the other chirality has no matching type anywhere in U. On X the odd projection therefore applies only (1-R)/2 on the second factor. It cannot raise tensor rank, even for a Laurent-moving multiplicity space. Thus the proposed multiplicity has dimension at least 128. The transverse [word span V](../../README.md) attains the bound.

An irreducible inherited joint submodule could only have one multiplicity type 8, 56 or 160. The first two are too small; a lone 160 has no invariant coupling to X at all. None can carry the wave.

## 3. Inside C the minimum is two inequivalent eights

For a matched subpair of C pull its generic space back to U. The matched intersections project onto the downstairs intersections: every integral lift necessarily belongs to the generic preimage. The kernel pair is the already proved unit differential, so the preimage has the same wave. The leading tensor above has a nonzero projection to **each** eight. R commutes with the corrected multiplicity Spin(8), and cannot introduce a type absent from the preimage. The removed 56 and 160 isotypes contain no eight. The proposed subpair of C must therefore contain at least one of each eight.

Conversely the generic image of V in C has precisely one of each eight, by the isotypic quotient. Take its saturated matched intersections inside C. They contain the projected integral marked lift, which is still nonzero in the ambient special kernel by the comparison for C. This gives the rank 1,048,576 upper bound. Its two generic summands separately have invertible matched differential. In particular generic splitting need not be regular splitting. The same conclusion holds for each entire one-chirality isotype of C.

## 4. An actual irreducible quotient, with either choice of eight

R descends over K: raw count parity is defined there, and Γ is the product of the eight factors 1 - 2 n_i in the [generic number-projector convention](../quotient/README.md). The latter uses δ in denominators only generically. Corrected transverse rotations preserve Γ and count. The involution R exchanges the two geometric sheets because r exchanges them while Γ acts on the charge simple. Its negative eigenspace on the multiplicity thus contains precisely one of each eight, and likewise for its positive eigenspace. Each is defined over K since the eigenvalues are ±1 and D4 is split. On X the negative multiplicity sign is the marked odd sign.

For either eight, retain only its negative-sign copy, removing all other multiplicity summands. This is a generic charge and Spin(8) projection on C, not an integral projector. Quotient by the saturated equation intersection of its kernel and the corresponding field intersection. The preimage of the removed subpair in U has **zero** projection to that negative-sign eight after odd projection on X. It cannot contain the required leading tensor c v. Its matched differential is therefore invertible, and so is the removed differential in C. Projection preserves the entire 256-state wave and normal comparison. No integral denominator is applied at δ = 0.

On the new quotient the generic charge algebra is the full matrix algebra on the 65,536-dimensional simple. Any invariant subspace is that factor times an invariant subspace of the retained eight. This half-spin eight is absolutely simple for split Spin(8); hence the joint representation is absolutely irreducible over K. For the charges alone there are eight copies. There is no regular joint section into C because its image would contradict section 3. The two polarizations give alternative quotients, not two sets of waves. This construction does not retain the full little group. The ordinary +2 versus raw -4 normalization, ordinary origin dimension 583 and matched-image defect 329273 are unchanged. No global action or strict off-shell closure is inferred.
