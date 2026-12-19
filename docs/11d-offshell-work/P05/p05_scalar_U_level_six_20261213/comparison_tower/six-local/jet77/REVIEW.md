# Two pure spinor-top 77 supports: dual second-layer audit

**Scope.** Supports `(77,45,44,28,27,8)` and `(77,45,44,28,27,18)` only, characteristic zero. This is a necessary test for the strict free quotient, not an existence result or a claim about other tops. No change to the underlying ordinary or selected wave counts.

## Result

Write (t=x_{77}>0, x=x_{45}), with (x_{44}=x+t) and (x_{27} >= x_{28}+t) as required by SPIN-SWAP. In the independently normalized dual 0234 first image let P, Q and Z acting on the top multiplicity space denote the three remaining skew parameters for output grades 2, 3, 4 respectively. The same identities hold over the field of definition of the top multiplicities, or its complexification. Set

```
UP =  I/2 + P(23 I/8 - 25 Z)
UQ = -I/2 + Q(11 I/4 - 10 Z)
r* = rank of the vertical concatenation of UP and UQ.
```

The dual (T_2) first-jet composite has rank (t+r_*); necessarily (x >= t + r*). If (x=t), both UP and UQ vanish. In particular both parenthesized matrices are invertible and (P=-\tfrac12(23 I/8-25 Z)^{-1}), (Q=\tfrac12(11 I/4-10 Z)^{-1}). No commutation hypothesis is used in obtaining the test.

**Two copies per top do not follow from this composite and exterior-square descent.** For every (t), the exact assignment (P=-2I/9, Q=I/5, Z=I/40) gives (r_*=0). It satisfies the full skew sign equations and the tested exterior-square condition, with rank exactly (t) on (T_2). This is not a realization of all strict charge relations. Neither support is excluded by this test. The archived hook cones even contain `(1,1,2,4,5,1)` in both cases, meeting the displayed multiplicity bounds when (r_*=0); this is not a physical candidate.

## Normalization, computation and audit

Normalize the dual first projection on each grade by (X(v)z|_J=v^T G_J z) on the spinor with the identity on its top multiplicity space. For the derivative (F), the differentiated square fixes the symmetric part of (F(u)X(v)) by BRIDGE. On output blade (I), input blade (J) of grade (s), its identity term is (\delta_{I,J} u^Tv); its other symmetric continuation can be taken as (-u^T G_I G_J^T v) times the top-return matrix for grade (s). As a map of letter times first-image representations this latter full Clifford product factors through the top spinor and drops out on (T_2). On skew products, signed axis flips pin the Clifford mask up to odd volume, and oriented signed permutations identify each ordered pair orbit at fixed grades and intersection size. The undetermined coefficient is therefore one endomorphism of the top multiplicities per such orbit, not a scalar or independently selectable entry per blade. This applies to all three output grades, not just grade 2.

In BRIDGE's conjugation identity, the right side is (I_t) tensored with the symmetric-axis target (15 on the identity, -1 on the other 135 axes). This uses the top return identity (F(v)X(v)=|v|^2 I_t) and (X(v)^2=0) after inserting the normalized first map. The equation is linear in these multiplicity matrices, so the same rational elimination applies entrywise. `rank.rs` checks exact ranks (4/5,5/6,5/6) by integer elimination; `conditions.rs` checks all 408 sign equations, so these affine rows have exactly one free endomorphism apiece. Set (P=d_{2,4,2}, Q=d_{3,4,2}, Z=d_{4,3,2}), where the three subscripts are output grade, input grade and intersection size.

The literal highest (T_2) calculation in `t2.rs` uses the same three blade injections in the two independent compact Clifford frames. The raw norms differ by the common choice of highest-vector scale; the complete normalized table agrees. Multiplying those entries by the skew parameters and adding the identity gives the following block matrix, with input grades 2, 3, 4:

```
2: ( I/2 + 9P/4,    -5I/2 + 25P/4,    35P/2 )
3: (-I/2 + 5Q/2,     5I/2 - 11Q/2,     7Q   )
4: (-I/20 + 2Z,     33I/20 - 10Z,      7I/5 )
```

The positive eigenspace of the two-letter swap is the line ((5,1,-1)) tensored with the top multiplicities, in this injection convention. This follows from the Gram and diagonal norm entries in `flip.log`; the displayed composite kills it identically. Thus exterior-square descendance is built in. Use coordinates (u=x_2-5x_3, v=x_3+x_4) on the remaining two copies of the multiplicity space. On the kernel of the last row (v=(I/28-10Z/7)u); the other two rows give UP and UQ. The fixed (7I/5) pivot gives exact rank (t+r_*). In the explicit rank-(t) example the output is independent of (u) and the entries on (v) are ((-35/9,7/5,7/5)I).

## Capacity, additivity and the next missing check

Both supports have (3t+x) slots of (T_2=432) at height 13, from the `3311` row `[2,0,1,0,0]` of the top-five layer table; the sixth entries do not contribute. In the notation of PARENT, the forward 023 uses at least (t) actual (T_2) copies by the BRIDGE (1/2) block. The indexed dual uses at least (t+r_*) by the first-jet composite above. Their enlarged second images mutually annihilate. The differentiated mixed composite factors through Ann(R_2)/L_2, so its rank adds to both images; the signed (2,3) by (2,4) swap minor of absolute value 10485760 gives at least (2t) in the mixed composite with the common top multiplicities. Thus (3t + x >= t + (t + r*) + 2t), without a generic transversality assumption on any separate factors.

At (x=t) the dual actual two-letter image on (T_2) must have rank exactly (t). Consequently the graph (v=(I/28-10Z/7)u) is not just a first-jet null graph: it is the literal second-word relation subspace in the negative swap eigenspace. A next obstruction would need to use that relation together with the missing dual (G_1) first-letter space, or use additional charge identities that reduce the allowed (P,Q,Z). For example, uniformly proving that the degree-12 exterior quotient by the first relations and this second-word graph vanishes would force a last dual descendant at length at most 11 and thus at indexed height at least 4, where the given support has no head. This quotient, or a weaker highest-type version sufficient to exclude the remaining possible head, is not evaluated here. The rank-(t) example cannot be used to infer a longer-word realization or strict closure.

The new Rust audits are isolated alongside this note. `archive.sha256` binds the read-only inputs relative to the repository root and `audit.sha256` binds this note, proof code and logs.
