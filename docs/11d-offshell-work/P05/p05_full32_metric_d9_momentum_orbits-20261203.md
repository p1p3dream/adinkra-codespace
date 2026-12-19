# Signed orbit atlas and a common 50-row momentum lift

**Result.** One characteristic-zero \(B_8\) passes the prior 48-row chart and the full new block for radical sextuple \((0,1,2,4,5,6)\), including its signed transports. The joined minor is **47199 mod 65521**. This is one common lift, not separate sextuple fits. The full fixed-pair two-complement projection still has 4,632 sign-live orbits not joined to that lift.

## Orbit atlas in the actual quotient

Work at \(a=e_{16}+i e_{18}, v=e_{20}\), with \(m=\theta^{16}+i\theta^{18}\). The previous promotion gives \(E=m\wedge F\) with \([F]_m=[\iota_\eta E]_m\). The class is uniquely specified by \(E\): multiplication by \(m\) identifies the quotient with the ideal \((m)\). In particular transport does not assume the chosen \(\eta\) is invariant.

A signed compact operator in the atlas sends \(a\mapsto c a\) and \(v\mapsto s_v v\), with \(c^4=1\) and \(s_v=\pm1\). On the literal first-momentum defect \(gE=s_vc^4 E\), because \(E\) has lambda degree four and is linear in the spectator. As \(gm=c m\), uniqueness gives \([gF]_m=s_v c^3[F]_m\). Exactly the same character holds for the needed \(B_8\) class. The coefficient transport uses its inverse \(s_v c\), times the literal exterior permutation sign. The operators preserve the 14 complementary active labels, so the two-complement projection has no mixing with the \(n\)-bearing part. The checker binds all 384 operators to the archived signed group, the actual Clifford rows and orientation-preserving transverse actions.

The disjoint atlas covers all \(\binom{16}{6}\binom{14}{2}=728728\) rows. It first makes 527 radical orbits; for each radical representative it partitions the 91 active pairs by its setwise stabilizer and retains the transport signs. A conflicting stabilizer sign forces zero on both sides. Before the new join:

| Class | Signed orbits | Literal rows |
|:--|--:|--:|
| Forced zero | 29,166 | 637,672 |
| Previously joined block, sign-live | 7 | 72 |
| Previously joined beta orbit, sign-live | 1 | 6 |
| Unjoined, sign-live | 4,635 | 90,978 |

These are disjoint counts. Sign-live does not imply its actual source is nonzero.

## Exact compression and the common join

The selected orbit has three radical sextuples and three sign-live representatives, with active pairs \((17,19),(20,22),(24,26)\). Its target is the previously archived zero control, which had not been joined to the common lift. Both raw momentum insertions are already stored for all 91 tests on the representative sextuple. We reread no source or top contraction.

The first representative is **\(i\) times the old beta functional**, on every allowed \(B_8\). To prove this, include the spectator in the tensor weights, and project both test arguments to relative weight \((0,0,3)\) under the three compact line generators. The line character of \(a\) is \((0,0,-i)\), so the cubic lambda slot forces that relative argument weight. In the integral Gaussian adapted basis the two projected tensors have 64 terms and differ by exactly the factor \(i\). This is an exact compact Lie identity, not a relation fitted to the source or to tested primitive columns. The archived target obeys it because both targets are zero.

Keep the old six gauge pivots with minor \(15196\). Let \(P\) be the read on their six previously selected rows; \(Q\) the read on the two new independent representatives; and \(G\) the six old gauge columns. Read fresh gauges through the Schur map \(Q-QG(PG)^{-1}P\). In the computation this linear combination is formed on the literal right/left packets before transposed exterior descent. It removes the old six rows with the same common top fibre, not with a separate lift for either sextuple.

The two successful fresh gauges are \(q_0 h B\), with \(h=\theta\partial_\lambda\) the scalar Lorentz contraction on the upstairs trace-free representative, on symmetric-traceless highest pairings \(22100\) and \(22200\), both left and right copy zero. As \(q_0^2=0\), they preserve the whole theta-seven top. Their Schur square is
\[
  \begin{pmatrix}31202&52980\\24960&39883\end{pmatrix}\pmod{65521},
  \qquad \det=18556.
\]
Thus the common top and eight gauge rows have unit \(8949\cdot15196\cdot18556=47199\bmod65521\). The transposed Schur run finished in 12.76 s at 425,902,080 bytes peak RSS, with the existing move and entry limits. The proof uses a good-prime unit minor, not a modular fit to a target.

In characteristic zero, start from the saved common 48-row lift. For each of the two fresh gauges \(\gamma\), subtract \(G(PG)^{-1}P\gamma\) so it lies in the old row kernel as well as the global top kernel. Solve the resulting two-by-two square on the remaining two exact target values. This is a single correction preserving all previous rows. The exact compact identity gives the first new representative, and signed transport gives all three sextuples in this orbit. The new rows add 21 sign-live literal matches. The disjoint unresolved sign-live counts are **4,632 orbits and 90,957 literal rows**.

## Global budget and scope

The joint top and quotient readouts factor through the same active compact tensor panel at this fixed \(a\), with \(A_6\) retained at the prior choice. Its unrestricted invariant width is **128**: use the cubic active-spinor polynomial modulo the one quadric (dimension 800), one active spectator, and \(\Lambda^6 S_{\rm rad}\otimes\Lambda^2 S_{\rm act}\). The checker recomputes the compact singlet multiplicity. The known top rank 42 leaves a top-fibre image upper bound of 86. The joint lower bound is now 50, so at most 78 further independent read directions can be added in this panel. This is a global rank budget, not a proof that the bound is attained or that the remaining inhomogeneous equations are compatible. Nothing is asserted about another \(a,v\) or higher theta degrees.

[Joint receipt](p05_full32_metric_d9_momentum_orbits-20261203.json) · [Inventory](p05_full32_metric_d9_momentum_orbits-20261203-inventory.json) · [Disjoint atlas](p05_full32_metric_d9_momentum_orbits-20261203-atlas.json.gz) · [Inputs and logs](p05_full32_metric_d9_momentum_orbits-20261203-input.tgz) · [Read-only audit](../../../scripts/offshell11/p05_full32_metric_d9_momentum_orbit_audit.py).
