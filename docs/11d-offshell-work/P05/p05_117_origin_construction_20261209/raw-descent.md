# Raw descent of the standalone 117: an overlap failure and a split construction

**Result.** The independently evaluated direct archive formulas fail a
strict chain descent identity already on a punctured double overlap.
This is a statement about those representative maps, not about their
descended field/gauge quotients. A different, split strict presentation
can be constructed on the puncture and extended coherently to the vertex,
but it does not recover the original raw ambient coordinate action.

## A concrete two-edge obstruction

Use the direct rule of the archived triple construction with
\(U_{ij}=S_i^{-1}S_j\), norm \(\eta=DD^\dagger=1-z\),
and \(u_2(z)=1+z/2+3z^2/8\). The induced map on the relative
parameters \(L^2\) is \(M=KM_{\rm sh}\). On the odd central
sector
\[
 K=u_2(z)\,u\,\mathcal R(D/u),\qquad u^2=\eta .
\]
On the even sector it is \(\mathcal R(D/u)\).
The scalar \(u_2\) is an actual factor of the **exact** lift, not
a truncated-gluing equivalence. The direct relative shear is the
degree-eight polynomial in \(-\phi n_{u_2Y}\). The latter generator
is linear in \(u_2Y\). The upper and lower diagonal parameters of
\(U^{-1}\) have the same \(\eta\), so the direct reverse rule uses
the **same** \(u_2\). The active factor has 128 central-even and
128 central-odd coordinates; after tensoring with the 78
relative multiplicity slots there are 9,984 odd parameter coordinates.

On the explicit archived alpha/beta overlap take the algebraic
curve \(a=b=1,\ v=xv_*\), with \(v_*^2=-2\). Then
\(\eta=x^2,\ z=1-x^2\) and the normal parameter is \(t=1-x^2\).
At a root of \(u_2(z)\), \(\eta\ne 0\) because \(u_2(1)=15/8\).
Both direct relative matrices extend as regular matrices at such a root:
the compact norm factor is regular after the finite étale norm-root
extension (or here simply use \(u=x\)); both shear matrices are exactly
identity there. Thus each determinant is zero, from its odd rows.
In particular
\[
 \det(M(U^{-1})M(U))\ne 1
\]
as a rational function on the curve. This disproves the strict two-edge
loop identity on the allowed overlap: the allowed curve open is dense
(it contains the tested null point \(x=1\)), and equality on it would
extend to the regular root just used. The root itself need not be
included in the allowed edge domain. Any additional spread denominator
\(b(\delta)\) nonzero at zero still leaves a dense open.

This is a test on the quotient of the **raw parameter module** by the
ambient ideal parameter submodule. Pullback parameters surject onto
\(L^2\) by coefficient splitting, so a strict identity on the raw
parameter module would force identity here. It therefore fails for
the original incoming raw gauge of the selected inverse-image
prequotient as well: the selected restriction preserves every
incoming gauge parameter. The separate explicit inverse of a single
forward edge is not claimed to fail. One may use that inverse rather
than reapplying the direct rule in the reverse direction. That fixes
the two-edge loop but does not provide strict triple coherence.
The archived weighted division proves the triple identities **modulo
genuine gauge**, which is precisely compatible with this obstruction.

## A strict split replacement using the actual local arrows

On the pinned trait \(J^1=0\) and \(d_J^2\) is injective.
Indeed, off the normal divisor the archived contraction gives
\(J\simeq I\). The ordinary ambient complex is exact at generic
non-null momentum, and the certified non-null \(B\) has no degree-one
or degree-two cohomology. The long exact sequence for \(I,A,B\)
then gives generic \(H^2(J)=0\). Since the parameter module is
free on the trait, its degree-two kernel is zero before localization.
The archived field/gauge quotient is free on the trait by the
injective strict equation symbol, so the incoming injection is split.
Spread both facts after inverting only a polynomial unit at null.

On a root chart let \(E_i\) be its selected quotient,
\(G_i=J_i^2\) its actual parameter module, and \(F_i\subset J_i^3\)
the inverse image of \(E_i\). The split exact sequence is
\[
 0\longrightarrow G_i\xrightarrow{d_i}F_i\xrightarrow{q_i}E_i
 \longrightarrow0 .
\]
Choose a section \(s_i\) of \(q_i\) using the chart's adapted bases.
Choose trivializations \(A_i:G\to G_i\) of the pinned free parameter
module, with \(G\) a single constant bundle of that rank. The explicit
coordinate map is
\[
 \Theta_i(g,e)=d_i A_i g+s_i e.
\]
If \(T_{ij}\) is the already descended quotient comparison, the
replacement on raw fields is
\[
 \Theta_i(1\oplus T_{ij})\Theta_j^{-1}.
\]
On parameters it is \(A_i A_j^{-1}\); on strict equations it is the
known ambient comparison. These are strictly coherent. Incoming
gauge commutes by construction. Outgoing equations commute because
their local map is \(D_i q_i\). This gives an actual local raw-chain
model with the same original arrows on each chart, and a global strict
presentation \(G\to G\oplus E_*\to S_*\). Its descent maps are **not**
the archived maps. In particular this construction does not retain
the prescribed ambient action on gauge coordinates or assert
compatibility with the archived raw supercharge lifts. If desired,
the trivial Spin action on the added gauge bundle gives a different
equivariant split model; it does not reproduce the pinned gauge action.

The split model extends coherently to \(G_R\to G_R\oplus E\to S\)
with the reflexive prolongations \(E,S\). Its incoming gauge
inclusion remains split at the residue field, and its vertex field
cohomology is \(\ker(D\otimes\kappa)\). This is an explicitly
chosen extension, not a free ambient raw vertex complex or a
literal specialization of the archived direct atlas. To recover
the latter one still needs corrected transitions preserving its
marked ambient identification (and a prescribed vertex lattice).
No physical coefficient, archived pseudo-gauge modification or
field equation was replayed.
