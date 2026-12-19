# Independent audit: no vertex-local free, irreducible raw pair

**Verdict.** Over the eleven-dimensional ambient vertex local ring,
no pair of finite free modules whose incoming arrow is generically
injective can have the actual selected field quotient on the entire
punctured local spectrum. This does not prohibit free presentations
with gauge-for-gauge, coherent nonfree presentations, or arbitrary
presentations that agree only at the generic point.

## Genuine incoming injectivity

On the pinned trait the ordinary literal pullback has \(J^1=0\):
\(A^1\to B^1\) is the identity on the coefficient space and \(L^1=0\).
The actual relative \(d_L^2\) is diagonal with nonzero signed powers
of the normal parameter. Hence a kernel element of \(d_J^2\) has
zero relative parameter and lies in \(I^2\).
Over the trait fraction field the ordinary non-null comparison
gives \(H^2(A)=0\); the certified Cartan comparator has \(H^1(B)=0\)
at non-null momentum. The long exact sequence of
\(0\to I\to A\to B\to0\) therefore gives \(H^2(I)=0\).
Since \(I^1=0\), this is injectivity of the degree-two ideal arrow
over the fraction field, with no choice of incoming representative.
Freeness of the coefficient modules then gives injectivity before
localization as well. This is also the argument obtained by using
the off-null relative contraction \(J\simeq I\). It is not a claim
that one can read injectivity from just a null closed-field array
or a numerical generic rank.

Taking the inverse image of the selected field quotient only
restricts the codomain. It retains the very same \(J^2\) and same
incoming image, so the kernel remains zero. This is a direct
test of the original raw arrow, independent of whether its
representatives descend strictly.

## Depth obstruction

Let \(R=\mathcal O_{X,0}\) and \(\mathfrak m\) its maximal ideal.
If a putative vertex pair \(P_2\overset g\longrightarrow P_3\)
of finite free \(R\)-modules has generically injective \(g\),
its kernel vanishes: it is torsion inside a free module over a
domain. Thus \(Q=\operatorname{coker}g\) has a free resolution of
length at most one, and depth at least ten. If \(Q\) is identified
with the actual \(E_*\) on the whole punctured local spectrum,
then \(Q\) is locally free there. In particular any torsion is
supported at the closed point and vanishes by the depth bound.
It is S2 (free off the closed point, depth at least two there)
and hence reflexive over the regular, normal ring \(R\).
Equivalently, depth at least two identifies it with the direct
image of its restriction. Therefore \(Q\simeq E\), the unique
reflexive prolongation.

The bound contradicts depth \(E=2\). This last equality uses
the actual matched \(0\to E\to S\to C\to0\) and the accepted
nonzero defect \(W/C=H^1_{\mathfrak m}(C)\): reflexivity
gives \(H^1_{\mathfrak m}(S)=0\), so the defect injects into
\(H^2_{\mathfrak m}(E)\). The depth of \(E\) is already at least
two by reflexivity. Auslander–Buchsbaum gives projective
dimension nine, but the depth contradiction does not need the
rest of the derived Betti table or the exact value of the defect.
If \(Q=E\) is demanded at the vertex itself, the free-resolution
argument suffices without the puncture/reflexivity step.

The result does not say there is no genuine free complex:
a free presentation with nonzero reducibility kernel is not
excluded; in a full free resolution its necessary length is
nine. The coherent split replacement in raw-descent.md has
nonfree \(E\) in its raw field term at the vertex and evades
this obstruction. No raw physical panel or signed matrix was
replayed.
