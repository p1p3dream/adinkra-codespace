# A new polynomial null module passes the socle balance test but fails every physical-line quotient

29 November 2026.

A new Lorentz-equivariant polynomial readout and completed gauge give a constant-rank exterior quotient with a nonfree radical module at nonzero null momentum. The null radical module is self-dual before removing any physical line. Nevertheless **no pair of socle lines** at \(p\) and \(-p\) has quotients that are Ward duals of each other. This rules out a kinetic with exactly one active physical simple, before a kinetic coefficient solve. It is a result for this readout and gauge, not all linked presentations.

## Actual polynomial readout and gauge

Let \(V=\mathcal S\otimes H\) carry the previous full polynomial exterior supercharges \(\delta_x=\iota_x+\varepsilon(\kappa_p(x,-))\), leaving the old carrier factor \(H\) inert in this chart. Keep the inherited ordinary gauge in each \(V\) factor, and let \(q=\eta(p,p)\). Define \(D_x=\iota_x-\varepsilon(\kappa_p(x,-))\) and the shifted one-step slash readout
\[
 A(\Pi(\zeta\otimes v))=D_{\slashed p\zeta}v.
\]
Let \(B_{16}\) be the polynomial readout from \(C_{\rm ch}^{\otimes16}\otimes V\) given by the order-16 products
\[
 B_{16}(\zeta_1\otimes\cdots\otimes\zeta_{16}\otimes v)
   =D_{\slashed p\zeta_1}\cdots D_{\slashed p\zeta_{16}}v.
\]
No antisymmetry in the charge parameters is imposed off shell. Use the raw direct sum of the \(B_{16}\) domain, the \(A\) domain, and one copy of \(V\), with a single readout
\[
 L'(b,a,v)=B_{16}b+qA a+q^2v.
\]
The supersymmetry on the three raw factors is respectively \(\delta_x,-\Pi\delta_x\Pi^{-1},\delta_x\), acting only on the original \(V\) factor with the indicated parity. The \(D\)'s anticommute with \(\delta\), so the even readout intertwines all charges before taking equations and preserves inherited gauge. The additional gauge is the full polynomial kernel of the induced \(L'\) modulo inherited gauge, or equivalently its preimage in the raw fields together with inherited gauge. This is finitely generated and \(Q\)-stable. Below, local unit minors show which part of this polynomial gauge is specialized; the gauge is not added by declaring a fibre kernel afterward. It is a candidate gauge presentation prior to choosing a kinetic.

For \(q\ne0\) the \(q^2\) slot makes the readout surjective. The quotient retains the entire previous nonnull exterior module, including the ordinary old field quotient as the previous split copy. No new-kinetic or old-action statement is implied.

## Exact image lattice at nonzero null momentum

Work locally at a nonzero null point \(p_*\). Use the [orthogonal charge split](physical-fk-full32-saturated-slash-graph-20261129.md) into rank-16 active and radical lifts with \(\kappa|_N=q b_N\), where \(b_N\) is invertible. The charge image of \(\slashed p\) is exactly \(N+qC_{\rm a}\) locally: modulo \(q\) it is \(N\), and \(\slashed p^2=qI\) supplies \(qC_{\rm ch}\). Thus each factor in a product of slash \(D\)'s is a linear combination of radical contractions, radical wedges multiplied by \(q\), and active-factor operators multiplied by \(q\). Write \(V_j\) for radical exterior degree \(j\), with the active exterior and old quotient factors understood.

By the earlier one-step calculation \(\operatorname{im}A=\bigoplus_{j<16}V_j\oplus qV_{16}\). The terms \(q\operatorname{im}A\) and \(q^2V\) therefore span \(qV_j\) at all lower degrees and \(q^2V_{16}\) at top. Modulo \(q\), the \(B_{16}\) products are pure contractions into \(V_0\), which they span. In any product term with fewer than two factors of \(q\), there are at least 15 radical contractions and at most one radical wedge, so it cannot land in \(V_{16}\). Consequently the **actual** image is the free local lattice
\[
 \operatorname{im}L'=V_0\oplus\bigoplus_{j=1}^{15} q V_j\oplus q^2 V_{16}.
\]
The equality does not use a polarization defined only on the mass shell. The unweighted degree-zero block is generated modulo \(q\) by \(B_{16}\), hence has a unit minor in the weighted coordinate readout after the other summands are included. A unit-minor right inverse \(S\) of the lattice-coordinate readout \(\widetilde L'\) gives the local gauge generators \(I-S\widetilde L'\), with parameter relations \(\operatorname{im}S\). Clearing unit denominators produces polynomial generators with the same specialized images. The exact local splitting proves that the gauge quotient has constant rank and its fibre is the **lattice** fibre, not the smaller pointwise output image. This holds at both \(p_*\) and \(-p_*\).

## Null radical and candidate socle lines

Remove the active complex matrix factor \(\operatorname{Mat}_{256}\), yielding \(c=126{,}720\) copies of the following radical module \(M\), as in the one-step lattice. The active chirality twist removes the tensor parity on the other factors by conjugation on radical degree, without changing the description of the radical generators.

The weights of the actual radical basis are \((0,1,\ldots,1,2)\). At null the wedge by \(b_N(n,-)\) survives from degree 0 to 1 and from degree 15 to 16; the contractions survive at every interior boundary \(j\to j-1\) for \(2\le j\le15\). These are all arrows. In particular the lower and upper weights are mirror complements: a radical degree and its complementary degree have weights adding to two. The Berezin pairing between \(p_*\) and \(-p_*\), restricted to these local lattices, is divisible by \(q^2\). Dividing that common factor in the lattice coordinates gives an ordinary perfect pairing there, with the unchanged exterior Ward identity. This is an exact local self-duality control for the unquotiented radical module, not a proposed global invariant kinetic with an old-action pullback.

The socle \(\operatorname{Soc}M=\ker u_1\cap\cdots\cap\ker u_{16}\) consists of degree 1 and weighted degree 16. The top \(M/JM\), where \(J\) is the radical augmentation ideal, consists of degrees 0 and 15. Hence both have dimension 17. The weighted top vector itself and each vector in the degree-one block furnish candidate socle lines on the multiplicity module. All socle vectors lie in \(JM\): degree 1 is in the lower wedge image, and degree 16 is reached by applying the upper wedge \(b_N(n,-)\) to \(\iota_n\omega_N\) with \(b_N(n,n)\ne0\). Thus the socle-balance obstruction from the previous module does not reject this construction before a line is chosen.

## Every line fails the Ward-dual quotient test

The following argument applies to any line \(\ell\subset\operatorname{Soc}(M^{\oplus c})\), including a line with components in both socle degrees or in several copies. Suppose \(Jx\subset\ell\). Project into each copy and into each radical degree, requiring each generator's image to have support only in the two socle degrees. Contraction forces the source components in degrees 3 through 15 to vanish: their contraction images go to degrees 2 through 14, where no other arrow can cancel them. The only remaining non-socle constituents are degree 0 and degree 2. The degree-one output map from the generators into that copy is
\[
 n\longmapsto \alpha\, b_N(n,-)+\iota_n\omega_2.
\]
It has rank at most one if its image is contained in the projection of \(\ell\). Its symmetric part has rank 16 when \(\alpha\ne0\), whereas the symmetric part of a rank-one map has rank at most two. Therefore \(\alpha=0\). The remaining skew contraction map has even rank, so rank at most one implies \(\omega_2=0\). This works in each copy, and proves \(x\in\operatorname{Soc}(M^{\oplus c})\).

Consequently quotienting by **any** socle line decreases the socle dimension by one without creating a replacement and leaves the top unchanged. The same proof holds at \(-p_*\). The resulting dimensions are
\[
 (\dim\operatorname{Soc},\dim\operatorname{Top})
   =(17c-1,17c)=(2{,}154{,}239,\ 2{,}154{,}240)
\]
at either sign, whereas Ward duality interchanges them. It follows that no choice of lines \(\ell_+,\ell_-\) makes the two quotients Ward dual. The contradiction occurs before imposing the additional parity and little-group conditions, so it covers every line that could satisfy those conditions as well. A kinetic with one active simple in its null kernel would require exactly those paired line quotients; this presentation is therefore ruled out. The conclusion does not rule out a different weight pattern, mixed readout, or gauge action.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-double-cap-null-lattice-exact.json) replays a four-generator integer control, including all 256 ordered slash-\(D\) words, a full weighted-image-rank check, and the two pure and one mixed line quotients. The proof above handles all 16 radical generators and every line without constructing a product-sized array.

The [degree-diagonal obstruction](physical-fk-full32-diagonal-radical-lattice-obstruction-20261129.md) now extends the negative pairing test to arbitrary orientations and direct sums in the declared class. Changing only which whole exterior degrees carry powers of \(q\) will not produce a one-simple physical kernel.
