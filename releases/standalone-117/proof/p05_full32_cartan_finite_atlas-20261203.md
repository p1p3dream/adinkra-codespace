# Finite algebraic atlas and an invariant ideal subsheaf

**Result.** The marked pullback fields modulo actual gauge descend to a coherent Spin-equivariant algebraic sheaf on punctured momentum space. The relative torsion readout descends and has a nonzero proper invariant kernel. This is not descent of the chosen free complexes or of a kinetic operator. The statement concerns the whole field/gauge quotient, not irreducibility of the old physical solution space.

## Eleven spin charts cover the punctured base

Let \((k,\ell,u_i)\) be the normalized rational Witt frame, \(k\cdot\ell=1\), \(i=1,\ldots,9\). Take the null anchors
\[
 \ell,\quad k,\quad \ell_i=k+u_i-\tfrac12u_i^2\ell .
\]
They span: \(\ell_i-k+\tfrac12u_i^2\ell=u_i\). Since the bilinear form is nondegenerate, the eleven principal opens \(p\cdot\ell_i\ne0\), including those for \(\ell,k\), cover the complement of the zero vector as a scheme. No norm or sign restriction on the transverse basis is needed. The checker verifies the eleven literal pairings and their rank; the determinant on the archived Witt coordinates is \(1024\).

Use the rational constant spin frames \(G_i=1,W,N_\ell(u_i)W\), respectively, with the original fixed \(W\) swapping \(k,\ell\). In each case \(G_i\ell\) is the named anchor. Write \(G_i^{-1}p=\alpha_i k+v_i+\beta_i\ell\), with \(s_i^2=\alpha_i=p\cdot G_i\ell\). The section is \(G_i S_a(G_i^{-1}p)\) using \(s_i\) in its boost. The checker verifies all eleven frame inverses, spin pairings, null anchors and dual normalizations. The seed \(k+t\ell\) has the common \(t=p^2/2=-2\delta\), independent of frame. Each root chart is finite étale and faithfully flat over the corresponding principal open. This is an algebraic construction over \(\mathbb Q\); it does not require a real square root on every real momentum.

## Every edge and triple near the common null locus

For any two of these sections, the direct matrix \(U_{ij}=S_i^{-1}S_j\) is an actual spin stabilizer of the same seed. The generic block argument (upstream archive: `p05_full32_cartan_triple_cocycle-20261203.md`) used no specialization of a frame: commutation with the slash forces blocks \(\begin{pmatrix}D&T\\tT/2&D\end{pmatrix}\), and the adjoint on \(L\) gives scalar \(\eta=DD^\dagger\) and transverse \(D^\dagger T\). The same direct compact-plus-shear prescription and exact parameter division therefore give the edge in the open where \(\eta u_2\det M_{{\rm sh},s}\) is a unit. These factors are \(1\) on the common null locus. The compact norm-root expression descends to the given spin chart by central-sector sign invariance, as before; there is no further square root. Flatness of the root-chart fibre products over the base keeps \(\delta\) a nonzero divisor.

The weighted BCH proof (upstream archive: `p05_full32_cartan_triple_cocycle-20261203.md`) applies to every triple of these matrices. It uses only the exact spin multiplication law, the strict compact group action and its center, and the restored nine-generator bracket modulo the two-sided source-weighted ideal. In the normal jet modulo \(\delta^2\) the compact-reduction kernel has Lie class at most three. The source-weighted comparison with the exact transitions only needs their parameter congruence, of order at most two; composition respects that congruence even when a parameter maps through a shorter relative slot. The exact quotient maps then satisfy the cocycle by division in actual \(J\), not by claiming the exact polynomial matrices themselves form a representation. This covers repeated charts and distinct roots as well. In particular for a repeated frame with a single root flip the edge is \(U=-I\), its shear is zero and the compact center acts strictly with its actual parity. The deck involution squares to the identity and acts on physical charge labels with a minus sign. Independent signs assigned to edges are neither needed nor allowed.

The same frame-independent construction of the finite charge comparison (upstream archive: `p05_full32_cartan_finite_charge_equivariance-20261203.md`) gives charge covariance of every edge on these opens. Its hypotheses are exactly the generic compact-plus-nine-shear decomposition, the sealed restored mixed brackets, and the two source lengths. These hold here without a new evaluated coefficient or bracket panel.

## On \(D(t)\), descend through the ambient ideal complex

Put \(I=\ker(\pi:A\to B)\). Where \(t\ne0\), the relative complex contracts by \(h_L(e)=\delta^{-m}s,\ h_L(s)=0\) in its signed basis. Lift \(f h_L\) to a degree-minus-one map \(c_A:L\to A\) using a regular coefficient section, and set \(g=d_A c_A+c_A d_L\). Then \(\pi g=f\), so \(J\cong I\oplus L\) via \((x,l)\mapsto(x-g(l),l)\). The canonical inclusion \(i:I\to J\) has chain retraction \(r(x,l)=x-g(l)\), and with \(H(x,l)=(g h_L l,h_L l)\),
\[
 1-ir=d_JH+Hd_J .
\]
This is an actual homotopy in the pullback, since \(\pi g=f\).

In physical coordinates the ambient ideal \(I(p)\) and its charge operators are canonical and already Spin-covariant. On \(D(t)\), use this ideal and the inclusion/retraction for chart comparisons. More generally, any difference \(T\) of closed triangular maps of parity \(b\) with the same restriction on \(I\) has \(Ti=0\), hence
\[
 T=T(1-ir)=(-1)^b\partial(TH).
\]
For even transitions this compares any two choices, or any two composites with the same principal spin map on \(I\), by genuine homotopy. For odd charges apply it to \(\widehat Q-iQ_I r\), since the hatted charges restrict exactly to the ambient \(Q_I\). This gives charge compatibility on the complement without a choice of singular transition at \(t=0\). On the intersection with the near-null edge opens the two prescriptions coincide on fields modulo actual gauge by the same formula. The use of \(1/t\) is confined to \(D(t)\); it is not present in the near-null prescription.

## Effective descent, and the invariant kernel

Take local \(\mathscr E_i=J_i^3/d_JJ_i^2\) as the cokernel sheaf, with no closed-field condition. It is coherent because the indicated ghost and theta degrees have finite coefficient modules. The two prescriptions above cover every pairwise and triple intersection: at a common null point all relevant edge units are nonzero, and away from null use the contraction. They give exact isomorphisms and exact cocycles on these quotient sheaves. The root-chart fibre products, including their deck components, are covered, so faithfully flat étale descent is effective for the coherent sheaf. The resulting \(\mathscr E\) lives on the punctured momentum scheme, not merely on its spin root covers. The representatives and free complexes have only comparison modulo homotopy or gauge; a strict descended complex is not asserted.

For Spin equivariance one may use the same argument with the group variable included: between \(p\) and \(g p\) the matrix \(S_j(gp)^{-1}g S_i(p)\) is again a stabilizer of the seed. Factor it and use the same edge and product comparisons near null, and its restriction to the ideal on \(D(t)\). These are algebraic identities and agree on chart, deck, and group-product overlaps, so they give the Spin action on \(\mathscr E\). They also intertwine the physical charge labels by the finite charge comparison. This is Spin, not a claim that the spin center acts trivially or that the action factors through the orthogonal group.

The projection \((x,l)\mapsto l\) descends to a surjective equivariant map to the relative torsion sheaf \(\mathscr T\): on the root charts it is \(L^3/d_LL^2\), with its induced \(M\) transitions and \(q\) charges; on \(D(t)\) it is zero. On the charts the multiplicities of lengths \(1,2\) are \(68,10\), tensored with the 256-dimensional left active factor. Its null fibre is nonzero on the entire nonzero null locus. These are lengths of a field quotient, not a spectrum.

Locally, a class projecting to zero in \(\mathscr T\) has \(l=d_Ls\); subtract the genuine gauge parameter with relative slot \(s\) to reach an ideal field. Conversely a boundary of an ideal field represented by a parameter \((x,s)\) has \(d_Ls=0\). Since \(\delta\) is a nonzero divisor and \(L\) is free, this implies \(s=0\). Thus the kernel is the actual ambient ideal field/gauge sheaf and there is a short exact sequence
\[
 0\longrightarrow \mathscr I^3/d\,\mathscr I^2
 \longrightarrow \mathscr E\longrightarrow \mathscr T\longrightarrow0 .
\]
On ideal fields every edge is the original ambient spin action, and the charges are the original ambient ones, so this identification is equivariant. This argument is sheafwise, not an assumption that tensoring this sequence to a null fibre preserves injectivity.

The kernel is nonzero independently of the torsion count. At \(p=k\) the archived nonboundary gravitational physical column \(X\) has the literal Cartan primitive \(d_B b=\pi X\). Use \(x_0=X-d_A\widetilde b\in I^3(k)\); a genuine gauge boundary would make \(X\) an ambient boundary, contrary to the sealed witness. The coefficient ideal \(I^3\) is momentum-independent before adding the differential, so this element extends as a local ideal field without any field equation at neighboring momenta. Its germ is not gauge, since any such equality would specialize at \(k\). This is a nonzero proper invariant subsheaf of the **whole field/gauge quotient**. It neither gives a second ordinary solution multiplet nor decides reducibility or irreducibility of the old physical solutions. The origin \(p=0\), a kinetic action and the spectrum are excluded.

[Exact receipt](../evidence/p05_full32_cartan_finite_atlas-20261203.json) |
Checker (upstream archive: `p05_full32_cartan_finite_atlas.py`).
