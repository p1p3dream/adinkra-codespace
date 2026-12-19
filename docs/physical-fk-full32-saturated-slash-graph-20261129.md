# Saturating the linked slash gauge removes the rank jump, but not the null-spectrum obstruction

29 November 2026.

The [linked slash graph](physical-fk-full32-slash-graph-20261129.md) with its listed generators loses \(32{,}953{,}152{,}798{,}720\) gauge directions per parity at nonzero null momentum. This by itself rules out **every** polynomial kinetic annihilating those listed generators. Completing the gauge to the full polynomial Noether kernel of the original graph kinetic actually repairs this rank jump and produces a nonfree null radical module. Even with these two improvements, **any** invariant kinetic descending against that completed gauge has at least **14,192,640** null Euler modes per parity. The bound is for this completed graph gauge and supercharge action, not for different linked gauges.

## Rank-drop screen for the listed generators

On the quotient by the inherited ordinary gauge let \(d=495\cdot2^{31}\) denote the main exterior field dimension per parity and \(k=495\cdot2^{15}\) the surviving main quotient at nonzero null momentum. The actual listed linked gauge \(G=(A,qI)\) has generic rank \(32d\) in each parity because the compensator has 32 charge slots. At null \(G=(A,0)\), with image only in the main summand and rank \(d-k\). The full field quotient thus gains \(31d+k\) directions in each parity at null. The rank of a polynomial kinetic annihilating the listed generators is at most \(d\) generically and cannot grow on specialization. Thus the Euler quotient has dimension at least \(31d+k\) per parity, even for a kinetic unrelated to the original factorized one. This bound does not cover adding further polynomial gauge generators.

More generally, for finite free raw fields, the null Euler dimension modulo a specified polynomial gauge is at least the generic-to-null gauge-rank drop. The comparison uses ranks of the **combined images** of the actual gauge columns, not ranks of their parameter spaces.

## Actual polynomial gauge completion and constant-rank quotient

Keep the raw fields, \(Q\), and readout \(L(v,u)=qv-Au\) of the linked graph. Complete the gauge after the inherited ordinary gauge by using the full polynomial module \(\mathfrak G=\ker L\). This equals the polynomial Noether kernel of the original \(K_X=L^\dagger K_\otimes L\) there: the equality holds over the fraction field since the old quotient kinetic is nondegenerate and \(L\) is onto; vanishing of \(L\) then holds as a polynomial identity on the torsion-free old field quotient. Conversely \(L=0\) implies \(K_X=0\). The gauge is finitely generated over the polynomial ring and \(Q\)-stable since \(L\) intertwines. It is not defined by enlarging the gauge separately at the null fibre.

Localize the polynomial ring at a nonzero null point \(p_*\) and denote its maximal ideal by \(\mathfrak m\). The inherited ordinary gauge quotient is locally free there: each gauge has its constant nonzero-momentum rank and a corresponding unit minor. Split the charge bundle locally as \(C_{\rm ch}=C_{\rm a}\oplus N\), where \(C_{\rm a}\) has rank 16 with a unit \(\kappa\) minor and \(N\) is its \(\kappa\)-orthogonal complement. Over \(q=0\), the rank of \(\slashed p\) is exactly 16 locally and its image equals its kernel. This equality holds over the localized ring modulo \(q\), not just on points: choose 16 vectors with independent images at \(p_*\). Those vectors and their images together form a basis at \(p_*\), since applying \(\slashed p\) to a possible relation first kills the image vectors. The change-of-basis determinant is a unit, so this is also a local basis modulo \(q\). In that basis \(\slashed p\) takes the first half to the second and kills the second. The charge metric on \(N\) therefore has the form \(q b\). The form \(b\) is locally invertible: \(q\kappa^{-1}=\slashed p\,C^{-1}\) in the original chart is regular and its \(N\)-block in the orthogonal chart equals \(b^{-1}\).

Choose a constant charge spinor \(\zeta\) with \(\kappa(\zeta,\zeta)\) a unit at \(p_*\). Since \(\slashed p^\mathsf{T}C=-C\slashed p\), the square of \(D_{\slashed p\zeta}\) is \(q\,\kappa(\zeta,\zeta)\). In particular \(qV\subseteq\operatorname{im}A\) locally. Modulo \(q\), the same polynomial \(A\) is the collective contraction by \(N\); its image is the entire submodule of radical degrees below 16. With \(V_<\) and \(V_{\rm top}\) denoting respectively those lower radical degrees and the top one, each tensored with the active exterior factor and old field quotient, the actual image lattice is
\[
 \operatorname{im}L=\operatorname{im}A=V_<\oplus qV_{\rm top}.
\]
Here equality follows by taking the inverse image of the mod-\(q\) image, since \(qV\) already lies in \(\operatorname{im}A\).

There is a local generating matrix for the completed gauge. Write \(A=(A_<,q\widetilde A_{\rm top})\) in the ordinary \(V\) coordinates. With the lattice coordinates above the readout is
\[
 \widetilde L(v_<,v_{\rm top},u)
   =(qv_<-A_<u,\ v_{\rm top}-\widetilde A_{\rm top}u).
\]
Choose a right inverse \(R\) to \(A_<\) from a unit minor at \(p_*\); one exists because the null contraction image is all \(V_<\). Then \(S(w_<,w_{\rm top})=(0,w_{\rm top}-\widetilde A_{\rm top}Rw_<,-Rw_<)\) obeys \(\widetilde L S=I\). The columns of \(I-S\widetilde L\) generate the local polynomial kernel, with all parameter relations given by the image of \(S\) in these coordinates. It suffices to clear unit denominators to obtain polynomial Noether generators with the same specialized image, and to lift back through the locally free ordinary gauge quotient if using raw fields. Globally the gauge is the intrinsic \(\ker L\), independent of the chart. The local identity only exhibits its generators, not a new contractible addition to the raw fields.

The quotient by the actual completed gauge is the free lattice of rank \(d\) per parity. Since the lattice is locally free, the gauge sequence splits as a sequence of modules locally and remains exact after taking the fibre. Thus the fibre is \((\operatorname{im}L)/\mathfrak m(\operatorname{im}L)\), **not** \(\operatorname{im}L(p_*)\) in the old output. Completing the polynomial gauge has repaired the rank drop at every nonzero null point. The nonnull quotient remains the original exterior field module modulo ordinary gauge.

## Radical action on the corrected fibre

The active complex Clifford factor at null is \(\operatorname{Mat}_{256}(\mathbb C)\). The radical \(N\) has dimension 16. After removing the active matrix factor, let \(M\) denote one copy of the radical lattice fibre. It has all unweighted lower grades \(0,\ldots,15\) and a distinct top vector \(q\omega_N\), kept as a nonzero lattice basis vector when taking the fibre. On an unweighted lower vector of degree \(j\), \(Q_n\) is contraction by \(n\), with one additional term at \(j=15\): wedge by \(b(n,-)\) into the **weighted** top slot. The other wedge terms carry \(q\) into unweighted degrees and vanish. The action kills the weighted top vector because its contraction carries \(q\) into unweighted degree 15.

The ordinary exterior generators in the active commutant are \(u_n=\Gamma_*Q_n\), as in the [exterior proof](physical-fk-full32-exterior-tensor-dilation-20261129.md). This replaces the tensor parity on the other factors by an invertible involution \(W\) commuting with the active action. Conjugating on radical degree \(j\) by \(W^j\) untwists it; both nonzero wedge and contraction terms change degree by one. Thus the numerical radical invariants of each copy are the ones specified directly above. The number of copies after active matrix extraction is \(2^{16}\cdot495/256=126{,}720\).

Write \(J\) for the augmentation ideal generated by the 16 radical generators. The joint kernel of all generators has dimension 2 on \(M\): the ordinary degree-zero slot and the weighted top slot. On any other degree, vanishing of all contraction components forces the vector to be zero. The image \(JM\) contains the weighted top slot by choosing \(n\) with \(b(n,n)\ne0\) and applying \(Q_n\) to \(\iota_n\omega_N\): the contraction vanishes and the wedge is nonzero. After this slot is separated, contractions produce all grades 0 through 14. Nothing reaches the unweighted degree-15 slot. Hence the socle \(\operatorname{Soc}(M)=\{w:Jw=0\}\) has dimension 2, while the top \(M/JM\) has dimension 16. For a free exterior module these dimensions are equal. The completed gauge therefore meets the nonfree-radical test in a concrete way.

## Obstruction for every invariant kinetic on this completed gauge

An even invariant kinetic descends to an intertwiner \(f\) from the null fibre to the formal graded dual of the fibre at \(-p_*\), by its Ward identity. The active matrix factors can be extracted on the two sides; use exterior \(E_N\)-linearity on the remaining multiplicity modules. The formal dual sign and active chirality twist do not change the common kernel dimension of the radical generators on the target: the common kernel in the dual is the annihilator of the sum of images in the original. Thus on these reduced modules \(X,Y\), with \(c=126{,}720\), the socle dimensions are \(2c\) in the source and \(16c\) in the target, respectively. The total dimensions agree.

Let \(K_f=\ker f\) on the multiplicity spaces, \(a=\dim K_f\), and \(W=f^{-1}(\operatorname{Soc}Y)\). Equal source and target dimensions imply \(\dim W\ge\dim\operatorname{Soc}Y=16c\). For each \(w\in W\), every \(u_i w\) belongs to \(K_f\). The map \(w\mapsto(u_1 w,\ldots,u_{16}w)\) into \(K_f^{16}\) has kernel \(\operatorname{Soc}X\), since an intertwiner takes the source socle into the target socle. Consequently
\[
 16c\le \dim W\le 2c+16a,\qquad a\ge110{,}880.
\]
Restoring the 256-dimensional active factor and using an invertible odd active charge to pair the two parities gives **at least 14,192,640 null Euler modes per parity**. This rejects the completed slash graph before any coefficient fit on a new kinetic. The larger \(2^{39}\) lower bound still applies if the original factorized kinetic is kept.

A different constant-rank gauge with output and formal-dual socles that meet this defect bound is not excluded. A useful quick test for a one-simple physical kernel is that the target's radical socle may exceed the source's by **at most 16** after active matrix extraction.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-slash-saturated-graph-exact.json) binds the linked-graph rank data and checks the lattice substitution, radical anticommutators, and socle/top change in a four-generator exact control. The full-dimensional claims use the module and rank arguments above.

The [new weighted readout](physical-fk-full32-double-cap-null-lattice-20261129.md) has a different constant-rank quotient and balanced null socle and top. It fails the stronger test: for every candidate socle line, the quotient dimensions no longer match their Ward dual.
