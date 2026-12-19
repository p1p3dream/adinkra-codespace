# An unburied physical null line requires exactly one simple of mass-shell torsion

29 November 2026.

There is a new structural obstruction that does **not** assume exterior-degree weights. A \(Q\)-stable gauge quotient that is locally free through a nonzero null point cannot contain an unburied radical socle line. At the generic null divisor, an unburied physical line and exactly \(128\mid128\) null Euler modes would require precisely \(128\mid128\) of actual gauge-rank drop, carried by one active simple of quotient torsion annihilated by \(q=p^2\), not a higher power. This is necessary, not a construction of that torsion or a no-go for all off-shell formulations.

Independently, compact null little-group symmetry forces the replacement dimension of **any invariant buried physical line** to be zero or 16, even for mixed-degree readouts. Thus a locally free gauge quotient with matching socle and top dimensions at both signs cannot evade the previous pairing test by mixing degrees alone.

## The radical really is the irreducible \(\operatorname{Spin}(9)\) spinor

At \(p=e_0+e_1\) the radical \(N=\ker\kappa_p=\ker\slashed p\) has rank 16, and the compact null little group rotates the nine transverse axes. The rotations \(\Gamma_i\Gamma_j/2\), \(2\le i<j\le10\), preserve \(N\): the individual transverse gamma matrices anticommute with \(\slashed p\). The transverse gamma matrices on \(N\) obey the nine-dimensional Euclidean Clifford relations. The eight generators \(\Gamma_i\Gamma_{10}\) for \(i=2,\ldots,9\) generate the even action. Their 256 ordered products span the full complex \(16\times16\) matrix algebra. This last assertion is verified directly from the authenticated gamma chart, with exact Frobenius Gram \(16I_{256}\). Thus \(N\) is the irreducible complexification of the real 16-dimensional little-group spinor.

Choose the other light-cone half as the \(\operatorname{Spin}(9)\)-stable active charge complement. Its complex Clifford algebra is \(\operatorname{Mat}_{256}\). The volume \(\Gamma_*^{\rm act}\) in that algebra is invariant under the compact action: the action on the active charge form preserves orientation, since the compact group is connected. It anticommutes with active odd charges and commutes with radical charges. Thus the radical operators \(u_n=\Gamma_*^{\rm act}Q_n\) commute with the full active matrix algebra and transform equivariantly in \(n\). The orthogonal action on the active charge form lifts to the active spin group because \(\operatorname{Spin}(9)\) is simply connected. Factoring out that active simple therefore leaves a well-defined compact action on the multiplicity space, with the same equivariant \(u_n\).

For a little-group-invariant physical line \(\ell\) in the radical socle, \(J\ell=0\), where \(J\) is the radical augmentation ideal. The map
\[
 R(\ell)=\{x:Jx\subseteq\ell\}/\operatorname{Soc}(X)
 \longrightarrow \operatorname{Hom}(N,\ell),\qquad
 [x]\longmapsto(n\mapsto u_n x)
\]
is injective and little-group equivariant. The target is irreducible: \(N\) is the spinor, and the character on the invariant line is trivial for the compact connected semisimple group. It follows that \(\dim R(\ell)\in\{0,16\}\), without any exterior-degree hypothesis.

If the line is buried in \(JX\), its quotient top is unchanged and its quotient socle has dimension \(\dim\operatorname{Soc}(X)-1+\dim R(\ell)\). If the original socle and top dimensions match across momentum signs, the paired-quotient test would require \(\dim R=1\), impossible. More generally, when the original dimensions \(s,t\) are the same at both signs, a buried line requires \(s-t=1\) or \(-15\); these are necessary dimension tests only. The corresponding compact types must still match after subtracting the trivial line and adding either zero or the radical spinor to the socle.

## Normal Clifford factorization rules out the unburied line on a locally free quotient

Let \(M\) be the actual polynomial field quotient by gauge, carrying the descended supercharges. Suppose it is locally free on a neighborhood of a nonzero null point. Choose a regular local lift of a radical charge \(n\) whose normal quadratic form is a unit: \(\kappa_p(n,n)=q\,b(n,n)\) with \(b(n,n)\ne0\) at the point. Such a choice is available by the [orthogonal charge split](physical-fk-full32-saturated-slash-graph-20261129.md). For example at the reference point one can use a constant \(n\in N\) along \(p=(1+s,1,0,\ldots,0)\): the radical charge form on this path is \(sI_{16}\) and \(q=-2s-s^2\).

The descended degree-odd operator obeys \(Q_n^2=q b(n,n)I\) over the local ring. Choose a transverse normal parameter and differentiate in a free module basis. On the null fibre this gives
\[
 A^2=0,\qquad AB+BA=b_0 I,
\]
where \(A=Q_n(0)\), \(B=\partial_qQ_n(0)\), and \(b_0\ne0\). Thus \(\ker A=\operatorname{im}A\): if \(Ax=0\), then \(x=A(Bx/b_0)\). This calculation also works at the generic null divisor by regarding the regular operator as a matrix factorization of a uniformizer. Multiplying by the invertible active chirality element and taking the active matrix multiplicity leaves the same exact kernel-image statement for \(u_n\). The full radical socle lies in that single image, hence in \(JM\) at the fibre. No radical socle line can be unburied.

This is an obstruction for any locally free \(Q\)-stable actual gauge quotient in the argument, not just reweighted exterior lattices. In particular it applies to a constant-rank polynomial gauge image that splits locally from finite free raw fields. A different kinetic cannot create an unburied line on that fixed quotient.

## What an unburied physical line would force on a nonflat quotient

Now localize at the generic nonzero null divisor, a discrete valuation ring with uniformizer \(q\), and allow the actual gauge quotient to have torsion. Write its torsion submodule as \(T\) and its free quotient as \(F=M/T\). These are \(Q\)-stable; the short exact sequence splits as a sequence of modules over the discrete valuation ring, not necessarily as supercharge modules. In particular \(T/qT\) injects into \(M/qM\). If \(T=0\), the preceding free argument excludes an unburied line. This already forces nonzero torsion for the proposed mechanism.

A regular quadratic action annihilating the actual gauge induces a map from the quotient at \(p\) to \(\operatorname{Hom}(M_-,R)\), where the target uses the opposite momentum and the stipulated formal dual. The target is torsion free, so the action kills \(T\) identically. After specialization \(T/qT\) therefore sits inside the null Euler kernel modulo the **actual specialized gauge image**. The normalized active charge form at null is nondegenerate and its odd charges pair the two parities. Any nonzero \(Q\)-stable \(T/qT\) consequently has at least one active simple, of dimension \(128\mid128\). If the desired total null Euler quotient is exactly \(128\mid128\), then \(T/qT\) is precisely that one active simple, all the null Euler modes come from torsion, and the induced kinetic on the free part is nondegenerate at the generic null fibre. For an unburied line the torsion simple must also be unburied in the actual full fibre, a separate condition on the extension.

There can be no thickened-shell torsion in this minimal situation. The radical action on \(T/qT\) vanishes: after active matrix extraction each radical generator is a square-zero scalar on a one-dimensional multiplicity space. For the normal-unit charge \(n\) above this implies \(Q_nT\subseteq qT\). Applying \(Q_n\) a second time and using \(Q_n^2=q b(n,n)\) gives \(qT\subseteq q^2T\), so \(qT=0\) by Nakayama. Thus the needed torsion lives on the reduced shell.

Finally, the gauge-rank drop in each parity is exactly the dimension of \(T/qT\) in that parity. The generic quotient has the rank of \(F\); the quotient after specializing the same gauge columns has dimension \(\dim F/qF+\dim T/qT\), by right exactness. Finite free raw field rank does not change, so the gauge image must lose exactly **128 even and 128 odd** directions at the generic null divisor. This accounts for the entire allowed null Euler dimension. A proposed gauge with no rank drop cannot give the unburied line; a larger drop produces too many Euler modes before any coefficient solve.

The next architectures are sharply separated: either construct a genuinely nonflat gauge with exactly one reduced-shell torsion simple, check that it is unburied and carries the literal old physical types, and pair the free quotient; or keep a flat gauge and look for a buried line with the necessary unequal socle/top dimensions and matching compact types. Neither route can be closed by adjoining an on-shell spectator or declaring an extra gauge only on the null fibre.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-null-unburied-gate-exact.json) binds the literal compact spinor calculation and small exact controls for normal matrix factorization and torsion rank drop. The no-unburied result and the reduced-shell necessity are the general algebraic arguments above.

The [harmonic syzygy gauge test](physical-fk-full32-harmonic-syzygy-gauge-gate-20261129.md) records the conditional obstruction to reading torsion through the regular old quotient, then tests a genuine flat polynomial gauge family for the buried route. Its compact characters preclude the required pairing even when untwisted Ward-dual copies are allowed.
