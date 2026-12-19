# All degree-diagonal exterior reweightings fail the one-physical-simple test

29 November 2026.

The failure of the [weighted two-end readout](physical-fk-full32-double-cap-null-lattice-20261129.md) is not specific to its choice of two boundary weights. No gauge quotient with the null structure defined below can admit an invariant kinetic with exactly one active Clifford simple in its kernel. The proof covers every exterior-degree reweighting in the class and arbitrary direct sums, without testing them one at a time. It does not exclude a quotient that mixes or splits exterior degree spaces, or a genuinely different null gauge action.

## Defined class and sign comparison

Work near the two opposite nonzero null momenta with the same local normal equation \(q=p^2\). In the exterior construction, the charge bundle has a rank-16 nondegenerate active part and a rank-16 radical lift \(N\) with charge form \(q b\), \(b\) invertible. Remove the active complex matrix algebra \(\operatorname{Mat}_{256}\). On one weighted radical copy take the lattice
\[
 \bigoplus_{j=0}^{16}q^{w_j}\Lambda^j N^\vee .
\]
Each weight is constant on the **whole** degree space of its copy, not an eigenvalue of a projector onto a subspace. Assume this is the actual \(Q\)-stable quotient lattice of the gauge presentation, split locally as a module, so the null fibre is the lattice fibre rather than its lower-rank pointwise image. Allow any direct sum of such copies, with different weights and multiplicities, provided the multiset of orientations is the same at the two momentum signs. This includes the regular, one-step and previous two-end lattices, and direct sums of them. It is not an assumption about all possible polynomial readouts.

On a degree-\(j\) component contraction carries the relative power \(q^{w_j-w_{j-1}}\); the reverse wedge carries \(q^{1+w_{j-1}-w_j}\). Preservation requires \(w_j-w_{j-1}=0\) or \(1\). Thus each of the 16 degree boundaries has one surviving orientation at null, consisting either of all contractions going down or all wedges by \(b(n,-)\) going up. The signs of \(b\) at opposite momenta do not change the orientation.

## No rank-one map into an interior degree

Let \(H\) be the kernel of a hypothetical rank-at-most-one generator map into an interior degree \(1\le j\le15\). Enlarge the rank-zero case to any hyperplane if needed. After absorbing nonzero signs, the map has the form
\[
 n\longmapsto \iota_n\omega_{j+1}+b(n,-)\wedge\eta_{j-1},
\]
where either term can be absent. For \(n\in H\) with \(b(n,n)\ne0\), contract the identity with \(n\). It gives
\[
 b(n,n)\eta=b(n,-)\wedge\iota_n\eta.
\]
There are 15 independent nonisotropic vectors in \(H\): dimension 15 is larger than the maximal totally isotropic dimension eight, and the nonisotropic vectors then span it. Hence \(\eta\) is divisible in the exterior algebra by each of 15 independent covectors, and therefore by their product. Its degree is at most 14, so \(\eta=0\). Now \(\iota_n\omega=0\) for all \(n\in H\) implies \(\omega\) belongs to the exterior algebra of the one-dimensional annihilator of \(H\). Its degree is at least two, so \(\omega=0\). This also proves the stronger zero-map statement that the two contributing source components vanish separately. The argument works over the complex null fibre and does not assume positivity of \(b\).

It follows that the joint kernel of the radical generators, the socle, is exactly the sum of the degree spaces with no outgoing arrow. The joint image \(JM\) is the sum of degree spaces with at least one incoming arrow. To see the latter equality even when the source has two outgoing arrows, choose an orthogonal coordinate vector \(n\) and a basis form. If the form contains \(b(n,-)\), the wedge vanishes while contraction produces the lower target; if it does not, contraction vanishes while the wedge produces the higher target. This spans each target independently. The top \(M/JM\) is therefore exactly the sum of degree spaces with no incoming arrow. Every socle degree has an incoming arrow, including any endpoint socle, so every socle line is buried in \(JM\).

## A line can replace zero or sixteen socle directions, never one

For any socle line \(\ell=\langle\lambda\rangle\) in a direct sum \(M\), consider
\[
 R(\ell)=\{x:Jx\subset\ell\}/\operatorname{Soc}(M).
\]
The class of \(x\) is identified by the functional \(\alpha\in N^\vee\) in \(u_n x=\alpha(n)\lambda\). If \(\lambda\) has any nonzero interior component in any copy, the rank-one obstruction forces \(\alpha=0\). If \(\lambda\) is supported only at endpoint socles, all interior outputs of \(x\) are identically zero. The same lemma forces the source contribution to **each** such output to vanish separately. In particular, a source immediately adjacent to an endpoint is blocked if it also has an arrow into the interior.

This leaves only endpoint socles with an unblocked neighbor. From degree one to degree zero, contraction identifies the neighbor space with the space of all linear functionals on the generators. From degree 15 to weighted degree 16, wedge with \(b(n,-)\) gives the same functional space after choosing a top volume. If all nonzero endpoint components of \(\lambda\) have such neighbors, independently choose the input in each copy to give the same functional \(\alpha\) times its component of \(\lambda\). Every \(\alpha\) occurs. If any nonzero component is blocked, only zero occurs. Hence for **every** line, including mixed lines across arbitrary copies,
\[
 \dim R(\ell)\in\{0,16\}.
\]

## Odd mismatch after quotienting

Let \(s,t\) denote the socle and top dimensions before removing the line. For every orientation, \(s-t\) is even. All interior exterior degree dimensions \(\binom{16}{j}\), \(1\le j\le15\), are even, while the two endpoints each contribute \(+1\) if a sink or \(-1\) if a source. The same parity holds for any direct sum. The opposite momentum has the same \(s\) and \(t\) for the stated class.

After quotienting by any socle line, the top is still \(t\), while the socle is \(s-1+\dim R(\ell)\). The resulting difference is odd at either sign. More precisely the socle has the **opposite parity** from \(t\); this also obstructs matching to the top of a different line quotient at the opposite sign. The formal Ward dual exchanges socle and top, so no two such line quotients can be Ward-dual. A null kinetic with kernel one active Clifford simple would produce precisely such paired line quotients and is therefore impossible in the stated class. The calculation is done before imposing the finer parity and little-group restrictions on a physical line, so it excludes all lines satisfying those conditions too.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-diagonal-radical-lattice-obstruction-exact.json) covers the even binomial identity and small exact controls with interior, blocked, free, two-end and cross-copy lines. The proof, not an orientation census, excludes all \(2^{16}=65{,}536\) degree-diagonal orientations and their allowed direct sums. A next construction must change the degree-diagonal assumption, the action on the radical copies, or the form of the gauge quotient.

The [normal-factorization follow-up](physical-fk-full32-unburied-null-line-torsion-gate-20261129.md) drops all exterior-degree assumptions for the unburied-line gate. Any locally free \(Q\)-stable quotient still has a buried socle; an unburied physical line with the correct spectrum requires exactly one reduced-shell torsion simple.
