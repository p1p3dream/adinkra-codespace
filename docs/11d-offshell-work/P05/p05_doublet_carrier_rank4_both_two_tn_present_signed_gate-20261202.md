# TN-present (2,2) with middle rank two: signed response gate

Scope: fixed c=0, total and visible rank four, original graphs (2,2), common middle rank two, and a TN line. The kernel H of the middle projection has dimension two and projects onto one physical outer line. Each graph-zero probe slice has dimension at most one. The TN line supplies a nonzero pure outer direction, making both augmented ranks three, killing both TN middle deviations, and pinning both slices to the same raw outer line h by the exchanged TN maps.

Let w be the generator of the physical outer line. Its two middle-to-outer responses are a h and b h, with [a:b] projective. Thus w = (a h,b h)J for the inverse joined outer map J. A nonzero TN row requires the usual quadratic det([hN0;hN2])=0 for the two halves of the right kernel of [A B].

## If the middle offsets glue, the two responses must have a sign

Pure outer slices mean that all middle probes on each tensor factor through its rank-two original graph, with a fixed offset betaL or betaR. Let mu be the literal physical middle coframe change from the left graph to the right. If betaL = mu betaR, the two outer-channel graph-plus-middle rows on w on either side factor through the *same* matrix after transporting the right graph by mu inverse. The 4×4 merged stack has rank at most two.

At each of a=b and a=−b its two right rows, in reversed channel order, are the corresponding signed left rows. The checker verifies this identity over the Gaussian rationals. Therefore all sixteen three-minors are divisible by a²−b². If a²−b² is nonzero, the divided minors vanish. The divided minors and the TN quadratic, multiplied to grouped degree (5,2) in h and (a,b), give 380 coefficient rows. A 168-minor has determinant 505 modulo 1009, so this span is the full homogeneous monomial space over the Gaussian rationals. There is no off-sign solution, including either response axis. This implication does not assume the graph stacks on w are invertible.

## A structural condition forcing the offsets to glue

Suppose the two original graph stacks on w each have rank two, the middle-profile equations allow just one line in each physical outer slot, and h is not in a pair-copy plane D(z)=span((z,0),(0,z)) for a nonzero two-entry row z. These conditions define a nonempty open set in the raw TN/response parameter space, with an explicit good-prime witness in the receipt. They are hypotheses of the following reduction, not imposed on the exceptional branches.

Write w=w0+w2 as its two nonzero slot parts. On a transverse lift with middle input m, subtract w to kill its first slot. The physical outer part is now tau(m)w2 for a linear functional tau. Let gammaL,gammaR be the graph-to-outer offsets modulo h, and D0,D2 the two literal invisible correction maps. The corrected baseline outer maps and the correction maps exchange under reversing the partner's two outer channels, entry by entry. Pairing the outer equations on transverse rows gives, modulo h,

    -tau(m) w_R2 gammaR = m (betaL - mu betaR) D0,
     tau(m) w_L2 gammaL = m (betaL - mu betaR) D2.

If tau=0, the middle-channel reads of the two pure physical middle transverse directions give gammaL=gammaR=0. The two displayed equations then force the middle offsets to glue: a nonzero correction row has two independent outer outputs, not two rows in h.

If tau is nonzero, evaluating on ker tau similarly gives betaL−mu betaR = tau ⊗ z. On the middle channel of the transverse rows the outer probes are tau times the response of w2. Thus each gamma has rank at most one. Evaluating the paired equations also on w shows that on the left graph basis the two gammaL values are −zD0 and zD2 modulo h. For z nonzero the two corrections are independent before quotienting, and span exactly D(z). Their images can be dependent modulo h only if h belongs to D(z), excluded by hypothesis. Thus z=0. Both gamma offsets then vanish, using the two graph bases on w. If tau were nonzero, both middle-to-outer reads of w2 would belong to h, and so would both reads on the formal split plane spanned by w0,w2. That two-plane has the pure graph/middle profile and the same TN quadratic on h, contradicting the [cubic span test for a plane mapping into h⊕h](p05_doublet_carrier_rank4_both_two_middle_one_no-20261202.md). The test uses those projected data and does not require the dimension of the actual middle kernel.

Consequently on this open stratum the physical transverse directions are pure middle, the offsets glue, and b=±a. The signed lifts and any metric are not certified here. Graph-rank drops on w, larger allowed slot kernels, and pair-copy response lines remain separate.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_tn_present_signed_gate.py) · [Coefficient certificate and open-set control](p05_doublet_carrier_rank4_both_two_tn_present_signed_gate-20261202.json).
