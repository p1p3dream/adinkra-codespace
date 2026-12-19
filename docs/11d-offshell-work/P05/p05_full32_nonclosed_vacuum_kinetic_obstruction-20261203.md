# The approximate vacuum cannot be the sole kernel of a matched Fredholm kinetic

The [nonclosed radical module](p05_full32_nonclosed_radical_control-20261203.md) passes the closure-versus-image condition for every orthonormal pair, but fails the next test. **No bounded central Ward kinetic to the actual matched opposite dual has closed Fredholm range and kernel precisely the active span of the proposed vacuum \(b\).** This is a central obstruction at \(\delta=0\); no normal derivative, spectral isolation or bounded perfect Ward reference is assumed.

## 1. Use one closed, acyclic charge to choose coordinates

After active extraction the charge Hilbert space is the sum of the two \(r\)-slots. Let \(D=\operatorname{diag}(1/n)\) on the slot index, and write \(\gamma_i\) for left Clifford multiplication, \(\Gamma\) for Clifford word parity, and \(\Pi=\Gamma(-1)^{\deg_{\Lambda}}\) for the reduced grading on either slot. All slot dimensions are finite, so \(D\) tensored with the identity on one slot is compact. Fix a unit radical direction \(v\). At zero the map
\[
 (x,y)\ \longmapsto\ (x,0)+q_v(y,0)
\]
is a bounded isomorphism: its lower diagonal block is \(\gamma_v\), with inverse \(\gamma_v\). The new coordinates have parity \(\operatorname{diag}(\Pi,-\Pi)\), and
\[
 q_v=\begin{pmatrix}0&0\\ I&0\end{pmatrix},\qquad
 q_w=\begin{pmatrix}B_w&0\\T_w&-B_w\end{pmatrix},
 \quad
 T_w=\gamma_v\gamma_w,\qquad
 B_w=D\Gamma(\iota_w-\iota_v T_w)
 \quad(w\perp v).
\]
Indeed \(q_w(x,0)\) has lower original component \(\gamma_w x\), which fixes the new lower coefficient \(T_w x\); anticommutation with \(q_v\) fixes the second column. The \(B_w\) are odd and compact, whereas \(T_w\) are even, with \(T_w^2=-1\) for unit \(w\) and the distinct orthogonal \(T_w\) anticommuting. These are identities on the actual Hilbert space, not asymptotic finite trims.

The proposed vacuum \(b_n=d_n\,1_{\rm Cl}\otimes e_2\otimes1_\Lambda\) has even reduced parity and lies in the \(q_v\)-floor. A preimage is the sequence \(d_n\gamma_v(1_{\rm Cl})\otimes e_1\otimes1_\Lambda\), which is square summable. Thus in these coordinates \(b=(0,b_0)\) with \(b_0\) odd for \(\Pi\).

## 2. Keep the actual opposite Ward signs

Use the physical coordinate identification at the opposite point, in which fixed radical charges acquire \(+i\) and fixed active charges acquire \(-i\). The induced dual charges on the full target are \((P Q_-)^t\), with \(t\) the continuous linear transpose. The active matrices can be split by finite matrix units. Choose a rank-one active corner in the positive chirality part. To see the target corner and its grading explicitly, write the source active generators as \(a_j\otimes I\), the radicals as \(P_{\rm a}\otimes q_w\), and \(P=P_{\rm a}\otimes\Pi\). The active dual generators are \(-i(P_{\rm a}a_j)^t\otimes\Pi^t\). In the even active algebra the residual grading factors square away. The normalized active volume is sent to \(P_{\rm a}^t\otimes I\): the two length-16 reordering signs cancel and \((-i)^{16}=1\). Therefore the positive-chirality corner on the target is a rank-one active corner tensored with the whole reduced dual, its grading is \(\Pi^t\), and its reduced radical action is \(i(\Pi q_w)^t\). In particular a single cokernel simple dual to the transported \(b\) is even in this same reduction. This conclusion uses true opposite matching and the formal kinetic exchange, not just equality of ungraded mode counts.

In the source \(q_v\)-chart write \(\pi=\Pi^t\). The induced dual \(q_v\) is \(\left(\begin{smallmatrix}0&-i\pi\\0&0\end{smallmatrix}\right)\), and that for \(w\perp v\) is
\[
 \begin{pmatrix}i B_w^t\pi&-i T_w^t\pi\\0&i B_w^t\pi\end{pmatrix}.
\]
Choose the target \(q_v\)-chart by \((a,b)\mapsto(-i\pi b,a)\). The target \(q_v\) becomes the same lower shift, and the target \(B'_w=iB_w^t\pi\) is compact while \(T'_w=T_w^t\). The top target coordinate is graded by \(-\pi\), and \(T'_w\) preserves it. Transport has not been replaced by an independently selected dual kinetic.

## 3. Essential Clifford multiplicity contradicts the Fredholm defects

Let the reduced central kinetic in these charts be \(K\). Ward for \(q_v\) gives
\[
 K=\begin{pmatrix}A&0\\C&A\end{pmatrix}.
\]
The \(w\)-Ward lower-left block gives
\[
 A T_w-T'_w A=-B'_w C-C B_w,
\]
so \(A\) intertwines all \(T_w,T'_w\) modulo compact operators. This uses arbitrary bounded \(C\), allowing arbitrary nonlocal slot mixing. Fredholmness of \(K\) implies Fredholmness of \(A\): the image of a parametrix of \(K\) modulo compact operators must also commute with the lower shift between the two charts. Its repeated diagonal entry is then a two-sided parametrix for \(A\). Since \(A\) is even, the same holds separately on its two grading sectors.

For each sector take any fourteen mutually orthogonal \(w\) in \(v^\perp\). Their \(T_w\) and \(T'_w\) generate the same complex split Clifford algebra \(\operatorname{Mat}_{128}(\mathbb C)\) on the respective upper coordinates. The identification follows, for example, by making seven hyperbolic pairs and using the exterior insertion/contraction matrix units. Intertwining the generators modulo compacts implies the same for every matrix unit. Off-diagonal matrix entries of \(A\) in the active matrix-unit decomposition are then compact, and every diagonal entry agrees with a single Fredholm multiplicity map modulo compacts after identification by the matrix units. Consequently the Fredholm index of \(A\) is a multiple of 128 **on each parity separately**.

But \(\ker A\) is exactly the odd line \(b_0\): its injection \(y\mapsto(0,y)\) identifies it with the kernel of \(K\), which is assumed to be the lone even reduced vacuum in the floor. The upper-coordinate map gives a surjection \(\operatorname{coker}K\to\operatorname{coker}A\). If \(A\) were surjective, a nonzero \(x\in\ker A\) would admit \(y\) solving \(Ay=-Cx\), giving a second independent kernel direction of \(K\). Thus the surjection is onto a one-dimensional cokernel, even by actual opposite matching. The parity-separated indices of \(A\) are therefore
\[
 \operatorname{ind}(A_{\rm even})=-1,\qquad
 \operatorname{ind}(A_{\rm odd})=+1.
\]
This violates the essential Clifford multiplicity on both sectors. It rules out the proposed matched central kinetic before any simple-crossing test.

The obstruction depends on the compact \(D\)-weighted perturbation of the repeated Clifford \(r\)-block and on matching the reduced parity of the unique opposite cokernel. It is not a theorem for all Hilbert modules with nonclosed two-radical images, all embeddings of an active simple, or a compressed observable-only source pairing. The existing charge-module receipt is used as input; no charge-control replay, solver run, or job change is needed.
