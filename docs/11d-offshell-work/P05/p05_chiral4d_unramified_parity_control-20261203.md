# The ordinary 4D chiral multiplet passes the unramified parity control

The archived free 4D \(N=1\) chiral **and antichiral** multiplet has four unit factors and four simple factors on the gauge-free unramified null trait. There are two simple factors in each field parity, so the physical wave is \(2\mid2\). The active simple has total dimension two, and the opposite-lattice determinant modulus is four. The actual determinant order four is allowed. This is a lower-dimensional positive control, not an extension of the ordinary 11D model.

## Literal Smith factors with the auxiliary kept

Use the precise polynomial conventions of the [archived chiral and antichiral model](../../physical-fk-full32-falsification-addendum-chiral4d-20261130.md). Take \(p=\operatorname{diag}(1,\delta)\) and opposite momentum \(-p\), with \(\det p=\delta\); no ramified parameter or Euler elimination is used. The component order in either sector is \(1,\theta^1,\theta^2,\theta^1\theta^2\). The two degree-two slots are the ordinary auxiliary and its conjugate. In this chart the archived lower cross block is
\[
 B(p)=\operatorname{diag}(-\delta,-\delta,-1,1),
 \qquad B_{\rm upper}(p)=P_4 B(-p)^T=B(p)
\]
with \(P_4=\operatorname{diag}(1,-1,-1,1)\). The same-sector blocks are zero. Permuting the two cross column blocks makes the unit/simple factors explicit. Per parity the orders are \((0,0,1,1)\); the exact normal crossing in the two kernel directions of each parity is \(\left(\begin{smallmatrix}0&-1\\-1&0\end{smallmatrix}\right)\). The determinant order is 4, with the auxiliaries contributing units. No gauge quotient is taken because the model has no gauge.

## Actual opposite spin and reality in this chart

In the complex spin group \(SL_2\times SL_2\), take \(D=\operatorname{diag}(i,-i)\) in both spin factors. It sends the momentum bispinor to \(D pD^T=-p\). In the archived contraction/creation convention the raw field transform on each exterior sector is \(\Lambda^\bullet D^{-1}\), with matrix \(U_4=\operatorname{diag}(1,-i,i,1)\). For \(U=U_4\oplus U_4\) and charge labels in the archived order the checker verifies
\[
 UQ_j(p)U^{-1}=(i,-i,i,-i)_jQ_j(-p),\qquad
 U^2=P_4\oplus P_4,\qquad U^T K(-p)U=K(p).
\]
Thus the signed opposite transport is an actual spin action preserving each chiral sector, not a freely prescribed exchange matrix. The strict charge brackets and opposite Ward identities are evaluated on the same trait. On this real Hermitian momentum slice coefficient conjugation followed by exchange of the two field sectors maps \(Q_a\) to \(\bar Q_{\dot a}\), preserves \(K\), and conjugates \(U\) to its inverse. This explicitly checks the real form used in the control. Both radical charges annihilate the actual null kernel.

## The modulus, and why counting only half gives a false test

With active Clifford algebra \(\operatorname{Mat}_2\), relative charge-stable indices at each sign are multiples of two. An actual opposite identification makes the paired determinant shift a multiple of four. A perfect **complex trait** reference can be made in this very representation by enlarging the two radical-empty *chiral* coordinates by \(\delta^{-1}\) at both signs, keeping the antichiral coordinates unchanged. In the chiral block the radical contraction sends occupied to empty and the reverse insertion carries \(\delta\); hence the enlarged lattice is stable. The opposite spin operator is diagonal in the same frame and identifies the enlargements. Each cross kinetic block loses its two \(\delta\) factors, so the reference is perfect. The ordinary lattice is smaller by index \(-2\) at each sign relative to this reference, giving a determinant shift \(4\). This reference is a complex trait comparison; it is not asserted to be an independent real conjugate scalar lattice. The ordinary positive control itself has the checked real conjugacy.

If only the chiral field sector is retained, it is not the real model: conjugation maps it to the antichiral sector, and the archived pairing restricted to chiral rows and chiral columns is zero. Counting just \(B:C_+\to\bar C_-^\vee\) yields determinant order two for a cross map, but its two endpoint lattices belong to different summands. The actual opposite boost preserves chirality; it does not identify those unequal endpoints to force a paired index. The other cross block is required by formal symmetry. Thus applying the modulus-four self-paired test to a single cross block uses hypotheses it does not satisfy. The separate directional comparison also distinguishes the two chiral halves: for the rank-two radical the two projective directional points are separate, with one half supported at each.

The control uses the archived normalization and its explicitly stated conventions. No additional source coupling or alternate chiral auxiliary convention is assumed.

Replay with SymPy:

    out=$(mktemp)
    python3 scripts/offshell11/p05_chiral4d_unramified_parity_control.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_chiral4d_unramified_parity_control-20261203.json

Receipt SHA-256: cdbc529585b8f14b85212a7db1e071f557a386e203a4d4d7e1581a1d94819649.
