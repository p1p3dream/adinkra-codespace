# Infinite auxiliary towers: full propagator norm versus the observable pole

29 November 2026.

A non-Fredholm kinetic at the shell is incompatible with a **full operator-norm** simple-pole inverse of finite-rank residue. This does not follow from observing the ordinary simple pole only through old-field sources and readouts. It is also not an even-multiplet theorem for general infinite kinetics. This note separates the two tests before another tower is considered.

## Two-sided operator-norm expansion forces a Fredholm shell kinetic

Use fixed Hausdorff completed gauge quotients on the two normal charts. Assume a bounded kinetic \(K(s):X\to Y\), with \(Y\) the continuous dual of the opposite completed quotient, and choose a uniformizer \(s\) for the shell. Suppose
\[
 K(s)=K_0+sK_1+O(s^2),\qquad
 K(s)^{-1}=\frac{R}{s}+H_0+O(s)
\]
in operator norm, with the inverse two-sided for all sufficiently small allowed nonzero \(s\), and \(R:Y\to X\) finite rank. Multiplying in both orders gives exact coefficient identities:
\[
 K_0R=0,\quad RK_0=0,\qquad
 K_0H_0=I_Y-K_1R,\quad H_0K_0=I_X-RK_1.
\]
The two defects are finite rank. Thus \(K_0\) is Fredholm, with index zero by norm continuity and nonshell invertibility. More explicitly,
\[
 \operatorname{im} R=\ker K_0,\qquad \ker R=\operatorname{im}K_0.
\]
For the first equality use \(x=RK_1x\) on \(\ker K_0\); for the second use \(y=K_0H_0y\) when \(Ry=0\). In particular the range of \(K_0\) is closed. The induced residue \(\overline R:\operatorname{coker}K_0\to\ker K_0\) is inverse to the normal crossing
\[
 \ker K_0\ \xrightarrow{\ K_1\ }\ Y/\operatorname{im}K_0.
\]
This proves finite multiplicity and a nondegenerate simple crossing under this strong propagator assumption. It gives no parity restriction on that finite multiplicity. The earlier [shift index obstruction](physical-fk-full32-hilbert-shift-tower-gate-20261129.md) required the additional off-diagonal form and the opposite-sign matching hypothesis. Nor does a Fredholm \(K_0\) imply closed images or finite cohomology for the separate directional supercharge complexes.

## Old-source compression is strictly weaker

Let \(U(s)\) be a regular gauge-invariant readout and \(V(s)\) a regular gauge-compatible source, not inverse maps on the whole field space. The observable response is \(U(s)K(s)^{-1}V(s)\), not the full inverse. A pole with the old rank and residue only for this compressed response gives no bound on an auxiliary inverse that those sources fail to excite.

A concrete linear analytic counterexample to that implication, without a supersymmetry claim, is
\[
 K(s)=sI_E\oplus(D+s^2I_{\ell^2}),\qquad D e_n=n^{-1}e_n ,
\]
for a finite physical slot \(E\). For real \(s\ne0\) both blocks are invertible; on \(E\) the compressed response is exactly \(I_E/s\). At \(s=0\) the auxiliary block is injective with dense nonclosed range: the vector with entries \(1/n\) is square summable and is a limit of finite-support range vectors, but its preimage would be the nonsummable constant sequence. Thus \(K_0\) is not Fredholm despite the simple old-slot pole and no actual zero vector in the auxiliary block. For real \(s\ne0\) the tail inverse has norm \(1/s^2\), and the full operator has no assumed finite-rank Laurent expansion. This is only a counterexample to the implication from compression to a full inverse bound. It is not a physical tower or an example of a real nonnull supersymmetric representation.

## What must be checked for physical equivalence

The stated physical target requires closure on admissible completed fields modulo **actual gauge** before the equations, the correct old null Euler solutions and crossing residue, and no additional propagating modes. It does not by itself grant a uniform gap for all completed auxiliary variables or a full operator-norm inverse bound. Conversely, getting the right old compressed pole is not sufficient: it could miss actual auxiliary solutions, or poles in other gauge-invariant observables. The completed Euler kernel and gauge image must still be tested directly. Taking a closure of a gauge image is an additional choice, not an estimate for the actual quotient.

A sufficient local **observable** test can be written with a head-tail splitting, without assuming full norm control of the auxiliary inverse. Write
\[
 K=\begin{pmatrix}A&B\\ C&D\end{pmatrix},\qquad S=A-BD^{-1}C ,
\]
where the tail block is invertible for \(s\ne0\). Split each prescribed observable readout \(U=(U_{\rm h},U_{\rm t})\) and source \(V=(V_{\rm h},V_{\rm t})^{\mathsf T}\) accordingly. Exact block elimination gives
\[
 UK^{-1}V
 = (U_{\rm h}-U_{\rm t}D^{-1}C)\,
       S^{-1}\,(V_{\rm h}-BD^{-1}V_{\rm t})
   + U_{\rm t}D^{-1}V_{\rm t}.
\]
Do not assume that an inverse used in this expression is an admissible gauge transformation or a regular off-shell field redefinition.

For a specified normed family of regular gauge-invariant sources and readouts, sufficient estimates are:

1. The two dressed head legs extend with bounded limits and operator-norm errors \(O(s)\), uniformly on the appropriate unit balls.
2. \(S^{-1}=R_{\rm old}/s+O(1)\) on the relevant head sector, with the expected old crossing residue, and no additional finite head pole in the tested family.
3. The tail sandwich \(U_{\rm t}D^{-1}V_{\rm t}\) is bounded uniformly as \(s\to0\) in the prescribed family. This is a sandwiched estimate, not \(\|D^{-1}\|=O(1)\).

Then the response, after subtracting the dressed old residue divided by \(s\), is bounded. If the response is holomorphic on a punctured complex neighborhood and the bound holds there, the remainder is removable; a bound only along real \(s\) controls real growth but does not by itself exclude nearby complex singularities. As a sample estimate, for the diagonal toy, two tail legs factoring through \(D^{1/2}\) are uniformly bounded in sandwich norm because \(D^{1/2}(D+s^2 I)^{-1}D^{1/2}\) has norm at most one for real \(s\). Unweighted arbitrary tail legs do not satisfy this estimate.

No new tower is asserted by this gate. A non-Fredholm mechanism remains open only if it drops the strong full-inverse requirement; it must then specify the complete class of physically allowed observables, prove the corresponding norm estimates, and rule out extra actual Euler solutions independently. None of these conditions is settled merely by infinite multiplicity or by the finite [strict quotient theorem](physical-fk-full32-flat-gauge-even-simple-gate-20261129.md).
