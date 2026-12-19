# Non-Fredholm screen: a necessary divergence in the full inverse

30 November 2026.

The full operator-norm simple-pole assumption excludes a non-Fredholm shell kinetic. It is stronger than the ordinary 11D requirement. In fact the Fredholm conclusion needs no constant term in a Laurent expansion: if \(\|K(s)-K_0\|=O(|s|)\), norm convergence of \(sK(s)^{-1}\) to a finite-rank operator suffices. More quantitatively, a non-Fredholm candidate must retain at least an inverse-distance singularity in directions not removed by **any** finite-rank subtraction.

## 1. Full inverse on fixed Banach quotients

Let \(K(s):X\to Y\) act between fixed Banach spaces, with \(X\) the completed actual gauge quotient and \(Y\) the continuous dual of the opposite quotient under the proposed action. Assume two-sided bounded invertibility for small allowed \(s\ne0\), and write \(A_s=K(s)^{-1}\), \(\Delta_s=K(s)-K_0\). Norm regularity is an explicit hypothesis, not a consequence of the completion.

For \(K(s)=K_0+sK_1+O(s^2)\) and \(A_s=R/s+H_0+O(s)\) in operator norm, the two products give
\[
 K_0 R=R K_0=0,\qquad
 K_0H_0=I_Y-K_1R,\qquad H_0K_0=I_X-RK_1.
\]
Thus, for finite-rank \(R\), \(H_0\) is a two-sided parametrix modulo finite rank. The shell kinetic is Fredholm of index zero by continuity and nearby invertibility. There is no doubling implication for general \(K\). The closed [Hilbert shift case](physical-fk-full32-hilbert-shift-tower-gate-20261129.md) additionally needed the off-diagonal form and matching kernel and cokernel dimensions at both momentum signs.

### Stronger rejection criterion

If \(K_0\) is not Fredholm, then at every allowed \(s\ne0\),
\[
 \inf_{F\ {\rm finite\ rank}}\|A_s-F\|
 \ \ge\ \frac{1}{\|\Delta_s\|}.
\]
To prove it, suppose some finite-rank \(F:Y\to X\) violates the bound and take \(B=A_s-F\). The identities are
\[
 K_0B=(I_Y-\Delta_s B)-K(s)F,\qquad
 BK_0=(I_X-B\Delta_s)-FK(s).
\]
Both parenthesized maps are invertible by the Neumann series. Multiplying by their inverses on the corresponding sides constructs actual left and right parametrices for \(K_0\) modulo finite rank. Its kernel is contained in the range of the left error, and its image contains the kernel of the right error, a closed finite-codimension subspace. Thus it is Fredholm, a contradiction. The subtraction \(F\) may vary with \(s\).

In particular, if \(\|\Delta_s\|\le C|s|\) and \(R\) is finite rank, a non-Fredholm candidate has \(\|A_s-R/s\|\ge 1/(C|s|)\). A bounded remainder is not necessary for exclusion; \(\|A_s-R/s\|=o(1/|s|)\) already excludes it. This is an operator-norm test, not strong or weak convergence on a selection of probes.

The linear bound on the variation of the kinetic matters. For real (s>0), take (K(s)=sI_{mathbb C}oplussqrt{s}I_{ell^2}) and (K_0=0). Then (sA_s=I_{mathbb C}oplussqrt{s}I_{ell^2}) converges in norm to a rank-one projection, but (K_0) is not Fredholm. Here (|Delta_s|=sqrt{s}) for (0<s<1), so the example does not satisfy the linear bound.

If in addition (K(s)=K_0+sK_1+o(|s|)) in norm, the residue identifies the actual finite wave spaces. Norm convergence \(sA_s\to R\) gives \(K_0R=RK_0=0\). For \(x\in\ker K_0\), the identity \(A_sK(s)x=x\) gives \(RK_1x=x\). If \(\pi:Y\to\operatorname{coker}K_0\) is the bounded quotient projection, \(\pi K(s)A_s=\pi\) gives \(\pi K_1R=\pi\). These identities give \(\operatorname{im}R=\ker K_0\), \(\ker R=\operatorname{im}K_0\), and inversion of the induced normal crossing by \(R\). The argument does not identify directional supercharge cohomology or its parity.

## 2. What the 11D comparison actually requires

The authenticated component theory fixes the old curvature probes, gauge-compatible currents, and the ordinary paired \(128\mid128\) null crossing. An extension needs strict closure on admissible fields modulo actual gauge before imposing Euler, reproduction of the old paired source response, and an independent check for extra propagating Euler sectors. It does **not** specify that all elements of the continuous tower dual are physical sources or readouts. Thus no full operator-norm bound is currently a physical axiom. If a future contract quantifies over the whole continuous dual of fixed Banach spaces, the [all-probe test](physical-fk-full32-observable-source-contract-20261129.md) gives a stronger implication by uniform boundedness. It does not work for an arbitrary proper family, even a dense one.

For any proposed proper normed family, let \(V(s)\) insert its allowed sources and \(U(s)\) take its allowed readouts; these need not be onto or one-to-one. For the old readout and its formal source transpose this is the old compressed response. Extend to the charge-generated orbit if that family is part of the proposed contract. The relevant observable test is on a **common punctured complex neighborhood**: the compressed response must be defined there, or itself have a holomorphic continuation there, and for some \(C\)
\[
 \sup_{0<|s|<\epsilon}
 \left\| U(s)A_sV(s)-\frac{R_{\mathrm{old,obs}}}{s}\right\|_{\mathrm{source}\to\mathrm{readout}}
 \ \le C.
\]
The bound and holomorphy make the remainder removable, excluding extra poles in the specified observable channel, including extra order or residue at zero. A real-only estimate does not exclude nearby complex singularities. If the full inverse is unavailable at some complex point, the displayed test concerns the continuation of the **compression**, not an assertion that the full inverse exists there.

A sufficient way to obtain the bound is the [head-tail Schur test](physical-fk-full32-infinite-propagator-norm-gate-20261129.md): the two dressed legs must have regular limits with uniform \(O(s)\) errors, the dressed head inverse must have only the required old residue and bounded remainder, and the tail sandwich \(U_{\rm t}D^{-1}V_{\rm t}\) must be uniformly bounded in the proposed source-to-readout norm. No bound on uncompressed \(D^{-1}\) is needed. There is not yet an 11D candidate and source contract on which these estimates have been proved.

## 3. Why a pole screen cannot replace the completed Euler test

At any isolated simple crossing where the residue factors through the actual Euler kernel and cokernel, the observable residue factors as
\[
 \mathrm{sources}\xrightarrow{\ \pi V\ }\operatorname{coker}K_0
 \xrightarrow{\ \overline R\ }\ker K_0
 \xrightarrow{\ U|_{\ker K_0}\ }\mathrm{readouts}.
\]
If the first map is surjective and the last injective, the rank of the compressed residue equals the crossing multiplicity. Without those tests an extra mode may be invisible, even if the compressed estimate is perfect. For a non-Fredholm operator even this factorization is not automatic. Thus the actual completed Euler kernel and wave pairing must be checked independently, with the actual gauge image, not its closure substituted for it.

**Decision:** close the tested shift architecture. The non-Fredholm direction is excluded under the linear variation bound and full norm convergence to a finite-rank normalized residue, but not by the currently required old compressed pole. A candidate relying on the weaker contract must declare its probes, prove the compressed estimate, and rule out invisible Euler modes independently. No new tower is proposed by this screen.
