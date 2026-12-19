# Regular stabilizer after an explicit normal-coordinate transport

**Result.** The literal identification of the physical and reduced normal symbols fails. The uniform unit base change \(t_{\rm phys}=-2\delta_{\rm red}\) restores the regular stabilizer on all nine directions. No single charge bracket is rescaled.

The physical slash has upper block \(2I\) at \(k\) and lower block \(I\) at the archived \(\ell\), the word-6 direction with its factor of one half. For the sealed null matrix \(T\) in the upper block, the opposite block required at \(p=k+t\ell\) is \((t/2)hT^{\mathsf T}h\). This is checked against the literal 32-dimensional slash to every order. The active right-Clifford block of the archived differential has form \(-2h\). Its radical wedge/normal block has form \(-2\delta h\), checked from the signed opposite-word contraction. Jacobi with the right Clifford relations therefore requires the opposite lambda block \(-\delta hT^{\mathsf T}h\), not \((\delta/2)hT^{\mathsf T}h\).

This difference is visible on an actual degree-zero cochain. With the same-symbol physical block, the corrected rotation for word \((1,7)\) has coefficient \(-3\) on \(\delta\lambda_{\rm rad,0}\) in active mask 128 of \(N'd-dN'\) applied to the Fock/exterior vacuum. Degree-one lambda coefficients are literal, with no Cartan relation that can remove it.

After the base change \(t=-2\delta\), write \(U=-hT^{\mathsf T}h\) without the factor \(\delta\). The corrected operator on the pinned cochains is
\[
 N'(\delta)= (T\lambda_a)\partial_{\lambda_r}
      +\delta(U\lambda_r)\partial_{\lambda_a}
      -\tfrac12T_{\mu i}h^{ik}D_kD_{r,\mu}(\delta).
\]
In the full theta expression this is obtained by removing the left-active terms. Each right-active times radical term commutes with every left-active charge. For the right-Clifford action the commutator on \(D_a\) is \(-T D_r\); on \(D_r\) it is \(-\delta U D_a\). They cancel the two lambda transports, respectively. This verifies \([N',d]=0\) coefficientwise with the fixed archived differential. At \(\delta=0\) it is exactly the sealed corrected null operator. The literal same-symbol witness is kept in the receipt.

This is operator covariance on the transported pinned family only. It does not by itself give a map of the relative presentations or a global Lorentz lift.

[Receipt](p05_full32_cartan_regular_lorentz_operator_gate-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_regular_lorentz_operator_gate.py).
