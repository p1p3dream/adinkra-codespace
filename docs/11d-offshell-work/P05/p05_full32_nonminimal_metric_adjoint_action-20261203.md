# Literal adjoint formula and bounded sparse-action preflight

**Status.** The source adjoint has an exact factored formula on the actual quotient. Direct sparse expansion of the angular Casimir already crosses two million live accumulator entries on its third action on a single eight-monomial adjoint evaluation seed. No first projected \(G r\), Krylov relation, rank result, or dual has been obtained.

## Full residual as one source, without a diagonal pseudoinverse

Let \(r\) be the [full residual after diagonal subtraction](p05_full32_nonminimal_metric_diagonal_residual-20261203.md), not just its nonzero recorded coefficient. For \(D=Tq_0\) on the \(B_8\) domain and \(P\) the exact compact/allowed projector, use \(G=DPD^*\) on the full 42-dimensional closed top. The diagonal operator \(J\) is not needed in this membership test. Given \(Jr=0\), every preimage of \(r\) automatically lies in \(\ker(JD)\); this retains combinations with nonzero individual diagonals. With the compact positive pairing, a finished first exact Krylov relation \(m(G)r=0\) would give \(PD^*u\) when \(m(0)\ne0\), or a nonzero obstruction in \(\ker G\) with nonzero pairing against \(r\) when \(m\) has a zero root. A negative for this \(B_8\) domain alone would not exclude the shared \(A_6\) domain.

In the archived Majorana basis the active quadratic form of \(C(\Gamma_0-\Gamma_1)/2\) is the identity. Use the Fischer Hermitian metric (lambda monomials have norm squared \(\alpha!\), theta exterior words are orthonormal, and the spectator has its spinor Hermitian metric). The active quadric is \(q=\sum_{i=16}^{31}\lambda_i^2\). For a polynomial lift \(\widetilde r\) of the entire top, let \(\Delta=\sum_{i=16}^{31}\partial_{\lambda_i}^2\). Then its literal harmonic representative in degree four is
\[
 H_4\widetilde r=\widetilde r-\frac{q\Delta\widetilde r}{40}
                    +\frac{q^2\Delta^2\widetilde r}{2880}.
\]
This follows by applying \(\Delta\) and using the degree-two and degree-zero identities with constants 40 and 72. The complement is exactly the image of multiplication by \(q\) in this active extreme slot. There are no other generators in that slot of the eleven-quadratic ideal. Inclusion of the harmonic top into the full ambient cochain is \(T^*\) for these metrics. Since \(q_0\) preserves the ideal, its upstairs Fischer adjoint preserves the orthogonal complement. Hence the exact incoming source for the Casimir projection is
\[
 D^* r=\left(\sum_{i=16}^{31}\theta_i\partial_{\lambda_i}\right)H_4\widetilde r,
 \qquad
 G r=Tq_0 P\left(\sum_{i=16}^{31}\theta_i\partial_{\lambda_i}\right)H_4\widetilde r .
\]
The compact invariance of the whole \(r\) makes the relative Casimir \(C_{11}-C_9\) sufficient here. No restriction by individual projected diagonals is involved. The expression above specifies the first literal multiplication, not its evaluation.

## Exact preflight for that angular action

The checker uses the actual archived signed-permutation Clifford matrices. The compact generators are \(\Gamma^E_a\Gamma^E_b/2\), with \(\Gamma^E_0=i\Gamma_0\). The Hermitian convention is verified from \(\Gamma_0^T=-\Gamma_0\), \(\Gamma_j^T=\Gamma_j\) for spatial indices. Since the input is boost zero, the \(01\) term vanishes; only the eighteen \(0j,1j\) generators remain in \(C_{11}-C_9\). Fusing two first-order derivations gives an exact two-slot action plus the single-slot scalar \(54\) in twelve spinor slots. A separate direct derivation replay of the initial and first steps checks the fused action's support count and two modular checksums.

The preflight input is the literal \(D^*\) Riesz vector for evaluation at \(a=e_{16}+i e_{18}\), \(v=e_{16}\), on word \((1,2,3,4,7,14,31)\): differentiate the seed \((\lambda_{16}-i\lambda_{18})^4/4!\) times the theta word and spectator. The pure-point evaluation is orthogonal to the ideal, and its derivative is the resulting eight-monomial input. This evaluation seed is **not** the compact-invariant full residual. It diagnoses the sparse action only; it does not substitute an isolated coefficient for \(r\).

Replay:

    /usr/bin/time -l python3 scripts/offshell11/p05_full32_nonminimal_metric_adjoint_action.py --mode relative --cap 2000000 --steps 4

The exact modular support counts at completed steps 0, 1, 2 were \(8,1420,134826\). At step 3, the accumulator crossed 2,000,000 live entries before completing that action. This is an accumulator crossing, not a lower bound on final support. Observed action time was 0.722 seconds, elapsed including Python and compilation 1.12 seconds, and command-level maximum resident size 123,355,136 bytes. There was no system memory exhaustion. The sparse representation is stopped before applying the degree-26 filter or forming a scalar Gram moment. The blocker for the full-source method is a compact tensor contraction for the action on \(D^*r\), not a projector eigenvalue separation or a choice of diagonal-kernel basis.

[Deterministic receipt](p05_full32_nonminimal_metric_adjoint_action-20261203.json).
