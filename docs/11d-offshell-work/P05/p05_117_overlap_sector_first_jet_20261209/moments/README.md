# Sector-normalized first trace moments

**The normalized sector differences are exactly zero** for the
archived L44 first-jet word classes. No second aggregate of native
Taylor coefficients is required. The ordinary first traces on
44, 84 and 128 are 396, 756 and 1152, respectively (all normalized
to 9); the corresponding reciprocal first traces are 792, 1512
and 2304. These equalities do not rule out a trace-free defect
within a sector or off-diagonal mixing between sectors.

## Exact moment proof

Let P_j be the invariant projector on sector j of the left
active 256, π the left Fock parity, and S_p its signed Clifford
action. The projectors are even. The ordered bilinear
tr(P_j S_p S_q)/dim j is invariant under Spin(9) on its
absolutely irreducible spinor 16. The invariant bilinear is
unique up to scalar and symmetric. The anticommutator
S_p S_q+S_q S_p=2h_p δ_(p+q,15) fixes the scalar to one.
Thus the two orders give the same trace, not necessarily
the same matrix. The trace of S_p, S_p π or π S_p is zero on
every projector because the operator is odd. The identity
has normalized trace one. The standalone parity has normalized
trace +1 on 44,84 and −1 on 128, so it cannot simply be
discarded from an arbitrary recipe.

## Audit of the full L44 recipe, including the potentially bad parity

Use active-first packing. An active raw letter is a linear
combination of S_p⊗1 and π⊗g_p. A radical letter includes
π⊗π_right on the active factor.

* Lambda-only roots and their weights act in the compensated
  multiplicity, with identity on left. The same compact
  Reynolds proof holds after inserting each P_j, which
  commutes with the left Spin action.
* In Dd_theta_lambda and both Du theta/lambda placements
  there is exactly one raw mixed letter, an active letter
  and one radical. In its left S branch the left factor is
  S_p π or π S_p and traces to zero. In its right branch
  the two left parity factors cancel. Right g_p π_right
  remains ordered, with the sign reversed if its order changes.
* Dd_theta_theta_half and Du_theta_theta_sym_half use two
  mixed letters. In the active-first convention write each
  active factor as x or y and P=π⊗π_right. The identity
  (xP)(yP)=−xy pulls both parity factors out as a minus sign.
  The even left words of xy are S_pS_q or π²=1; the mixed
  S_pπ and πS_q terms vanish in trace. Thus the minus and
  Taylor half from the archived recipe are unchanged by
  replacing the whole active trace by an individual sector.
* The Euler term and the same-slot subtraction use identity,
  the scalar lambda count and the two-active word class.
  Accordingly the active Euler still gives 8 on every normalized
  sector via the same right Clifford anticommutator. The
  pure-lambda offset also acts by identity on left.

No branch uses an isolated active raw letter without its radical
or second active partner. Such an operator could leave a standalone
π in the right-only term and **would** distinguish the sectors.
Likewise appending π to an ordered even pair generally gives a
sector-dependent moment. Neither word is a surviving first-jet
branch. This scope check is why the answer is not a blanket
statement that parity-twisted trace moments always coincide.

Each surviving term is identical under the three normalized
functionals, before any lambda jet summation or angular weighting.
Thus the archived common exact sum 9 is already the individual
normalized value, on each paired sign under its existing
opposite transport. The conclusion is only about the trace;
removing the scalar obstruction does not certify the matrix
or global cyclicity.

## Exact finite control

The Rust reader pins the **actual** sparse projectors from site3.
It checks, per sector, all 256 ordered pairs, all 48 indicated
odd words, all 256 double-mixed active factors, the even pair
with an explicit unpaired parity, and both parity identities.
A high-annihilator sign mutation breaks all 16 nonzero metric
entries per sector. All arithmetic is rational, not modular.
No physical or Taylor bank was opened by this checker.
