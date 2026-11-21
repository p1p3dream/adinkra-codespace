# One derivative resolves the theta-27 fermionic ambient obstruction

September 12, 2026. Full exact replay and sanitizer checks passed.

## Scope

There is an explicit Lorentz-covariant polynomial ambient extension of
`p tensor F_C` at theta 27. Its momentum degree is three. The earlier
complete obstruction to extending the undifferentiated theta-27 map
remains valid. This constructs one block, not an all-level comparison,
a polynomial inverse to differentiation, or an off-shell formulation.

## Formula

Let A0 through A4 denote the primitive normalized degree-two operators
specified in `adynkra-11d-theta27-ambient-obstruction-20260912.md`.
Their normalization divisors, in order, are

```
27216000, 32400, 60, 60, 60.
```

They map `Lambda^5 S` to gamma-traceless two-form spinors. For a spinor
matrix M, let D(M) be its induced derivation on the exterior fifth power:
apply M to each of the five factors and sum, with the usual wedge signs.
Write lower Clifford indices using the metric `eta=diag(-1,+1,...,+1)`.
Define the source endomorphisms

```
E_e = D(Gamma_e) D(slash(p)),
L_e = sum_(a<b) eta_aa eta_bb
        D(sum_q p^q Gamma_(e q a b)) D(Gamma_(a b)).
```

Gamma with several distinct indices is the fully antisymmetric Clifford
word, without an extra factorial. Repeated indices give zero in that
word. Composition acts on the source from right to left. Both E_e and
L_e have momentum degree one and carry one lower vector index.

The frozen formula is

```
3240 F_d,e =
    p_e (296 A0 + 3744 A1 - 1952 A2 + 320 A3)
    - 576 A1 E_e + 6 A0 L_e.
```

The identity required on C is `F_d,e = p_e F_C`.
Equivalently, using the independently constructed `T216=216 F_C`,
the numerator on the right equals `15 p_e T216`.
Every term is an ambient polynomial operator with constant rational
normalization. Gamma-tracelessness is inherited from the A operators.

## Exact coverage and globalization

The device evaluates every source quint among all 201,376 basis elements
of `Lambda^5 S`. It checks the identity on the 167,888 quints containing
at least two radical coordinates, a complete basis for C at the pinned
nonzero null momentum. Quints with additional radical coordinates are
included, so the known gauge relations are not discarded.

All 11 derivative indices and 55 antisymmetric tensor rows are checked:
101,572,240 stored coefficients. The signed Clifford support fixes the
one possible output spinor for each coefficient. Source transformations
check the support before operator lookup; the upstream operator export
already checks its full output support. This covers all
3,250,311,680 curl entries, including structural zeros.

The pinned covector has p_0=p_1=1 and all other entries zero. All terms
above are Spin-equivariant polynomial tensors. Equality on the entire
constrained fibre propagates over the nonzero complex null orbit.
Homogeneity, reducedness of the cone, and the torsion-free polynomial
target extend the identity over the null-cone module. This is not an
inference from selected momentum samples or modular rank agreement.

## Discovery versus proof

An exploratory character calculation found fourteen one-derivative
channels. The first construction spanned thirteen, missing one channel
with target irrep dimension 10,240. A mixed four-gamma/two-gamma source
operation supplied it. The resulting sampled ranks were 14 ambient,
7 constrained, and 7 after adjoining the required target, at three primes.

Those observations guided discovery only. Two-prime rational
reconstruction, a third-prime check, and an exact sample residual gave
the six-term formula above. The final certificate does not fit or solve:
it evaluates those fixed coefficients on the entire constrained source.
The constructive conclusion does not depend on sealing the exploratory
fourteen-channel classification.

## Arithmetic and controls

All mathematical coefficient arithmetic is on the GPU. Host work is
compilation, batching, file IO, hashing, and report serialization.
Source transformation coefficients have absolute value at most two;
operator input coefficients are signed 16-bit integers. A static bound
for the full accumulation is below int64 capacity before evaluation.
The observed maximum mixed-source sum is 5,040 and the largest total
absolute-term bound is 465,984. No floating-point rank decision is used.

The sealed global runs have zero identity residuals and 2,137,408
nonzero target coefficients. Removing each of the six formula terms
separately must produce nonzero residuals. Full custom-kernel memcheck,
racecheck, and two ordinary exact replays pass with matching report and
payload bytes. The two ordinary runs together took 3.905 seconds,
including host orchestration and IO. This is not a claim of continuous
GPU saturation or zero host work.

Receipts: `results/scalar_theta27_dressed_fermion_v1`.
The input operator export is replayed against its sealed upstream
construction and hash-bound into this suite. It is not counted as an
additional mathematical theorem.
