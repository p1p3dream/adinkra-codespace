# Canonical symmetric-charge Euler factor

Status: the GPU solve and full verification passed. Rank is 14 at three
primes; all 104,857,600 residual entries vanish. Normal wall time was 0.43
seconds. Replay and sanitizer receipts are recorded alongside the executable.

The symmetric supersymmetry-parameter bilinears are the 1-, 2-, and 5-forms,
with dimensions 11+55+462=528. Instead of symmetrizing a 26-parameter
endomorphism ansatz and retaining redundant Fierz presentations, use those
bilinears directly.

For each p-form X built from the symmetric parameter bilinear, write the five
possible structures acting on a vector-spinor E:

```
T1_i = Gamma_i Gamma^B X_B Gamma.E
T2_i = Gamma_i sum_(B,a in B) sign(a,B) Gamma^(B without a) X_B E^a
T3_i = Gamma^B X_B E_i
T4_i = sum_(B contains i) sign(i,B) Gamma^(B without i) X_B Gamma.E
T5_i = sum_(B contains i,a) sign(i,a,B) Gamma^(B without i,a) X_B E^a.
```

Increasing tuples are summed once. The fifth structure is absent for p=1.
This gives 4+5+5=14 candidates. Clifford completeness reduces any spinor
endomorphism to gamma forms of degrees 0 through 5. Contractions of the two
vector indices with those forms and X produce the displayed structures;
epsilon contractions are equivalent to Clifford dualization in odd dimension.
This gives an upper bound of 14. The rank-14 sample minor establishes independence. The 14-column upper
bound makes this the exact full rank, not just a sample-rank lower bound.

The executable builds a 1024-by-form-dimension matrix of charge bilinears and
form-dimension-by-102400 matrices of vector-spinor operators. Their GPU
products cover all ordered charge pairs and quotient matrix entries. It uses
the old unextended timelike component closure defect as its target, not the
previously fitted coefficients. It must find rank 14, a rational solution,
and a zero residual at every entry before a uniqueness claim is accepted.

Source: `cuda/euler_factor_canonical14.cu`.
Runner: `scripts/run_euler_factor_canonical14.py`.
The same checks of bounded exact accumulation, independent int64 sample dots,
three-prime solving, integer residuals, replay, and mutation sensitivity apply.
A symmetry check explicitly verifies each parameter bilinear matrix.

## Canonical coefficients

In the displayed T1,...,T5 order, factoring six times the old closure defect:

| Parameter-bilinear form | Coefficients |
|---|---|
| 1-form | `[-29/48, 5/4, -9/2, 5/4]` |
| 2-form | `[-7/48, -1/2, 3/4, 1/2, -21/4]` |
| 5-form | `[-5/48, 1/4, 0, 1/4, 3/4]` |

These form degrees label bilinears in the supersymmetry parameters. They are
not a proposed list of auxiliary fields. In particular, their interpretation
must not be conflated with the form-factor channels in the 26-parameter
unsymmetrized presentation.

The invariant-tensor upper bound and the exact rank show that the constant
symmetric-charge Euler factor is unique. The 26-parameter symmetrization map
has a 12-dimensional kernel of Fierz presentations: every symmetric tensor is
in its image in characteristic zero, and its rank is exactly 14. These are not
12 physically distinct auxiliary repairs.

This conclusion remains confined to constant Lorentz-equivariant Euler
factors of the declared component closure defect. It does not classify
higher-derivative homotopies, auxiliary multiplets, or arbitrary parents.
