# Global leading boson-input gauge homotopy

The leading bosonic source satisfies, globally over Q modulo the pure-spinor
ideal I,

    partial_parameter Phi_B^(0) = k J_B^(0),
    J_B^(0) = (1/4) sum_j x_j G_j.

The 27 device-produced rational coefficients and graph identifiers are in
rational_witness.json. All 66 metric and 165 three-form input fields belong
to the specified covariant source space; no on-shell restriction is used.
This supplies the leading homotopy needed by the first-momentum coaction
equation. It is not yet a solution of that next equation.

## Actual tensor image and rational proof

The 297 graph tensors pair (lambda lambda)(theta theta)(theta parameter)
with the bosonic input. Bilinear ranks are 1/2/5, 0/3/4 and 0..11.
The symmetric metric has two labeled rank-one external slots, symmetrized
on off-diagonal fields. The three-form is one antisymmetric rank-three
vertex. All compatible ten-edge contractions and their factorial weights
are included. A trace edge between the two metric slots is allowed.
All vertex permutation signs, including the external three-form, enter.
The catalog itself need not be presumed complete: its measured rank must
attain the independent inventory upper bound.

At exact lambda=e_0+i e_2, the eleven quadrics vanish as Gaussian integers.
The implementation evaluates k on the graph tensors using both nonzero
lambda insertions, their exterior signs and the three theta-pair/singleton
partitions. Real and imaginary parts give rational measurements. Among
1024 complex samples, the actual image has rank 27 with minor determinant
60525 mod 65521. All 1458 two-sided inverse checks pass. The inventory proves
that the entire closed quotient target has dimension 27, so this nonzero
minor proves completeness and injectivity over Q. No orbit-density claim
or extrapolation from pointwise agreement is needed.

The integer right side is 4 partial_parameter Phi_B^(0). The factor four
clears the existing leading metric denominator and applies equally to the
three-form input. Differentiating the globally closed leading source yields
a closed quotient element. The 27-row exact solve therefore suffices.
All three solve-prime ranks are 27. Reconstructed fractions satisfy every
row modulo nine distinct verified primes, each greater than 2^15 and coprime
to all denominators. The denominator-cleared residual is below 2^125,
while their product exceeds 2^135. Thus all 243 exact row-prime checks prove
rational equality. All 2048 additional realified rows agree modulo 65521.

Independent derivative paths, sorted exterior insertion and the three-slot
product rule with both remaining-theta orders, agree on all 2048 integer
entries. An actual altered matrix RHS entry is detected. Gauge-image integer
accumulation has a coarse bound below 3e14 using the guarded edge factorial,
54 blocks, bounded gamma lists and at most five fourfold index occurrences.
All arithmetic fits i64. No floating-point rank decision is used.

## Homotopy freedom must be retained at the next momentum order

This is one chosen primitive. Another may differ by a k-closed gauge map.
Modulo k-exact maps, there are two such channels, the spinor gauge-parameter
homology Hom(S tensor (Sym^2 V plus Exterior^3 V),S). A later first-momentum
solve must allow these two adjustments to J_B^(0), or transport the exact
finite-circuit choice. Otherwise an arbitrary primitive can cause a false
cohomological obstruction. k-exact changes can be absorbed into J_B^(1)
because {k,t}=0 modulo I. This witness fixes neither of those two freedoms.

## Validation

Memcheck 0.677002s, synccheck 0.386067s, normal 0.235270s, replay 0.243484s.
All four modes agree byte-for-byte, with payload SHA256
f8fc1083e3167d588da2d6e78b4fb799cd936142829414f6b78659cdd8e0f946.
All mathematical counters, inverse checks and derivative checks pass.
The runner retains an inherited descriptive inventory flag; the producer,
input bindings and explicit seal predicates identify this homotopy result.
Scientific work is GPU coefficient generation and exact solving. Host work
is compilation, orchestration, IO, hashing and fraction decoding.

This exports a polynomial gauge homotopy modulo I, not explicit ideal-
generator coefficients, momentum-dependent coaction, off-shell closure,
a published-convention join or irreducibility.
