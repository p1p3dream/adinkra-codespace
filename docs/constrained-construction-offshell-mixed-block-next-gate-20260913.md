# The next off-shell construction gate, not another on-shell presentation

September 13, 2026. Recovery and bounded experiment contract. No GPU job
has been launched for this contract, and no auxiliary completion is claimed.

## Recovered stopping results

1. The complete constant Euler-factor ansatz is already solved: 26
   coefficients, exact rank 14, and a 12-dimensional Fierz-presentation
   kernel. Do not solve it again as a new auxiliary result.
2. The 429/4290 hook-only zero-derivative injections miss a 16-dimensional
   gamma-trace quotient channel. They cannot repair the unchanged old laws.
3. A nonzero generic off-shell quotient with all 32 supercharges has at
   least 32768 bosonic and 32768 fermionic coordinates. This is a generic
   complex Clifford bound, not a Lorentz-component inventory.
4. The known smaller scalar U+/- construction and its two constraints
   remain valid proper reductions, but the direct undressed embedding
   obstruction rules out their proposed generic-simple endpoint.
5. The rank120 quotient's pointwise null image does not supply the desired
   physical quotient. This does not settle arbitrary complex cohomology.
6. The full A1 through A4 curved action is already complete. It closes a
   differential complex carrying on-shell cohomology, not an auxiliary
   extension whose degree-zero fields close without Euler equations.

## Exact missing equation

Use the old component gauge quotient B0=175 and F0=320, with

```
b_alpha : F0 -> B0,
f_alpha : B0 -> F0.
```

The old bosonic anticommutators close. The old fermionic defect is

```
C_ab = f_a b_b + f_b b_a - 2 B_ab(p) I_F0.
```

The existing result factors this through the Rarita-Schwinger Euler map,
with one rational coefficient set shared by all charges. Setting that
Euler map to zero is the on-shell restriction. It must not be used in
an off-shell extension test.

Choose bosonic auxiliary seed X with maps `l_alpha:X->F0` and
`m_alpha:F0->X` such that

```
C_ab + l_a m_b + l_b m_a = 0.
```

The saved witness already provides such a factorization. A rank
factorization of its form coefficient matrices needs a redundant seed

```
X = 1 + 2 Lambda^1 V + 2 Lambda^2 V
      + 2 Lambda^3 V + Lambda^4 V,
dim X = 793.
```

This is merely a seed for the next equations. Since 175+793=968, it
cannot be a complete generic off-shell bosonic space even if arbitrarily
many fermions are appended. Further bosonic channels are indispensable.
The 12 Fierz freedoms can change the chosen unsymmetrized factorization;
they are not 12 different physical solutions.

For this seed the previously uncomputed mixed residuals are

```
R_XB,ab = m_a f_b + m_b f_a : B0 -> X,
R_BX,ab = b_a l_b + b_b l_a : X -> B0,
R_XX,ab = m_a l_b + m_b l_a - 2 B_ab I_X.
```

If an auxiliary fermion space Y is admitted, name its maps
`s_alpha:B0->Y`, `t_alpha:X->Y`, `r_alpha:Y->B0`,
and `n_alpha:Y->X`. Necessary next equations are

```
R_XB,ab + n_a s_b + n_b s_a = 0,
R_BX,ab + r_a t_b + r_b t_a = 0,
R_XX,ab + n_a t_b + n_b t_a = 0.
```

Additional old-boson, mixed-fermion and Y-to-Y equations remain mandatory.
The products above are quadratic in independently unknown couplings.
They are not a linear rank solve until at least one factor or an explicit
linearized base extension is fixed.

## What can honestly be run next

A bounded diagnostic could assemble the three residuals for the saved
793-dimensional seed, then determine their required covariant image
channels. This is a first auxiliary-tower diagnostic, not a candidate
completion or a test of scalar-U irreducibility. A diagonal rank alone
would not provide common all-charge factors.

Before assigning this diagnostic primary GPU time, the construction must
make the following concrete choices:

1. Permit an iteratively enlarged auxiliary tower or fix a finite field
   category satisfying the generic dimension bound. The 793 seed alone
   is already insufficient.
2. Fix old-to-old laws, allowed derivative degree and engineering weights.
   If the old laws change, the imported defect is no longer the target.
3. Specify candidate X/Y channels as actual subquotient channels of
   ordinary U, with their source maps, rather than identifying component
   tensor names with unconstructed scalar embeddings.
4. Specify how auxiliary variables disappear through algebraic equations
   or gauge and how the existing physical Euler/gauge complex is recovered.
   A Clifford representation containing the old fields alone is not this
   demonstration.
5. Choose derivative-dressed data or a gauge subquotient instead of the
   excluded direct undressed generic-simple embedding class.

The repository does not yet bind these choices to one new candidate.
There is therefore no justified small all-charge off-shell extension
solve ready to launch. This is a mathematical specification gap, not a
GPU optimization problem. Running a known-impossible boson-only test or
repeating the completed Euler-factor solve would not advance the target.

## Evidence to reuse

- `adynkra-11d-next-construction-contract-20260912.md`;
- `adynkra-11d-physical-closure-and-auxiliary-defect-20260911.md`;
- `adynkra-11d-gamma-trace-auxiliary-obstruction-20260911.md`;
- `adynkra-11d-euler-factor-identity-20260911.md`;
- `adynkra-11d-canonical-euler-factor-worknote-20260911.md`;
- `adynkra-11d-smaller-global-graviton-lift-proof-20260913.md`;
- `adynkra-11d-smaller-graviton-two-constraint-proof-20260913.md`;
- `adynkra-11d-direct-scalar-generic-irreducibility-obstruction-20260913.md`;
- `adynkra-11d-complete-curved-resolution-proof-20260912.md`.

The companion radical-pair presentation-transfer note closes a separate
on-shell first-presentation issue. It does not resolve any of the five
construction choices above.
