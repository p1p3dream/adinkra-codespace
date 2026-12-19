# Frozen original-fermion defect test for the compatible 496 seed

September 13, 2026. Next necessary equation after lower 1408 compatibility.

Use independent X=scalar+three-form+four-form, dimension 496, with fixed
old-gravitino injections

```
l0=L1,
l3=6L1+5L2,
l4=33L1-75L2.
```

The lower 1408 couplings needed for original bosonic compatibility were
certified separately and are bound as inputs. Do not alter these l ratios
or append another copy tower. Proportional repeated copies do not enlarge
the coefficient span in this gate.

Test the necessary original psi-psi equation

```
S(l,m) = w I - S(f,b), w=2B_alpha,beta(p),
```

with the old b,f pinned. Permit the degree-one gauge-invariant curl maps
from C_ab=p_a psi_b-p_b psi_a: one scalar two-contraction channel, plus
wedge/one-contraction/two-contraction channels for each of the three-form
and four-form. Their fully antisymmetric gamma-word conventions are the
same as the sealed curl20/curl29 protocol. There are seven columns.
This is not restricted to an Euler-factor presentation.

## Exact normalization and protocol

At p=(1,0,...,0) use the same canonical full vector-spinor ordinary gauge
quotient of dimension 320, not the Lorentz gamma-traceless 320. The old
producer stores f6=6f and integer b. Build the target exactly as

```
12 B I - S(f6,b) = 6*(w I - S(f,b)).
```

The seven product columns use l and the unscaled integer curl maps.
A positive coefficient vector therefore represents 6m. Divide its
coefficients by six when stating m in the physical convention.

Verify the old target product with independent int64 dots as well as
every new column. Exact integer-valued tensor-core products use cleared
integer entries: l has magnitude at most 108 and curl entries at most
one; a conservative product bound using 108 and 16 is below 2^24 for all
padded inner dimensions. No tolerance arithmetic is used.

Fit over three primes, rationally reconstruct any kernel/candidate,
verify all required full matrix relations, and independently verify the
coefficient and augmented minors. At full column rank, a nonzero augmented
minor alone is a complete finite inconsistency witness. The sample never
supplies an unverified rank upper bound.

Use the shared GPU queue and normal/memcheck/synccheck/replay with frozen
input/artifact hashes. A negative result concerns the explicit seven-column
span at the fixed injections; a positive result solves only this necessary
old-fermion block. Mixed old/new fermions, the new diagonal blocks,
auxiliary elimination and common scalar-U source joins remain separate.
