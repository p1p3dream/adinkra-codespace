# Frozen full-potential bosonic compatibility screen

September 13, 2026. Directly test the original physical sector.

Keep the lower boson variations b fixed. Require

```
b_alpha l_beta + b_beta l_alpha = 0
```

strictly on all 66 symmetric-tensor plus 165 three-form components.
There is no momentum and no nonzero constant term can be hidden as a
polynomial ordinary-gauge variation for every p. Do not use the timelike
175-coordinate boson quotient or the 320-coordinate gravitino quotient.

For an unconstrained p-form X, p=0,...,5, test:

```
L1_alpha(X)_a = Gamma_a sum_I Gamma^I e_alpha X_I,
L2_alpha(X)_a = sum_(I contains a) (-1)^pos(a,I)
                         Gamma^(I without a) e_alpha X_I.
```

L2 is absent at p=0. The free gamma in L1 is lower; a=0 carries its
explicit minus sign. Ordered form components are summed once. Allow all
linear combinations of L1,L2 within each single form representation.
Different irreps have independent coefficients and cannot cancel one
another's input columns. This first gate does not classify hooks.

The b maps are the full-potential versions of the pinned old laws:

```
b_h(psi)_ab = bar(e_alpha)(Gamma_b psi_a + Gamma_a psi_b),
b_A(psi)_abc = -bar(e_alpha)Gamma_ab psi_c
              +bar(e_alpha)Gamma_ac psi_b
              -bar(e_alpha)Gamma_bc psi_a.
```

All output gammas here have lower indices. Input is a full 352-coordinate
vector-spinor; gamma trace is not removed and no Euler equation is used.

## Exact device protocol

Evaluate every ordered charge pair, full bosonic output and form input
coordinate directly using signed gamma permutations. Count nonzero
entries and export the first nonzero coefficient row. For two columns,
compare every row against that pivot by its exact 2x2 determinant. A
nonzero determinant supplies a rank-two minor. If every determinant is
zero, export the rational kernel as the primitive integer perpendicular
to the pivot. If all entries vanish, export the coordinate kernel.
Thus the classification has exhaustive exact upper and lower certificates,
not a sample-based rank inference. Intermediate integers are small.

Independently replay 4096 entries per column using dense 352-term int64
products with the old full b entry functions. These checks are sampled;
the coefficient classification itself covers every entry. Basis checks,
normal/memcheck/synccheck/replay and frozen artifact bindings are required.

A passing injection only preserves the old lower bosonic laws. It must
still factor the fermionic closure defect and satisfy its own auxiliary
laws, locality, source-embedding and elimination requirements. No full
construction or irreducibility conclusion follows from this gate alone.
