# Corrected source interpretation of the sealed theta28 witness

The sealed v1 theta28 files remain unchanged. The old result's selected
formal derivative set is `I={1,6,7,16}`, whose untransported top complement
was recorded as theta mask `4294901565` with coefficient `-1/6144`.

The complete regular source bridge requires `Psi=H_source Lambda(C) alpha`.
For the bound charge matrix, `C e_i=c_(31-i)e_(31-i)`, so

    C(I)={15,24,25,30}.

In canonical exterior order the product of charge signs and reordering sign
is `-1`. Degree-four parity is `+1`; both relevant top differentiation signs
are `+1`. The source coordinate is therefore

    theta mask excluding {15,24,25,30} = 3170861055,
    coefficient = +1/6144,
    null boost = +1.

This is the degree-four specialization of the global bridge rule

    theta mask = complement(reverse32(I)),
    sign = (-1)^(sum(I)+k(k+1)/2) product_(i in I) c_i,

with `k=4`. The global tensor-product orientation contributes 240 pair-top
inversions, which is even.

The old mask, sign, and boost were an incomplete interpretation that omitted
`Lambda(C)`. They are not deleted or overwritten. The corrected boost removes
that witness's earlier negative-boost obstruction, but it does not by itself
prove global polynomial locality, a gauge completion, source-constraint
membership, or off-shell irreducibility.
