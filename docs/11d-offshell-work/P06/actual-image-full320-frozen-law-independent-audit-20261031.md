# Frozen-law chain-map obstruction: independent audit

At the nonnull slice `p=e0`, the historical scaled fermion closure identity is

```text
9 R_F = J9_00 KF_0 + K_F H9_00.
```

The second term has image in the fermion gauge subspace. The first term,
`D=J9_00 KF_0`, annihilates that subspace modulo gauge: its transverse rows
are zero on all 32 gauge-input columns. Consequently `[D]=9[R_F]` on the
320-dimensional fermion gauge quotient. This identifies the measured block
as a nonzero **frozen old-law anticommutator defect**, not just an Euler
operator product.

The P04 block has 1,790 nonzero cells, beginning at full-matrix entry
`(33,33)=-108`. Its exact rational rank is 145: the two recorded modular
ranks give the lower bound, while 175 independent integer null vectors,
checked against every exact row, give the matching upper bound. The
`verify_p04_first_slice_rank.py` replay passed, and the defect, rank,
kernel and full-320 bridge seals match the hashes bound by
`actual-image-full320-frozen-law-chainmap-no-go.json`.

The target `I_sigma=Fhat120(ker M_sigma intersect ker N_old)` has strict
full-32 supertranslation closure because its defining operators are
`D`-polynomials and commute with the ordinary charges. Suppose the
certified injective generic-nonnull `175|320` component bridge `T` also
intertwined the **unchanged** old component transformations with those
strict target charges. Applying the charge-pair anticommutator to an old
fermion class would give `T_F [R_F]=0`. Injectivity of `T_F` would force
`[R_F]=0`, contrary to the rank-145 block. Thus this particular frozen-law
chain-map promotion is impossible, even at one nonnull momentum. This does
not invalidate the component map or exclude auxiliary-extended or modified
transformations, an equation quotient, or another bridge.

Rank 145 is a necessary **fixed-slice factorization rank** if a correction
to this `(0,0)` fermion-return residual factors through one *total*
intermediate auxiliary space: that space must have dimension at least 145
at the slice. It is not a count of distinct auxiliary fields, a sufficient
condition for 32-charge closure, or a bound for unrestricted multi-path or
modified-law architectures.
