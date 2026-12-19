# Two-row quotient continuation: rank 41, with two pairs still open

**Result.** The continuation evaluates 36 previously unsealed nonextremal two-form pairs. The joined characteristic-zero top rank is at least **41**, and the diagonal map has exact rank **7**. The corrected residual extends a selected set of 41 independent genuine columns to a basis of the full chart. This rules out a preimage on that selected 41-column span, but does not decide membership in the full genuine image.

## Literal two-row readout

The two quotient rows annihilate the [previous rank-40 frontier](p05_full32_metric_b8_two_form_continue-20261203.md) modulo 65521. Their residual read is ((0,26963)); the first row is literal zero-based chart row 2. The only nonzero new reads in the batch are
[
egin{array}{c|c}
 (h,mathrm{left},mathrm{right})&	ext{two-row residue}\ hline
 (33111,0,0)&(20585,8200)\
 (33111,0,1)&(53053,30014).
end{array}
]
They span one residue direction. Pairing the first with the residual gives determinant **4964**. Both actual row-2 coefficients are nonzero by their nonzero residues, so neither new column can be promoted using the literal row-2-zero hyperplane argument. All full 42-row columns and generator IDs are retained.

| Matrix | Rank mod 65521 | Unit minor |
|:--|--:|--:|
| Actual joined columns | 41 | 25993 |
| Diagonal map (J) on those columns | 7 | 13447 |
| Joined columns augmented by (r) | 42 | 20020 |

The 7-row diagonal codomain makes the diagonal rank exact in characteristic zero. The augmented (42)-minor certifies that its **specified** 41 genuine columns and (r) are independent in characteristic zero. There is no common proper hyperplane containing those 41 and (r). The other genuine columns may have additional exact rank, so this is not a global exclusion, and it is not a 42-minor of genuine input columns alone. The residue diagonal-preserving dimension is 34; there is no residue preimage of (r).

## Coverage and bounded blocker

The new IDs cover (32110,32111,32210,32220,33111,32211,32221). Right Gram normalization is copy-specific, and the full mixed-boost tensor is carried through boost lowering. The shared exterior controls agree on the withheld chart entries. Two sequential batches took 36.20 s and 31.00 s, with peak RSS at most 343,916,544 bytes. The 77 exactly scalar-redundant and 15 boost-vanishing pairs were not run. No sealed columns or parked traceless pairs were rerun.

There are now 59 computed nonextremal two-form pairs and only two unsealed IDs in that sector, the unique pairs in (33211) and (33221). Both stop before any literal descent at the unchanged 15M abstract work cap, even with lazy selected target Gram rows. Compact-first raising probes still stop at 15,000,054 projected-pivot terms for (33211) and 15,000,023 projected-coordinate solve terms for (33221). These are resource outcomes, not vanishing statements.

[Receipt](p05_full32_metric_b8_two_form_promote-20261203.json) · [Checker](../../../scripts/offshell11/p05_full32_metric_b8_two_form_promote.py).
