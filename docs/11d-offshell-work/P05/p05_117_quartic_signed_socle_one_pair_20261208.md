# Signed graph socle normalization and one quartic trace contribution

The original rational graph ideal and cubic standard basis are unchanged.
The unique degree-six standard monomial is x(16)^6. Fix
the trace by assigning this monomial times xi_0 wedge ... wedge xi_15
the value +1. This is a stated graph socle normalization, not a new
absolute normalization of the physical trace. Use it for all four
trace coefficients if comparing the cubic-compatible determinant.

The 112 by 112 cubic multiplication pairing is stored as its upper
triangle with exact rational entries. It is symmetric; the sign in a
trace product comes only from the exterior factors. All 66 archived
restricted quadrics are homogeneous for the XOR3 quotient grading,
and there are eight blocks with 14 cubic coordinates each. There is
no Gram entry across blocks.

For the cached mask 65160 of L, the only complementary tU mask is
375. In the order L followed by tU the inversion count is 58, so the
sign is +1; the reverse product has sign -1. The scalar polynomial
product of the two existing 14-entry slices was reduced independently
in one step and agreed exactly with the Gram contraction. The exact
negative rational contribution, with 2760-bit numerator and
2628-bit denominator, is in single-pair.json. Its residue
modulo 65521 is 2336. This is one summand of d, not d,
not a test of its cancellation, and not the cubic-compatible determinant.

## Grouped transpose preflight, no physical scan

Start with the signed Gram transpose on the archived tU index table:
for each seven-mask N, set M=65535 xor N and
q(i,M)=(-1)^sum(indices of M) sum_j Gram(i,j)*tU(j,N).
This is a graph coefficient operation on saved data. The tU indices
have one compatible 14-coordinate grade class for every mask; this
holds on all 160,160 stored entries. No component or dual cochain was
recomputed.

For the exterior transpose, split the linear graph into the eight
disjoint pairs (i,i xor 3), each with four raw exterior slots. Keep the
input and output permutation signs. On each of the 1,016
occupation profiles, apply the tensor product of the local exterior
matrices, processing one-occupancy blocks before two-occupancy blocks.
The local wedge factorization reproduces all 5,832 literal raw
coefficients of the known mask control. With up to 14 lambda rows per
profile there are 279,787,872
structural exterior multiply-accumulate slots versus
1,242,791,424 in a flattened
exterior expansion. The largest raw profile front has at most
1,376,256 coefficients. Stream profiles;
do not materialize a dense global front.

For w2, bucket the resulting raw masks by exterior weight and graph
grade, then by the eight fixed source weights. This removes
4,846,656 of the
16,172,544 structurally possible raw masks from the
common w2 contraction. The surviving coefficient-bank counts are at
most 2,986,637,782
weighted bank accumulations and 236,611,104
word/mask/source cells before Weyl folding, cancellations or shared
adjoint prefixes. These are combinatorial operation/width bounds, not
benchmarked runtime. Group the bank as short dense maps by weight
and grade, and use the verified Weyl fold and checkpoint by profile
or weight. With the exact common denominator carried by grade, the
target denominator reaches about 7010
bits before the preimage. A full rational transpose has not been
priced end to end or started. In particular the separately required
A2 component transpose has not been evaluated. Its graph cubic-to-
monomial transpose and first backward arrow H3 have respective
structural bounds of 13,257,530 and 38,503,680 coefficient
accumulations. The first arrow has 352 actual nonzero entries in
its tensor on the archived graph. Later component fronts are unpriced.

This receipt compares no unconditioned scalar with the physical
obstruction. It preserves the same Y3 for c and k, and the common
cubic equation must still be applied before interpreting any quartic
answer.

## SHA-256

```
406e331229f7691a38ea482188f8b78ea0afbaa0548de275f40e9f0c0a1300a6  socle.py
800d7e94765cf916806a6b85a94f7d60ed3d21599bb096bc76b26870391a8ad3  socle.sing
8d476b740ca962cf337d9ac95d369faa5687d8057a85b6013088e827f2032eaf  socle-normal-form.txt
6cfef3e4b3d6c615a0b49b046656e28bf1fd1e47788f97600a36a29ab51f0fa6  socle-gram.json
5d993fd818c461deec10c1d2c8da250de7acc0c7d4de2a263749cdda266690ff  single-pair.json
f5770c29030ef4a8b7736dd30fcc9c361f2074b78143e006eb57e6762e4f7ef8  preflight.py
59038058b1d66021eb0a6a5709de372552f4ed67ff957869d62732c0f7c8166f  grouped-preflight.json
c09f912c12f3486faf8e811c11e899317ef326fe165b3c0e161284289eec7d99  grading-control.json
1aeb48c8c2633f262db54339073ada7eae49d2f34b56f556f50794be5f701622  pbw_price.py
064d18d2319c3ae7af953f969d48358b71673810b1fc4b00ebb4200514a39d07  pbw-preflight.json
f14609d984cf4dd02bb0de728dfb5751c191a2b420e5c666ed30f5d1da50b513  check_receipt.py
b1347d05511d2fa3c51bcbbae35f00e496645faabec794fc312b06f93db0a390  normalization-control.json
f3fa08ec06207fe39edfcfd0c8120560c3beb680783184b921abca546730272a  denominator_preflight.py
b4d3aa635ab11329dbc1dc6d7f844df150b38a04f5cea069b0cd2b0909ca8fb8  denominator-preflight.json
e86c9ae98da3a42c11ffe79f5f80faf0f106deadab851c7176462cf306cfc32e  component_preflight.py
978fe99cc2c09812f919a12d9df358002100fb681f39c8bcdebcac534ab5b3d8  component-preflight.json
```
