# Frozen primitive P13 split and actual-source witness gate

## Inputs and scope

The two labeled historical theta13 highest fixtures are bound by
`results/constrained_source_1408_next_gate/frozen_inputs.json`. Their labels
remain historical basis labels, not Lefschetz labels. Regenerate the complete
sorted numeric mask basis at doubled weight (3,3,1,1,1), dimension 161432,
and compare every mask to the already sealed literal 1408 ladder. Its degree11
basis has dimension 65220. All coefficient arithmetic runs on the GPU.

Take L = sum c_a theta_a theta_(31-a), c_a = (-1)^popcount(a & 21),
a = 0,...,15, and Lambda = -sum c_a partial_a partial_(31-a).
Lambda is L's transpose in the sorted monomial basis. Compute Lambda on both
historical fixtures independently by source scatter and target gather. Require
rank one on their two-dimensional span, a nonzero original independence minor,
and a normalized primitive kernel vector P = (a copy1 + b copy2)/d. The first
nonzero coefficient of P is positive and its integer coefficients have gcd one.
Verify every primitive contraction coordinate and all five B5 highest equations,
with independently gathered signs. Identify the saved L^5 P3 vector inside the
two-copy span without rescaling that saved vector; check Lambda L^5 P3 =
45 L^4 P3 on every coordinate. Export coefficients and exact copy transforms.

## Actual-source witness, not an ambient descendant

The bound prior survival seal is
87011633963c93a253b620e7680a3e2842a503638b6c4a035f994cf7c0be15cf.
It certifies at physical momentum e10 the state

    Y = Q'_11 Q'_13 Q'_14 Q'_16 Q'_31 Q'_1 Q'_30 h0

in BOTH current conjugated constraint kernels. Its previously certified
r560 value is -400/539. Q' = partial - 2i B_C theta, and the charge labels,
Gaussian degree dilation c=1+i, and order of composition are inherited exactly.
The rightmost Q acts first on a source column; the leftmost Q transpose acts
first on a row column. This gate does not replace full Q by partial derivatives.
At degree13, exactly two of the seven source actions are creations. The
transpose calculation starts at13 and has exactly five creations. Both enumerate
their 21 paths independently, including the relative Gaussian coefficients.

Evaluate the invariant functional B_13(W_13 P, Y_13), where
B_n = exterior^n C and the already certified longest Weyl element is W=-C.
The exact identity B_n(W_n u,v)=(-1)^n u^T v reduces the present invariant
pairing to MINUS the ordinary coefficient dot product. Check its monomial
sign on the entire source weight basis. This is a fixed invariant Weyl pairing,
not an unmotivated raw dot or a Hermitian conjugate transpose. Extending the
highest seed by the Spin(11) action defines a particular primitive 1408 copy;
a nonzero value proves that its invariant-adjoint extraction is nonzero on Y.
It does not identify that extraction with the previously normalized r560.

Independently assemble the source-side and transpose-row-side sums. Delete
one complete nonzero row-coordinate contribution and verify the exact change
by a fresh source-oriented sum. If every such contribution vanishes, record
that bounded zero without interpreting it as source exclusion. Primitive and
inherited nonzero vectors, the independence minor and the inherited nonzero
Lambda image remain mandatory structural controls.

## Exact arithmetic and acceptance

No finite-field inference is used. Input fixture coefficients are signed i16.
Each Lambda coefficient has at most 16 terms. Split coefficients before their
primitive gcd division are bounded by 16*32768; their two-term coefficient
combination is bounded by 2*16*32768^2. Original two-by-two minors are bounded
by 2*32768^2. The inherited producer certifies its full ladder maximum 80640,
so its reconstruction cross-products and 45-times-lower check fit signed i64.
Fresh highest and Lambda sums of the primitive vector remain below signed i64.
The witness has 21 paths and at most coefficient magnitude 4 per path. Before
witness accumulation, a GPU guard requires

    number_of_h0_masks * 84 * max_abs(P) * max_abs(h0) < 4e18.

This bounds every partial sum regardless of atomic execution order, and the
deleted-coordinate variant, below signed i64. Gaussian real and imaginary
parts are accumulated separately. All validation counters must be zero.
Normal, memcheck, synccheck and deterministic replay must agree exactly on the
report and binary payload. The shared GPU lock is mandatory for each stage.

A zero final pairing is an accepted bounded negative outcome for this one Y.
A positive result proves survival of this particular primitive extraction on
both existing constrained sources, using their inherited exact Q-stability.
Neither outcome constructs a physical 1408 tensor normalization, equality of
source maps, SUSY closure, a local gauge quotient, or irreducibility. The
undressed-graviton direct-simplicity obstruction remains in force. A gauge or
subquotient endpoint, or changed leading data, is required for further progress.
