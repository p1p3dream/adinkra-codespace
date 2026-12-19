# Weight 18 has exactly one invariant in degree four

Refine [the higher obstruction](HIGHER.md), with the same notation,
including **Spin(11) invariants** and the given action on sections.
The whole qS contribution at dilation weight 18 is acyclic by the
degree-five shear calculation there. Thus it remains to treat S/qS,
with two sources in degree four at count 5 and one target in degree
five at count 4.

The first Bockstein carries the two length-one spinor parameter
families (counts 3 and 2) to their fields (5 and 4), and kills the
length-two vector and scalar. This is the natural map given by q:
lift a closed parameter, apply D, divide by q, reduce modulo q.
On either length-one family the parameter equation uses δ rather
than q, with common multiplier −1/4. Hence the two changes of
normalization cancel in transporting the spinor arrow. The
Bockstein intertwines the stabilizer action since q is invariant.

For the [measured parameter return](../../p05_full32_cartan_enlarged_null_parameter_spinors-20261203.md)
the corrected shear acts on the two spinor copies by the nonzero
vector intertwiner C_a (trace 1/9 in the [archived basis](../../p05_full32_cartan_null_rotation_return_normalization-20261203.md)).
It commutes with active charges. The **restored** active times radical
term from the vector-family spinor lands in active descendants of
the vector parameter, so is killed by the Bockstein; it is not set
to zero at parameter level. This works on the whole active factor:
a radical anticommutes with the active generators at null, and
active generators preserve boundaries. Thus the true shear from
the first spinor field to the second is identity on W times C_a.
No statement about the 36 arrow is necessary.

For the transverse 16-spinor U, End(U) is the sum of the exterior
powers of V of degrees 0 through 4 (the Clifford blades through
degree four are trace-orthogonal and number 256). The vector
therefore occurs once, so C_a is a nonzero scalar times gamma(a)
in equivalent spin frames. After choosing a compact orthonormal
form and Hermitian gamma matrices, put

    L = sum_i e_i wedge gamma_i,   L* = sum_i contraction_i gamma_i.

On exterior degree r, L*L − LL* = (9−2r) I: the cross terms cancel
by double anticommutation. At r=4 this gives an injective map, hence
an isomorphism onto degree five by equal dimension. Tensor with W
and take compact invariants. The connecting map through the adjacent
count filtration is exactly this exterior differential up to nonzero
scale, so the one-dimensional target is hit from the spinor source.
The two degree-four sources leave one kernel, with no other possible
terms at this weight. Consequently

    dim H^i(X*, M)^(Spin(11)) [weight 18] = 1,0,0 for i=4,5,6.

This concerns a punctured sheaf, not a new particle. The
[integer test](spin_wedge.rs) checks all 2016 input columns in an
independent compact spin model and rejects removal of the ninth
parity operator. See [log](spin_wedge.log) and sh verify-spin-wedge.sh.
