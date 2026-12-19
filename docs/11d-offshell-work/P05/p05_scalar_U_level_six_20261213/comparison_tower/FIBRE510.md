# An exact 29,062 floor for the nine complementary level classes

Under the [scalar origin hypotheses](../spinor/VERTEX.md), let the
generic quotient of the single scalar U retain a nonempty proper union
of whole pairs of right Fock degrees j,16-j, counting 8 once. Then

    rank G(generic) - rank G(0) >= 29062,

where G here means the **incoming gauge map of the scalar parent**,
not the Cartan detector on the pure-spinor cubic. This is the
dimension of E in the cited proof; it also bounds the literal
origin cohomology from below under that proof's target assumption.
No claim of sharpness. For the larger inventory problem this note
does not replace the 5940 bound. These degrees are not theta levels.

## Integer certificate

By the line-saturation argument there, writing U0 for the origin
representation, chi for the generic quotient character and V0 for
the actual origin quotient,

    Res V0 = chi + E,       0 <= V0 <= U0.

E is a true outer-invariant D5 character. Assume dim E < 29062.
Then E uses only paired types occurring in Res U0, with individual
paired cost below 29062. There are 55. The cost is the Weyl dimension
times 2 for a nonzero last coordinate, otherwise times 1.

Let b_w be triangular inverse interlacing to a B5 coefficient. Put
v=b_w(chi), u=mult_w(U0). There are two inequalities at each w:

    +b_w(E) >= -v,     -b_w(E) >= v-u.

Price any such rows nonnegatively. If for each of the 55 packages
its total signed coefficient is at most its cost, the priced sum
of right sides is a lower bound on dim E. Importantly, signed
coefficients can cancel. A row with zero right side can be essential.

[First constructor](fibre510.rs) enumerates the even half-spin
exterior basis by degree, multiplies by the full simple by shifted
Weyl signs, and inverts branching by subtraction. Bit j represents
the pair starting at degree j. For each of 510 masks use violated
rows, paying from the remaining capacity of every positive
contributor. The [prices](fibre510.log) list (w,deficit,price);
choose the sign giving the positive deficit. This suffices for
507 masks. The log's least price is for this first pass only.

[Second constructor](fibre3.rs) uses exact signed dual pivots
on the 55 packages and both signs, including slack or tight rows.
Its [certificates](fibre3.log) for masks 1,2,509 give 47746,
29062,76308 under the small-excess hypothesis. All contradict
that hypothesis. The two larger conditional numbers are **not**
promoted to unconditional bounds here. Mask 2 is the single pair
1,15, not the single 120, nor the 117 sector.

[Independent checker](audit_fibre.rs) needs neither solver. It reads
the 27 individual summands of [one_flip.log](one_flip.log) by degree,
checks dimensions and uses the opposite half-spin to build the full
factor. It recovers b_w by the five short-root differences instead
of triangular inversion. It checks every displayed right side and all
55 signed budgets in each mask. The [log](audit_fibre.log) rejects
both a reversed sign and removal of the zero-right-side terms on
mask 2. Rust 2021, optimized with overflow checks; programs run in
the order listed with stdout to matching logs.

This replaces the need to rely on a floating optimization minimum.
It neither certifies a particular kinetic operator nor decides
irreducibility modulo gauge. No selected spectrum or nonzero-null
wave computation enters this argument.
