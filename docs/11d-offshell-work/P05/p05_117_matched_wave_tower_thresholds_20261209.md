# What can be missing at zero momentum?

Keep the hypotheses and notation of the [single four-form test](p05_117_fourform_generates_matched_wave_20261209.md). There is a sharper bound on the possible difference between the actual matched module `C` and its reflexive extension `W`. This bound requires no sampled pole rows.

For each transverse type `T = 44, 128, 84`, write `t_T` for the first nonnegative tower index present in `C`, counting its bottom as zero. These integers exist: the coherent quotient `W/C` is supported at the vertex, hence has finite length. The towers are jointly multiplicity-free, and `C` is rotation-stable. Thus a summand is either wholly in `C` or absent. Momentum multiplication takes each summand onto the next summand of its tower, so `C` consists of precisely the three tails starting at these indices.

The necessary constraints on these integers are

    t44 ≤ t128 ≤ t84,     t128 ≤ t44 + 1,     t84 ≤ t128 + 1.

To see this, use the first orthogonal coordinate `a`, whose bottom values are respectively 2, 3/2 and 1 for the types in the order 44, 128, 84. Applying a charge to an irreducible with first coordinate `a` produces only irreducibles of first coordinate at most `a+1/2`.

At any nonzero null momentum the evaluation of a nonzero tower summand surjects onto its own transverse type: the summand is a space of sections of that particular homogeneous subbundle, evaluation is nonzero by transitivity, and its image is a little-group subrepresentation. Both even types have a nonzero charge image in the odd 128, since an active charge has invertible square. The odd 128 has a nonzero charge projection to *both* even types: omitting either would leave 128 together with the other even type as a proper subspace invariant under all active charges, contrary to simplicity of the 256-state active Clifford module. These are statements about the entire charge span, not about each individual generator.

Apply these four transitions to the first summand of each tail. A nonzero projection must land at or above the target threshold, but cannot exceed the source first coordinate plus 1/2. This gives the four inequalities. In particular the ordered triple `(t44,t128,t84)` is of the form

    (b, b+i, b+i+j),     b≥0,   i,j ∈ {0,1}.

This constrains possible defects; it does not assert that each pattern occurs in the matched presentation. Equality `C=W` is equivalent to `t84=0`. If the bottom four-form fails membership, the vertex defect `W/C` contains at least its 330-dimensional bottom summand; if the 44 and 128 bottoms are separately shown present, then that four-form is the *entire* remaining possible defect. A finite-field rank lower bound short of an exclusion does not determine any of these thresholds for the actual copy.
