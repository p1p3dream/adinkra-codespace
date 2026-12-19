# Minimal invariant right-Q pair: compatibility and valuation screen

Read-only proposed gate. No GPU launch. This is not a SUSY-intertwining source map by assumption.

## Existing operator and exact commutator

The saved fixed-pair source-survival contract already identifies the invariant right-Q scalar as (Lambda+tZ+t²L)/2 on the old nonnull ray. On primitive middle theta degree it preserves that primitive Lefschetz space. It was not useful for adding Lefschetz depth in those older row tests; this does not itself answer the present image-fiber question.

Use the pinned null split and normalization

    q_Q=-(1/2)sum_a c_a Q_(r,a) Q_(t,15-a),
    c_a=(-1)^popcount(a&5).

Here {Q,Q} is minus the D bilinear: active block+c_a and radical block-s c_a, with complementary paired indices. Direct Clifford expansion gives

    [q_Q,Q_(t,a)]=-Q_(r,a),
    [q_Q,Q_(r,a)]=-s Q_(t,a).

Thus this is not a supercharge intertwiner on the unrestricted source. It is local, even and Lorentz scalar. It is the smallest invariant pair changing radical parity. A single radical Q is not a bosonic Lorentz-scalar field map.

Since even Q words commute with all D operators, q_Q preserves the already chosen D-constraint source, and commutes with Fhat. The exact old Ward identity F120 J(gauge)=0 implies Fhat J(gauge)=0 because F120=s4 Fhat and the ambient polynomial source is torsionfree. Therefore Fhat q_Q J(gauge)=0. This settles gauge invariance of that composed metric map, not its full SUSY closure or physical retention.

## A smaller analytic test before evaluating coefficients

The transverse J(h44)=iota(h) has exactly eight coordinates in each null half. Under the integral cyclic-top PBW identification it has radical degreeN8 exactly: complementing the radical occupancy changes8 to8. This degree statement is stronger than the already reviewed parity join, and should be checked in the pinned exterior/Clifford bridge before acceptance.

The active-Q algebra preserves radical degree. Radical Q has PBW creation plus s times contraction, with the pinned overall signs immaterial here. Consequently

    q_Q J(h44) = X9 + s X7,

where the subscripts are radical PBW degrees. Passing to a scalar Morita coefficient by the constant active-Clifford matrix-unit projection and Spin9-invariant contraction preserves these degrees. This projection is only equivariant for active Clifford and Spin9, not for radical Q; no forbidden equivariant quotient of the full null module is asserted.

The certified scalar rank1 factor is

    Ftilde(s)=m(s) h(s),
    h(s)=sum_(l=3,5,...,13) s^[(l-3)/2] v_l/16.

It follows that for the projected source x=x9+s x7,

    h(s)x = s3 (v9 x9+v7 x7)/16.

Thus its scalar image component lies in s3 M_scalar, hence is zero in M/sM, regardless of the unknown amplitude. If the cyclic-top exact-degree join holds, a GPU amplitude calculation cannot make this first invariant Q-pair retain the new intrinsic physical S. It flips the required parity but carries the wrong image-lattice valuation.

This does not say q_Q annihilates the old field map, only that its scalar physical-S component vanishes intrinsically. It does not exclude other source grades, operators involving explicit theta data, different embeddings, or nontrivial corrected preimage relations.

## Precise minimal acceptance test

First prove or replay the exact N8 cyclic-top source join, not just parity. If it holds, close this q_Q candidate analytically without an expanded auxiliary search. If it fails because the actual source identification adds other radical degrees, export only those degree components and test their scalar row factors v_l against the known m(s); this is a finite retained-space contraction, not a new parent-module solve.

No subsequent tower, source-category change, or division by s is authorized by this note. A new candidate must supply a unit scalar row factor, rather than merely a nonzero pointwise or generic image.

## Exact Weyl-degree join and whole Q-word span

The exact-degree prerequisite can be proved without a new GPU receipt. Let epsilon_i and iota_i be exterior creation/contraction in the Weyl symbol algebra, and define H(omega)=partial_omega Theta_top. The elementary exterior identities give

    H epsilon_i=partial_i H,
    H iota_i=theta_i H.

Therefore H conjugates the regular left Clifford action epsilon+B iota to the actual D=partial+B theta. It maps a homogeneous Weyl radical degreeN to complementary radical theta degree16-N exactly. Antisymmetrization cancels the internal symmetric B contractions. Ordered Clifford words can have lower-degree terms; this exact statement uses the Chevalley/Weyl degree that defines the certified N operator.

Sign convention: this literal top-seed H transports Q=partial-B theta to +alpha(X)d, while the saved nonnull constant-seed matrix convention uses -alpha(X)d. A constant total-parity twist absorbs that global Q sign. It leaves the even operators F, q and N, all radical-degree counts, and the Q-generated span unchanged. No singular nonnull inverse is used.

Now take any word with r radical Q factors and any number of active Q factors. Active factors have weight0, radical factors weight1. From exact sourceN8 its regular symbol has the form

    x_word(s)=t^(8+r) T^-1 x_word(1).

The constant active-Clifford Morita projection and Spin9 scalar-isotypic projection commute with N. Applying F gives scalar output of homogeneous weight24+r. Relative to m=t19 T^-1u, its coefficient has weight5+r.

If r is even, this scalar output has the wrong radical parity and is zero. If r is odd, its coefficient is a constant times

    s^((5+r)/2),

which is divisible by s3. Thus every regular Q-word descendant of the unchanged transverse44 source has scalar image component in s3M_scalar and no surviving component in the intrinsic scalar line modulo sM.

This extends to arbitrary regular O-linear combinations: cancellation cannot turn an element of the ideal(s3) into a unit. The scalar-isotypic projection preserves M because F commutes with active Clifford and Spin9. It need not commute with radical Q and is not a forbidden full-SUSY quotient. If the Q-generated image submodule contained the new intrinsic physical S, applying this projection to a nonzero vector of S would contradict the proven divisibility. Hence that particular regular Q-generated image path cannot contain the new S unchanged.

Scope remains the fixed transverse theta16 lift and its regular Q orbit. This does not identify the image of the entire constrained source C. It does not exclude new preimages, a different source grade, parity/weight-changing theta operators, or a different local construction. Dividing by s is not an allowed repair over this DVR. The next useful construction must change the source preimage, not add more q_Q powers to the old path.
