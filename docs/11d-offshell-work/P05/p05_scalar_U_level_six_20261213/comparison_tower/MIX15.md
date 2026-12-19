# Height 15: a two-form bound three layers below the top

Continue [FREE-DELETION](FREE-DELETION.md). At the vertex write
Wj for height 15-j, X for the lowering half, and Y for the raising
half. All letters anticommute there. Superscript t is ordinary
indexed transpose, with the order reversed on words. No kinetic
pairing is assumed. Use the transverse Spin(9) notation of
[RHO15](RHO15.md), S the spinor and Gi the i-form.

Suppose W0 = S, the vector G1 is absent from W1, and W1 contains
u0 scalars. Then

    mult(G2, W3) >= 2 + 3 + (u0-1) = u0+4.

This needs neither the equations nor a word grading on the quotient.

## Two forward copies

Put L=X W0, R=Y^t W0*, P=X L, P'=Y^t R and M=X W1, always
spanning over the letter. By RHO15 the grades of L,R are 023,0234:
the optional vector is absent. By [SEVEN-77](SEVEN-77.md) the
alternation and derivative calculation gives P=Alt3 S=3111+3311.
It uses only this forward profile. Each summand returns to G2
once after tensoring with S.

The joint Y map M -> Hom(S,L) is onto. Indeed YX=-XY, and joint
Y on W1 fills the dual of R. This gives the letter swap from
S times grades 0234 onto S times grades 023, projected to the
latter channels. The independent changes of basis on the two
ends are invertible on each retained path. On S the 023 minor
is -2709504 ([matrix](ten_spin_swap.log)); on 3111 the 23
minor is -4704 ([Gram](ten_flip77_z.log)). On 3311 and 3331
all input paths are present, so the full invertible swap followed
by projection is onto. These are all outputs.

Consequently joint Y on X M fills Hom(S,P): on elements of M
one can prescribe the values in L independently at every letter
and then use YX=-XY again. Thus X M contains at least two G2.

## Three mixed copies in the annihilator

Extend L* equivariantly to W1*. Apply two Y^t letters to this
section, then test by the joint X^t. The slices read

    X^t(b) Y^t(c) Y^t(a) u = Y^t(c) Y^t(a) X^t(b) u.

The right side is in P', which annihilates M: moving two Y past
one X would require raising W1 twice. Thus all the two-letter
section images annihilate X M. The following three G2 maps
remain independent **after** X^t.

Use the nonzero 3333 reading of RHO15. Its positive-word tensor
has degree twelve with a final spin index f. The occupied G1
condition determines it up to scale. [Reader](ten_mix15_g2.rs),
[entries](ten_mix15_g2.log): all 11 weight columns, modular rank
10 at 1009, then exact integer substitution on all rows. In
ascending (mask,f) order the coefficients are

    -1,1,-1,1,-1,-1,-4,-1,1,1,1.

For a blade I write B_I(a,b)=B(gamma_[I] a,b) using the signed
sum, not the mean, over permutations. The complement pairing
has sign (-1)^popcount(mask & 10). For the external test
letter b and deleted letters c,d, couple the two-form (i,j)
by the following rows:

    B_ij(c,d) B(f,b)
    Alt_ij sum_k B_ik(c,d) B_j^k(f,b)
    Alt_ij sum_{k>l} B_ikl(c,d) B_j^{kl}(f,b).

Here Alt subtracts the reversed term. Raise null indices by twice
their mates, the unpaired one by itself. The last factors read X
on the top into grades 0,2,3, using the nonzero multiplicity-one
maps to normalize the section. Thus these are equivariant probes,
not three arbitrary coordinates of W3. For (i,j)=(4,5), delete
c>d, with the exterior signs in sequence. At remaining masks and
external letters (28656,0), (30696,0), (31720,1) one obtains

    [2 -8 -72]
    [0  0 144]      determinant 1152.
    [0 -4  36]

[Independent control](ten_mix15_right.rs), [log](ten_mix15_right.log)
uses the recorded tensor but expands ordered Clifford products
minus metric traces, counts from the other end of the word and
sums over all ordered auxiliary pairs before dividing by two.
Right deletion for two successive letters changes sign since
11+10 is odd; for three it preserves sign since 11+10+9 is even.
Moving the blade to the other input contributes a minus for
grades 2 and 3. Both the unit-null-scale and unsigned-deletion
mutations change the matrix. The initial [orientation diagnostic](ten_mix15_audit.log)
gave the common negative, not an independent normalization pass.
The three-letter check at remaining mask 32480 reads -16; it is
a control, **not** an additional copy in the next count.

## All scalar covectors, including the old scalar

Take A=(Ann L)^Spin(9) in W1*. Its dimension is u0-1 because X
hits one scalar. This removes the scalar functional reading L,
not the scalar in R. As in [SEVEN-D1](SEVEN-D1.md), every X^t
kills A, so in the head pullback any word with such a letter
vanishes by reordering. Positive off-Levi roots also kill A
(14+2>15). In each length the remaining letter factors are all
positive and already killed by these roots, so the head factor
must be in their joint kernel, at height 3. Hence length 11 alone
reads A injectively, by generation from the head.

Apply Y^t twice in the G2 summand of Alt2 S. Pulling back the
result on nine letters contracts the length-eleven tensor by the
chosen bivector, up to a common exterior sign. For orthonormal
axes i,j the skew invertible gamma_i gamma_j gives a nondegenerate
such bivector via the symmetric spin pairing. Its contraction is
injective in degree 11: in a Darboux frame, contraction and the
adjoint wedge have commutator 8-k in degree k. A vector killed
by contraction would have squared wedge norm (8-11) times its
squared norm. This argument applies separately to every head
component, also after complexification.

Thus G2 times A maps injectively on multiplicities: a kernel
would contain G2 times a nonzero scalar line, contradicting
the fixed bivector test. These u0-1 copies are killed by every
X^t by anticommutation, so they annihilate **all** X W2 and are
independent of the three detected after X^t. This proves the
sum with no transversality assumption about the two pure images.

