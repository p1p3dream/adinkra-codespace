# The opposite pairing does not restrict to a smaller ordinary pair

This tests a **restriction of the actual cross form**, not an arbitrary
choice of equations on a submodule. Use the two parents N and R and
the comparison and resolution premises in [OPPOSITE](OPPOSITE.md).
All maps below are even after the term suspensions. At the vertex
write E for the exterior algebra of all 32 charges and J for its
augmentation ideal. The dual uses the signed Ward transpose as there.

## The image module

Write W_N and W_R for the two vertex radicals, and set

    A = N0/W_N = im d_3,        R0/W_R = A^*.

Both radicals are E-stable since the contractions anticommute with d.
Evaluation is invariant for the contragredient charges with the Ward sign.
The second equality is a graded dual identification by evaluation;
in particular it is not a claim that A is self-dual. Here d denotes
the zero-momentum differential. The two quotients are indecomposable
E-modules, even without requiring the projectors to commute with Spin.

Indeed the [graded resolution](../../../../adynkra-11d-pure-spinor-finite-comparison-20260912.md)
places each Koszul class of homological degree i and internal degree s
at theta degree i and lambda degree s-i. The degree-three classes
are at theta 3 and 4 with dimensions 231 and 352. On the primal
free cover contractions of the top theta form generate; these classes
are represented in J^29 and J^28 respectively. Degree-four classes
are at theta 5 and 6 with dimensions 352 and 231. In the **dual**
cover the dual vacuum generates and charges raise the dual index.
Choose homogeneous representatives of the dual cohomology there:
the corresponding depths are 5 and 6. Thus both radicals lie in
J² of their respective modules. This uses the graded fibre complex,
not a filtration assumed on transported fields.

Quotienting by such a radical changes neither the top nor its
first relation space. On A the latter is still the image of

    Γ₂ -> E₁ tensor Γ₃,   u -> sum e_i tensor lambda_i u.

By [the two-regular-form argument](../../p05_117_transverse_restriction_20261212/regular/strict_parent/README.md)
an even exterior endomorphism acts by a scalar on the top. Briefly,
preserving these injective relations gives commuting multiplication
squares in degrees 2 and 3. For a regular pair x,y, compare xyv in both
orders, reduce modulo x and cancel y there. This makes the degree-two
map preserve xΓ₁. Cancelling x defines the degree-one map, and repeating
defines the degree-zero scalar. Generation by degree one propagates it
back to the top. A projector with zero scalar raises the J filtration,
so vanishes by nilpotence. For scalar one apply this to its complement.
Duality gives indecomposability of A^* as well.

Their respective top dimensions are 5632 and 46618. Thus they are
not isomorphic, even ignoring parity. Their dimension is the same:

    dim A = 5146·2^32 + (98-11+1) - 583 = 22101901704721.

[Exact controls](cross_cut.rs) recover this by computing every internal
degree of im d_3 from both ends of its Koszul strand, using integer
series division for the Hilbert function. All [33 matches](cross_cut.log)
use the same resolution premise. These are not physical rank replays.

## What a restriction would imply

Take finite strict candidates M and P with maps i:M -> N and j:P -> R
over the momentum germ, and pull back the cross form along i(p)
and j(-p). Suppose their vertex radicals W_M and W_P map into W_N
and W_R respectively. This last hypothesis is important: annihilating
a restricted image does not in general annihilate the full parent.

It is automatic for the ordinary first-symbol class if each restricted
radical has dimension 583. Indeed for a form on fields modulo gauge,
lift to the free field covers of minimal T presentations. The matrix
kills the incoming relation matrix, on either side. Taking the first
momentum terms, the constant form kills all coefficient images of
the first symbols because the relation matrices have zero constant.
The three gradients span 583 by hypothesis, so these are the radicals.
Naturality of b_1 under i,j carries them into the corresponding parent
symbols, which equal the parent radicals by the same argument.
A momentum reversal multiplies a first symbol by -1 without changing
its span. This reasoning requires an actual regular pairing on the
germs, not just assigned dimensions at zero.

Let B=M0/W_M and C=P0/W_P. The restricted pairing between C and B
is perfect by definition of the two radicals. In particular

    B --i_bar--> A --j_bar^*--> C^*

is an isomorphism as a composite, using the graded evaluation
identification. The inverse composite followed in the appropriate
order gives the retraction (j_bar^* i_bar)^(-1) j_bar^* of i_bar.
The image of C is charge stable by strictness of j. Its annihilator
is stable by the contragredient Ward identity. This is the kernel
of the retraction, which commutes with all the charges. Thus B
is a direct summand of A. Either B=C=0 or both induced maps are
isomorphisms. This is a conclusion, not an assumption of a projector
on either parent. In the nonzero case both original maps are onto
at the vertex by Nakayama for J, since the parent radicals lie in J².
They are onto over T by Nakayama again.

For ordinary positive Tor (98,11,1 and no higher) and a 583 radical
on each side, the zero alternative would give generic field rank
583-98+11-1 = 495. A charge with nonzero scalar square at generic
momentum gives an odd isomorphism of the two parities, impossible
in odd total dimension. In the other alternative both candidates
have the full parent fibre dimension 22101901705304. Their generic
ranks equal the parent ranks by the same Euler count. In particular
a restriction by **inclusions** must be the whole pair. More generally
the surjections have rank-zero kernel; isomorphism follows if the
source is T-torsion-free, not by generic rank alone.

## Scope

This excludes a smaller pair obtained by strict restriction with the
ordinary symbols, no extra radical and the inherited cross pairing.
It also explains why setting P=M with the same radical cannot give
a nonzero auxiliary self-pairing in this way: it would identify A
with A^*. The [neutral theorem](NEUTRAL.md) addresses self-pairings
without assuming this factorization.

A nonsplit subquotient on **opposite sides** is different: for any
proper nonzero charge submodule U of A, evaluation pairs U with the
quotient A^*/Ann(U), not necessarily with a submodule of A^*.
For example take U=JA, nonzero by the first layer. A section of the
dual quotient would split U off A, which was just ruled out.
This is an algebraic control, not a lift to a local 11D gauge system.
Different gauge symbols, independent non-inherited equations and
maps only up to homotopy are not decided. The 256 nonzero-null
waves, ordinary 583 origin and matched-image defect 329273 retain
their distinct meanings.
