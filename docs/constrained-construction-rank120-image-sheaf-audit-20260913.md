# Rank120 image-sheaf fiber: a genuinely different null construction

Read-only mathematical audit. No lattice or radical-action computation has
been performed by this note. The old pointwise-null no-go remains correct
in its stated category, but does not decide this image-sheaf fiber.

## 0. Superseding stopping theorem: no direct physical quotient

Before any compression launch, a stronger elementary obstruction was found.
The normalized even-D operator gives a Q-equivariant surjection

    U_O -> M_full=im Fhat120.

Right exactness of tensor product gives a surjection

    U_0 -> M_full/sM_full.

The full ordinary scalar U_0 is the regular null Clifford module. Any map to
the physical S kills the radical ideal and factors through its head, whose
active-Clifford Morita multiplicity is S*. Since S* contains no Spin(9)
scalar, Hom_(null-SUSY,Spin9)(U_0,S)=0. A surjective composition would detect
any nonzero map from M_full/sM_full to S. Therefore

    Hom_(null-SUSY,Spin9)(M_full/sM_full,S)=0.

This is independent of the lattice basis and Smith data. The two incoming
radical coefficients below CANNOT both vanish. No GPU compression or lattice
job was launched for this direct-quotient proposal. The unique even scalar
in the reduced character is an internal physical composition factor, not a
head factor. An equation kernel/subquotient can still expose it, just as the
known radical-pair construction first restricts the source to J^2.

The DVR, character and valuation arguments below remain useful for such a
subquotient question. Their earlier direct-quotient gate is superseded by
this stopping theorem. Replacing M_full by Fhat(C_plus/minus) is a different
lattice/source problem and is not identified with it without proof.

## 1. Use the actual DVR localization

Let R=k[p], s=p², and I=im Fhat120 inside the ordinary scalar target module.
Localize at the height-one prime(s), then complete if desired. This is a
DVR O with uniformizer s and residue field the function field of the null
divisor. Localization and completion are flat, so images commute with these
operations. The nonzero generic image rank is7864320=65536*120.

I_O is finite torsionfree over a DVR, hence free of that rank. Its fiber
I_O/sI_O consequently has dimension7864320. The old pointwise image has
dimension65536 and is a DIFFERENT object. The exact sequence is

    0 -> Tor_1(coker Fhat, O/(s)) -> I_O/sI_O
      -> im(Fhat mod s) -> 0.

The last map is induced by the inclusion I into the free target. One must
not discard its kernel. The pointwise top radical layer is only the final
quotient in this sequence, not the full image-module fiber.

An arbitrary one-parameter curve pullback does not automatically preserve
this image module. If used, its image lattice must either be identified by
a valid flat-base-change argument or labeled as an independently defined
curve-image construction. The DVR localization is the clean starting point.

Also distinguish I=Fhat(U) from I_C=Fhat(C_plus/minus). They have the same
generic image here, but equal generic rank is not equality of integral
lattices. The task must freeze which one is being constructed.

## 2. Common Spin(9) and graded character continuity

There is an explicit permissible frame. Choose a constant null vector ell
with p·ell a unit in O, and set

    n=ell/(p·ell), k=p-(s/2)n.

Then k²=n²=0, k·n=1, and p=k+(s/2)n. A faithfully flat split-frame extension
makes the transverse orthogonal9-plane and its Spin(9) group constant over
O. Such an extension does not lose image or nonzero information. Do not
replace it by a nonflat specialization of angular momentum coordinates.

The Q bilinear splits into a unit16-dimensional active block and an
s-times-unit16-dimensional block. Split the active Clifford algebra as
Mat256 over O, with the known graded physical spin module S:

    S_even=44+84, S_odd=128.

Exact Morita reduction of I_O gives a free module W of rank30720. It is
Hom_active(S,I_O), with the compensated Spin(9) action. Ordinary invariants
of an arbitrary Fock idempotent slice are not automatically those of W.

Over the generic field, the32-dimensional charge space restricts to two
Spin(9) spinors16. Its Clifford spin module therefore restricts to the graded
tensor product S tensor S. The generic120 multiplicity is an even Spin(10)
three-form and restricts as84+36. Thus

    character(W_generic) = character(S tensor(84+36)).

This is also the graded character of W/sW: weight summands of a free module
under the constant split reductive group have constant ranks. There is no
implicit parity reversal here. The saved Fock inventory has even Spin(9)
singlets in the q=+/-8 channels; the singlets of S tensor S are even, which
fixes the overall grading convention. The even120 multiplicity does not
introduce an additional reversal.

The argument proves a character, not an integral basis or action matrix.

## 3. One candidate physical line, not yet a quotient

In W_even=(44+84) tensor(84+36), the only scalar is the contraction in
84 tensor84, with multiplicity one. There is no odd scalar. Consequently
there is one even active-Clifford/Spin(9)-equivariant candidate map

    I_O/sI_O -> S,

up to scale. Its existence as a map for this reductive subalgebra does not
mean it intertwines all32 supercharges.

The sixteen radical charges act as odd operators rho_a on W/sW. For a
quotient functional ell:W/sW->k the required condition is

    ell rho_a = 0 for all a.

This is an INCOMING condition. The different equations rho_a v=0 test an
embedded physical submodule instead. They must not be interchanged by an
unproved positive-definite adjoint on the degenerate fiber.

There are two relevant odd16 copies:128 occurs once in16 tensor84 and once
in16 tensor36. Equivalently W_odd=128 tensor(84+36) has16 multiplicity two.
Thus the incoming obstruction has two reduced scalar coefficients after
all invariant pairings and lattice normalizations are fixed. Those two
numbers, not another pointwise image rank, are the appropriate first gate.

The unique even scalar does at least indicate a physical composition factor
under the active/reductive part. With the rational algebraic full null
stabilizer action and its nilpotent radical included, a composition-series
interpretation remains possible. It does not force that factor into the
head or socle, so it does not produce a direct quotient or projector.

## 4. Full null little group has another requirement

The stabilizer includes the nine null rotations, not only Spin(9). A physical
finite-helicity S has trivial null-rotation action. After radical-charge
descent is established, the candidate quotient must also annihilate these
null rotations. Their commutators with active charges are radical charges,
so this additional test is well-defined after the preceding radical gate.

As a Spin(9) screen, W_even has one vector9, coming from84 tensor36. Thus
one further reduced null-rotation coefficient can obstruct the physical
quotient. Its action must be derived from the actual equivariant lattice;
the common-Spin(9) character does not determine it. Passing two radical
coefficients alone must not be labeled full massless little-group descent.

Even a successful generic-null quotient is not a polynomial global complex
at every nonzero null momentum and the origin. The vector bundle/module
extension, gauge presentation, physical component comparison and origin
behavior remain separate claims.

## 5. Existing identity gives a genuine finite valuation bound

The already proved polynomial identity is

    Fhat² = C s^8 Fhat, C a nonzero constant.

Let L=(I_O tensor Frac(O)) intersect the free target, the saturation of I_O.
For x in L, generic-image membership gives Fhat x=C s^8 x. Therefore

    s^8 L subset I_O subset L.

All nonzero Smith exponents are between0 and8. This is a proved stopping
bound, not a guess based on a few zero jets. It does not provide the Smith
basis, and source restriction I_C would still have to be handled explicitly.
The same bound extends to I_C if L is first proved contained in the saturated
constraint kernel C, rather than inferred from equal generic dimensions.

This bound makes a small invariant-sector lattice test credible: determine
the saturated scalar line and the two incoming16 multiplicity directions,
with exact s-adic valuations through the bound and the actual radical action.
Do not compute the full7864320-dimensional Smith form. Reduction modulo a
fixed power must retain enough information to distinguish valuation8 from
zero; conventionally coefficients through s^8 require modulus s^9. Deriving
a quotient action may require additional precision and must have its own
bound, rather than silently using the same truncation for every division.

## Assessment after the stopping theorem

The image-sheaf fiber is genuinely different from the old pointwise End(S)
image, and the character and Smith bounds remain valid. Nevertheless a
DIRECT physical quotient of M_full/sM_full is impossible because it is a
quotient of the full regular scalar. Computing its two radical coefficients
just to rediscover that fact would be wasted work. No such run occurred.

A useful continuation must specify an equation kernel or a radical-filtration
subquotient of this fiber, or choose an actually constrained source lattice.
That is a new construction choice. The internal physical composition factor
may be useful there, but neither its location nor a polynomial global
physical comparison has been constructed by this audit.
