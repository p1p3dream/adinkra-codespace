# Complete momentum-linear fermion-to-four-form supersymmetry chain block

September 12, 2026.

## Result and scope

This gives the eight momentum-linear F-to-G chain components on the
finite T=Q[p_0,...,p_10] physical resolutions, including the terminal
condition at source level8 where the target resolution has ended.
The level0 operator is exactly

    q0(Y)=-bar(epsilon) Gamma_(2) wedge (slash(p) Y),

with Y gamma-traceless. It is the suite63 physical parameter lift, not a
new map fitted at sample momenta. The two constant blocks were completed
in suites70 and71. This third block brings the explicit A1 inventory to
26 of36 sector/stage positions. The W-to-F block and all higher closure
coefficients remain. This is on-shell physical-module work, not an
off-shell auxiliary completion or unrestricted irreducibility theorem.

## Compact coefficients

Use the suite66 rotated source coordinates Y_I=S_I y_I, where S_I is
the ordered product of lower-index gamma matrices. At level i the
source has |I|=i+2. The target form J has degree4-i or4+i, within0..11,
with the degree4 summand counted once. Write

    (q_i y)_J = sum_(I,a) p_a W_i(J,I,a)
                       bar(epsilon) S_(J xor {a}) y_I.

All W_i are rational scalar coefficients. This formula gives every
charge and input-spinor column, not a finite selection of charges.
The numerators and their common denominators are exported explicitly.
Denominators are (45,810,5670,3780,3780,3780,13860,495); maximum absolute
normalized numerator is1323.

The GF/FG notation here distinguishes source and target, not inverse
maps. No assertion that q_GF and q_FG are mutual inverses is made.

## Bottom join and source projectors

Before common-GCD reduction, the bottom coefficients are

    W_0(J,I,a) = -sign_at(J,a) eta_a^(a notin J)
       * sum_(K subset J, |K|=2)
           (1-2 indicator(a in J without K)) P90_scalar(K,I) /90.

The GPU independently expands the original Gamma_(2) wedge slash(p)
expression using pinned gamma words and compares every one of6388800
output/input-form, momentum-axis, and spinor columns. Both output-spinor
location and exact coefficient must agree.

It also checks W0 P90=90 W0 and all level1 sums over the165 source
triple coordinates vanish. Thus W0=W0 Pi2 and W1=W1 Pi3. Consequently
composition with the projected differentials at the first two levels
reduces to composition with ordinary exterior contraction. These checks
justify using the simpler contraction formula below; they are not
assumed because individual basis vectors happened to work.

## Construction of the first lift

The residual q0 dF1 is a homogeneous quadratic four-form, with a
spinor-valued coefficient linear in the charge. Let E=p wedge,
D=i_(p sharp), H=sum_a i_a partial_(p_a), and
J=sum_a eta_a e_a wedge partial_(p_a). The source differential dG1 is
(E,D), so its Fischer construction is governed by K=EH+DJ on quadratic
four-forms.

A coefficient of p_a p_b in exterior mask L carries the Clifford factor
S_(L xor {a} xor {b}). Each parity mask is preserved by K. The scalar
blocks have dimensions36,39,15 for parity-mask sizes2,4,6, respectively.
There are21780 quadratic four-form monomials in total. This reduces the
first lift to small scalar blocks rather than a full spinor coefficient
solve.

Use the polynomial

    h(K)=(-K^3+30 K^2-305 K+1200 I)/1404.

The certificate does NOT claim this is an inverse on every quadratic
four-form. K has a kernel. Instead it computes the actual residual Y,
sets Z=1404 h(K)Y, and checks KZ=1404 Y on all3593700 scalar entries,
including every ambient input triple. Then (HZ,JZ)/1404 is the first
lift. All matrices and residuals are generated and multiplied on the
GPU using checked exact integer arithmetic.

For levels i>=2, the two target Koszul tails are separate. If a
quadratic residual has low form degree5-i, use H/(i+8); if it has high
form degree3+i, use J/(i+5). The code constructs these maps and then
verifies every final chain identity, rather than relying solely on an
abstract exactness argument. Denominators are reduced by GPU GCDs after
each level.

## Exhaustive polynomial verification

In rotated coordinates the ordinary fermion differential on source
form degree i+2 is (-1)^(i+1) Gamma^b times deletion of b. For each
quadratic monomial p_a p_b, the right side q_(i-1)dF_i has common factor

    bar(epsilon) S_(J xor {a} xor {b}).

Right multiplication by Gamma^b has scalar factor

    (-1)^(number of indices of L above b) eta_b^(b notin L)

on S_L. Every such Clifford-word reduction is checked for all2048
masks,11 axes, and32 spinor columns. The source residual is computed
with this factor, including both terms when a!=b and one when a=b.
The target side is computed with the actual sealed G4SEEDH1 differential,
not a separately assumed exterior sign. Exact cross multiplication
compares the two rational coefficients.

Numbers of complete formal quadratic coefficient checks at levels1..8:

    3593700,13656060,15764364,10397772,
    3615480,598950,39930,726.

The final726 checks impose q7 dF8=0, since G8=0. Source level9 imposes
no further condition because q8=q9=0. The equality is polynomial in all
11 momenta, not restricted to p^2=0 or to sampled momenta. Its physical
augmentation is the prescribed map on the on-shell module M.

The gamma-traceless source image checks number199650 and6897.
Doubling the left-hand side breaks12846075 baseline equalities.
All integer multiplication and potentially large accumulation are
checked for signed overflow; failure invalidates the result. The two
ordinary versions before and after optimization produce identical
payload SHA256:

    b57bb5a3e2e852b0cf5fde452e183917208db926911ec70792fb128bbc5555b2

The optimization forms K^2 once before K^3, batches the small scalar
blocks, aggregates diagnostic counts by warp, and reduces GCDs within
each warp before shared global updates. Mathematical coefficients never
move to the host for calculation. Host compilation, launch, serialization,
and hashing remain. All launched kernels are checked for zero shared
memory. Full memcheck, synccheck, and identical ordinary replay are
mandatory sealing gates.

## Payload and signs

FGCHAIN1 stores Stats, eight int64 denominators, eight target counts,
ten ambient source-form counts, target masks at stride627, source masks
at stride462, eight int64 W arrays at strides627 by462 by11, then the
Fischer block sizes, exterior masks, two monomial-axis arrays, K, and
its integer inverse-polynomial numerator. Only valid rows and columns
belong to the map; padding is zero. The sealed dependency manifest binds
the input rotations, source projector, target differential, all source
code, and the preceding certificate index.

These are ordinary chain-map components q_i. The total-parity A1
convention of suite69 uses (-1)^i q_i. Neither this sign adjustment nor
the existence of this block computes A2, A3, or A4.
