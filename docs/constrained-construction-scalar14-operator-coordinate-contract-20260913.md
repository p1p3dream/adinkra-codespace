# Scalar14 operator recovery: exact coordinate contract

September13,2026. Analytic circuit and prerequisites, not a GPU result.
Purpose: the outgoing-action/equation-kernel test on the FULL-U rank120
image fiber. Its direct physical quotient has already been excluded by
the regular-source head argument. No equality with the saturated lattice
or with a restricted-source image is assumed.

## 1. Fixed null frame and Clifford convention

Use the original canonical gamma and primitive-scalar fixtures:

- results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin
  (SQPGATE1, including the11264 signed-short gamma entries);
- results/primitive_degree16_scalar_v1/device.json.bin (OMEGA161,
  807980 basis masks and coefficients,747372 nonzero);
- the exact active word convention in cuda/scalar_120_null_symbol_v3.cu.

Canonical vector indices1 and6 are v1,w1, with metric pairing1/2.
Set p(s)=v1+s w1, so p(s)^2=s. Let r_a=D_a and t_a=D_(16+a), a=0..15.
Write c_a=(-1)^popcount(a&5). Then the frame has

    B(t_a,t_b)=-c_a delta_(a+b,15),
    B(r_a,r_b)=s c_a delta_(a+b,15),    B(r_a,t_b)=0.

The t block is already joined to Gamma1 in the null120 receipt. The
Gamma6/r block must also be checked against all bound gamma entries
before a new producer accepts the frame. Analytically Gamma1 removes
the leading spinor bit with coefficient1 and Gamma6 inserts it with
coefficient1, so their C contractions have these opposite signs.

D is LEFT Clifford multiplication. Q_d X=-alpha(X)d is graded RIGHT
multiplication with its displayed sign. Some older null explanatory
prose uses an opposite-algebra description. The producer must retain
the present convention, not silently exchange source and dual actions.

## 2. Minimal active and radical matrices at s=1

Let g_a be null120::act(a) on the256 states0..255. Its eight annihilators
carry coefficient2[-c_a], and the complementary creators coefficient1.
Let Pi|u>=(-1)^popcount(u)|u>. These are nonorthonormal Fock coordinates.

For the radical Clifford factor choose g'_a=Pi g_a. Then
{g'_a,g'_b}=2c_a delta_(a+b,15), with the same Spin(9) representation as
the active g matrices. The reversal of the quadratic form cancels the
sign in their bivectors. An actual intertwiner to the physical44+84|128
basis is still required; character equality alone does not supply it.

Use ordered tensor coordinates

    T(i,j,k) in S_D tensor S_r tensor S_r*,

where i is the active-D Fock index, j the radical minimal-module row,
and k its DUAL column index. The last two factors represent End(S_r).
The active-Q Morita factor has been removed with its graded convention.

At s=1 the left32-generator representation on the first two factors is

    t_a = g_a tensor I,
    r_a = Pi tensor (Pi g_a).

It gives exactly the preceding Clifford form, not just an isomorphic
abstract algebra. The resulting Spin(9) action and physical-basis join
must be checked in this same ordering.

## 3. Actual q and primitive A coordinate evaluations

The invariant quadratic symbol is

    q=-(1/2) sum_a c_a r_a t_(15-a).

Therefore on a tensor T,

 (qT)(i,j,k)=-(1/2) sum_a c_a
     (Pi g_(15-a))_(i,i') (Pi g_a)_(j,j') T(i',j',k).

For each original scalar mask, R is its lower16-bit radical mask and Tm
its upper16-bit active mask, both of size8 whenever the coefficient x
is nonzero. Define W_g(mask) as the normalized Weyl product in increasing
generator order, using the already exhaustively checked null120 word
circuit. Then

 (AT)(i,j,k)=(1/256) sum_(R,Tm) x[R,Tm]
       W_g(Tm)_(i,i') W_g(R)_(j,j') T(i',j',k).

All original primitive coefficients occur with their bound normalization.
The eight Pi factors give sign(-1)^28=+1; collecting the eight radical
and eight active factors also gives+1. There is no guessed primitive
scalar eigenvalue or unjoined field-to-operator replacement here.

Every W_g is a signed partial permutation. Thus one output coordinate
of A applied to one invariant tensor uses747372 scalar gathers from
that tensor's evaluator. It does not require materializing16m-dimensional
vectors, much less an ambient matrix. Invariance of A and a complete,
independent14-scalar basis justify recovery from14 pivot coordinates.
Without that invariant-basis certificate a pivot fit is not sufficient.

## 4. Recover exact s dependence through PBW degree

Let N be exterior degree on the radical Chevalley-symbol factor.
Under its s=1 identification with End(S_r), the Clifford sandwich gives

    N(X)=8X-(1/2) sum_a g'_a Pi X Pi (g')^a
        =8X+(1/2) sum_a c_a g_a X g_(15-a).

Here the raised radical index uses B_r^{-1}; the second identity uses
g'_a=Pi g_a. In tensor coordinates,

 (NT)(i,j,k)=8T(i,j,k)+(1/2) sum_a c_a
       (g_a)_(j,j') (g_(15-a))_(k',k) T(i,j',k').

The final matrix acts on the DUAL index with the displayed orientation.
It is not a second left multiplication. This formula follows from
sum_a g'_a alpha(X)(g')^a=(16-2k)X on a degree-k Weyl symbol.

For the integral regular radical realization,

    r_a(s)=epsilon_a+s iota_(B_r(1),a).

It follows exactly that q(s)=q0+s q1, with

    q0=(q(1)+[N,q(1)])/2,
    q1=(q(1)-[N,q(1)])/2.

Write A(s)=sum_(j=0..8) s^j A_j. Its coefficients obey
[N,A_j]=(8-2j)A_j, and their sum is A(1). The eigenspace projectors for
ad_N recover each A_j from A(1). Equivalently diagonalize N with its
integral PBW eigenvalues and use, for output degree k and input degree l,

    A(s)_(k,l)=s^((8+l-k)/2) A(1)_(k,l).

Only integer exponents0..8 are allowed. Off-pattern entries must vanish
exactly. This is a Chevalley-symbol scaling theorem, not interpolation.
One can verify it after adjoining t with t^2=s:
C_t=t^(-N), q(s)=t C_t q(1) C_t^-1 and
A(s)=t^8 C_t A(1) C_t^-1. The identities descend as polynomial identities.

Finally

    Fhat(s)=660 E6(q(s),s)-135135 H(q(s),s) A(s),

with E6 and H exactly as in the bound mass-shell certificate. Equivalently
its degree blocks satisfy

    Fhat(s)_(k,l)=s^(8+(l-k)/2) Fhat(1)_(k,l).

The full polynomial expression, not only its rank, must agree. Modulo s^9
suffices for the image-fiber calculation by the proved0..8 inclusion bound.
No inverse power of s is permitted in the image-lattice generators.

## 5. Small block and remaining gates

Spin(10)-to-Spin(9) branching gives the following14-dimensional scalar
inventory at s=1: q=-6,...,-1,+1,...,+6 each has multiplicity1, while
q=0 has multiplicity2. The two zero types come from660->44 and8085->84;
|q|1..6 come respectively from2640->128,4312->84,3696->128,770->44,
560->128 and120->84. This is a useful independent spectral control.
It does not determine the integral lattice or replace the A matrix.
The selected generic Fhat image has scalar multiplicity1.

Before the coordinate operator gate may launch:

1. Finish the independently owned14 invariant-tensor basis certificate.
2. Supply an exact physical-to-Fock256 intertwiner, with the third factor
   transformed dually, or certify the invariant tensors directly in the
   displayed Fock coordinates. No such intertwiner was found in null120
   or the existing NULLQH01/NULLSUS1 payloads.
3. Certify14 independent evaluation coordinates and implement their exact
   tensor evaluator, retaining all normalization denominators.
4. Check both null-frame gamma blocks, q scales, the D-left/Q-right rules,
   and the N left/right sandwich convention independently.
5. Recover q14,A14,N14, prove their full compressed identities, and only
   then compute the actual image lattice modulo s^9. Outgoing scalar to
   spinor16 and vector9 actions are separate later blocks.

The physical-basis join can itself be bounded: transport the known16
physical active charges to the canonical Clifford metric, find a common
vacuum for eight annihilators, generate the256 creation-word columns,
and verify all16 intertwining equations plus a two-sided inverse. This
is a convention join, not a replay of physical closure.

No GPU job has been launched under this contract. No scalar submodule,
field equation, global resolution, or irreducibility is claimed.

## 6. Smallest primitive gate: one amplitude, not all of A14

After q14 is certified with one-dimensional eigenspaces w+ and w- of
q=+6 and-6, bind the existing global identities {q,A}=0 and A²=660² on
|q|6. They imply

    A w+=a w-,       A w-=(660²/a) w+.

The exact nonzero amplitude a is determined by one coordinate evaluation
of the original primitive coefficient sum, divided by a nonzero coordinate
of w-. Replay an independent coordinate and retain a changed-sign control.
These are characteristic-zero equalities with explicit denominators.
Invariance and the one-dimensional destination eigenspace justify using
one amplitude; without those proofs a coordinate match is not enough.

All other A channels are annihilated in Fhat by the saved E6/H support
identities. At s=1,

    Fhat=87178291200 (A+660 I) P_(|q|6).

Thus the entire needed Fhat14(1) follows from this two-dimensional block.
No full A14 evaluation is required. The exact N grading then recovers the
polynomial jets by Section4.

Moreover A leaves the third/dual tensor index k fixed. For the amplitude
evaluation at k=k0, materialize only the65536 entries w+(i,j,k0), not a
16m-dimensional tensor. This slice can be formed by contracting the
physical invariant tensor with the joined third basis vector and applying
the two remaining256-dimensional basis changes. The747372 primitive terms
then gather from one small slice. A second coordinate at the same k0 can
reuse it; an independent k requires at most another such slice.

This operator compression is separate from the outgoing radical/socle
calculation. Certifying Fhat14 does not itself produce its physical kernel.
