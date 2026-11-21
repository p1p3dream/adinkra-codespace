# Unchanged transverse44: full Q-orbit exclusion in the image fiber

Independent analytic audit. No GPU run or enumeration of Q words is needed.
This strengthens the earlier parity-only retention result for the FIXED
literal transverse44 source. It does not exclude corrected sources or other
lattices, and does not retract the physical socle theorem.

## 1. Exact degree bridge, with the actual Q sign

Let Theta_top be the product of all32 theta coordinates and define

    H(e_i1 wedge ... wedge e_ik)=partial_i1 ... partial_ik Theta_top.

The canonical anticommutation relations and theta_beta Theta_top=0 give

    partial_alpha H=H epsilon_alpha,
    theta_beta H=H iota_beta.

Consequently D_theta=partial+B theta corresponds under H to
D_left=epsilon+iota_B. Applying a Weyl-antisymmetrized D word to the top
therefore gives its PURE complementary theta monomial. Symmetric B
contractions cancel under antisymmetrization. Ordered Clifford products
need not have this property, which is why it matters that N is the
Weyl/Chevalley exterior degree rather than an ordered-word length.

Pin the Q convention explicitly. Actual theta Q=partial-B theta maps under
H to +alpha(X)d, while the saved regular model uses

    Q_saved X=-alpha(X)d.

Here alpha is TOTAL Clifford parity. The exact bridge for this saved sign
is Phi=H composed with alpha. Since alpha anticommutes with the odd right
Q action, Phi intertwines Q_saved with actual theta Q. It sends D_left to
-D_theta. This leaves F, q and A unchanged because each has even D degree.
N commutes with alpha. Thus the bridge is exact for every operator used in
this argument, without silently changing physical charge signs.

For the fixed transverse44 lift, J_sigma(h)=iota(h): both tr h and T(p,p)
vanish. Its theta degree is16 and its first Cartan weight is0, hence it has
exactly8 radical and8 active theta coordinates. This is the bound embedding
argument in the [retention audit](constrained-construction-graviton-retention-parity-audit-20260913.md).
Under Phi inverse it has a constant Weyl symbol b_h with

    N b_h=8 b_h.

Its total Weyl degree is16, so the parity twist alpha fixes b_h itself.
There are NO momentum-dependent degree corrections to this preimage.

## 2. Homogeneous form of every Q word

Set s=t² and T=t^N. Every active Q has degree weight0, while an actual
radical Q satisfies

    Q_rad(s)=t T^-1 Q_rad(1) T.

This holds for the saved -epsilon+s*iota action and its preceding active
parity. Therefore a word W containing r radical Q letters and arbitrarily
many active Q letters obeys

    W(s)b_h=t^(8+r) T^-1 x,       x=W(1)b_h.

No reordering, independence assumption or omission of Clifford contraction
terms is used. Products telescope through the same T. Repeated radical
letters and their s-valued anticommutators are included automatically.
The total radical parity of x is (-1)^r because b_h is even.

## 3. Project onto the complete physical-type multiplicity

Use the fixed integral active-Cl16 Morita reduction, followed by the
Spin9 invariant projection in its multiplicity module. Both commute with N
and are constant in s in the fixed frame. Equivalently, retain all active
matrix-unit coefficients and project each reduced coefficient onto the
scalar invariant space. Active matrix units are polynomials in active Q,
so allowing arbitrary active words already includes these coefficient tests.

The scalar projection is complete for detecting the physical active-Cl16
module S=(44+84 | 128). It is not a selected output cell or an ordinary
Spin9 scalar projection in the unreduced full field space. Characteristic
zero makes the reductive Spin9 projection exact.

The actual normalized image operator is

    F(s)=t^16 T^-1 F(1)T,
    F_scalar(1)=u v/16,
    u[12,13]=(12,1),       v[12,13]=(1,4).

Its primitive scalar image generator is

    m(s)=t^19 T^-1 u,

not its saturation generator m/s³. The joined covector v is supported only
at odd N degrees3,5,7,9,11,13. These facts are bound by the
[scalar image-generator seal](../results/constrained_construction_scalar14_image_generator_v1/sealed_report.json),
SHA256 71db30337cadbae2b8eabab378de025dce2308b84f70cbd1dcbb67f8de22e658.

For any of the active coefficients of x, let pi x be its reduced scalar
projection and lambda=v(pi x)/16. Since the full F preserves Spin9 and
commutes with the active action, the complete scalar projection is

    pi[F(s)W(s)b_h]
       =t^(24+r) T^-1 u * lambda
       =t^(5+r) lambda * m(s).

If r is even, pi x has even N parity and lambda=0 exactly.
If r is odd, r>=1 and

    t^(5+r)=s^((5+r)/2),       (5+r)/2>=3.

Thus EVERY Q word has scalar image in s³ times the scalar image lattice.
The statements include zero lambda and all relative charge normalizations.
Multiplying words by arbitrary coefficients in the DVR cannot decrease
this lower bound. The apparent t extension disappears in every nonzero
formula, whose exponent is even and nonnegative.

## 4. Consequence for the actual Q-stable image orbit

Let V be the O-linear Q-stable span in M of all F J_sigma(h), h in the
fixed transverse44, and let Vbar be its IMAGE in M/sM. The preceding result
proves that Vbar has zero reduced scalar component. In particular it cannot
contain the unique nonzero scalar class [m]. The physical S submodule has
that scalar as its active-Morita generator, so

    Vbar does not contain S.

Since Vbar is Q- and Spin9-stable and S is simple, their intersection is
zero. This excludes the whole32-charge orbit of the unchanged transverse44
inside the existing image fiber, not merely its active16-charge orbit or a
finite set of descendants.

The image Vbar must NOT be replaced by the intrinsic fiber V/sV without a
new argument. Their difference can contain specialization-kernel classes,
just as M/sM differs from the old pointwise image. A saturated or rescaled
orbit lattice is also a different construction. Division by s³ is not
allowed in this unchanged integral orbit test.

## 5. What remains open

The positive physical submodule theorem remains unchanged. This result
only says it is not generated in M/sM by the already fixed literal
transverse44 input. Odd-parity or lower-degree corrected lifts, a new
source/extraction map, or a different integral lattice require their own
membership and physical-normalization checks. It is not a theorem about
all scalar parents, all corrected graviton embeddings, global equations,
or off-shell irreducibility.
