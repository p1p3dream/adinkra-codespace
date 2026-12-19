# Twenty-five exact field-lift defect families

Analytic finite-relation certificate in the fixed null-frame DVR. No full
source presentation, new GPU solve or strict source splitting is claimed.
The carrier is the FULL ordinary scalar image, with F=Fhat/c and
c=115075344384000. All constant normalization factors are retained.

## 1. Source representative and intrinsic physical image

The sealed reduced scalar preimage is

    b[6,7,10,11,12,13]=(288,-144,-48,8,48,-8),    N b=3b.

Its actual image is F(s)b=m(s), where

    F(s)=t^16 T^-1 F(1)T,       m(s)=t^19 T^-1u,
    t²=s,       T=t^N,          F(1)u=u.

The nonzero scalar class [m] generates the physical module S in M/sM.
The factor s³ in m is NOT removed. The exact inverse active-Morita map
converts h tensor b into the new literal source representative L_b(h),
and h tensor m into its image L_m(h). For the fixed bosonic h in the44,
this is the factored source whose theta28 coefficient is being separately
certified. The entire factored map, not only that coefficient, is used here.

## 2. Two universal degree2 preimage formulas

Let D2 be the N=2 projector and K the auxiliary sl2 Casimir. On the target16
high envelope define Pi7=(K-42)/14 and Pi6=(56-K)/14. Its two summands are
spin7 and spin6. The target9 high envelope is spin7 alone.

For each of the sixteen reduced radical generators rho_a and each of the
nine corrected null rotations j_i, set

    z_a=rho_a(1)u,       z_i=j_i(1)u,
    c_a=D2[(512/9)Pi7+2048Pi6]z_a,
    c_i=(512/9)D2 z_i.

These are constant rational vectors with N degree2. They are not obtained
by applying the projector to rho_a(1)b or j_i(1)b without an intervening F.
The correct identity is

    z_R=R(1)u=F(1)R(1)b.

R(1)b need not belong to the even |q|=6 image, so omitting F(1) from that
alternative expression would invalidate the endpoint-inverse argument.

The exact overlap constants9/512 and1/2048 and the bound target inventories
are proved in the [socle projector proof](constrained-construction-outgoing-socle-projector-proof-20260913.md).
They imply F(1)c_R=z_R without assuming that primitive A commutes with the
auxiliary Casimir. Together with the actual weight1 operator laws this gives

    R(s)m(s)=s F(s)c_R

for ALL sixteen rho_a and ALL nine j_i. This is an exact polynomial identity
over the chart, stronger than a truncated jet equality.

## 3. Explicit source-kernel defects

Commutation of F with rho_a and j_i now yields

    k_a(s)=rho_a(s)b-s c_a in ker F,
    k_i(s)=j_i(s)b-s c_i in ker F.

These are the promised25 factored relation families. Since b has degree3,
rho_a(s)b and j_i(s)b have only an N4 term plus s times an N2 term. Each
k_R therefore has this same finite profile. No expansion of the ambient
source or of the entire kernel is required to specify or prove them.

At s=0 the representative defects are kernel elements. They need not be
zero as ordinary source vectors. In particular, this is covariance modulo
kernel plus mass shell, not a strict invariant source section.

## 4. Graded inverse Morita transport and physical h signs

For a multiplicity tensor a tensor r and a physical state h of parity |h|,
the inverse Morita formula with S first is

    I_h(a tensor r)=(-1)^(|a||h|) a y_h^T tensor r,
    y_h=C_F J^-1 h.

The actual right-Q pairing satisfies -A_a^T C_F=C_F A_a for A_a=Pi g_a.
The proof and all bosonic convention factors are in the
[independent new-preimage audit](constrained-construction-new-graviton-preimage-independent-audit-20260913.md).

In this convention the full radical action is Pi_h tensor rho_a, whereas
the corrected null rotation is I_h tensor j_i. Therefore the actual source
relations for a fixed homogeneous physical state are

    Q_rad,a L_b(h)-s(-1)^|h| I_h(c_a)
        =(-1)^|h| I_h(k_a) in ker F,

    Jtilde_i L_b(h)-s I_h(c_i)
        =I_h(k_i) in ker F.

For the chosen bosonic h the additional radical sign is+1. A later odd
field requires both the inverse-Morita sign and this radical-action sign;
its explicit coefficient map must not be inferred from a bosonic numerical
witness. These are exact factorized identities for the declared conventions.

Raw null rotations differ by the already pinned mixed inner term
T_J=-(1/2)g^ab Q_active,a R_b. Since the radical relation is known and ker F
is Q-stable, the raw-J defect is obtained by adding the corresponding finite
active-Q combinations of the radical defects. Thus raw and corrected
rotations agree on the physical quotient. No new active-active correction
is introduced in the fixed frame.

## 5. The extension category, not an invented source section

Write U0=U_O/sU_O and N=M/sM. The map

    Fbar:U0 -> N,       [x] -> [F x]

is onto. It is NOT the map F(s=0) into the ambient specialized target, whose
image is smaller. Because M has no s-torsion, its kernel is

    G0=(ker F)/s(ker F)

with the natural injection into U0. Let E=Fbar^-1(S). Then there is an
actual null-SUSY/little-group equivariant exact sequence

    0 -> G0 -> E -> S -> 0.

The source representatives above are lifts into E. Their25 finite defects
are explicit elements of the gauge kernel, modulo the displayed s terms.
They give useful local-frame relation data without pretending to generate
all of E or G0. Additional generators and relations would be needed for a
complete finite gauge/prepotential presentation.

There is a structural obstruction to a STRICT full-null-SUSY/Spin9 section
S->U0. The regular null Clifford module has radical socle at radical degree16.
After active-Cl16 Morita reduction this socle has Spin9 character

    S_D tensor Lambda^16(radical)=S_D,
    S_D=(44+84 | 128).

It has no Spin9 scalar. Therefore Hom_even(S,U0)=0. A nonzero section of
the displayed extension would be such a map and is impossible. This does
not obstruct the quotient E/G0=S. It explains why representatives close
modulo kernel rather than as a standalone source submodule.

A Levi/active-Clifford section exists in the chosen split frame by reductive
semisimplicity and is explicitly supplied by b. A full H=Spin9 semidirect
null-rotation section is not guaranteed by that fact, because H is not
reductive. An off-shell SUSY section is still stronger and is not constructed.

## 6. Scope

This is a finite FACTORED defect certificate for the new local-frame physical
representatives. It establishes neither that they are global polynomial
Lorentz metric lifts nor that they lie in the older C_sigma constraints.
It does not supply a full gauge kernel, its syzygies, engineering homogeneity,
origin behavior or an off-shell irreducible source. The positive physical
image module and the exclusion of the old unchanged transverse44 orbit
remain simultaneously valid.
