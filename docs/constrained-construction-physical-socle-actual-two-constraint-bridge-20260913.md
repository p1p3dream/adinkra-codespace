# The physical socle lies in the actual two-constraint image construction

Analytic bridge to BOTH previously constructed ordinary-scalar source branches.
No new GPU calculation, full constraint matrix or source presentation is needed.
This is an exact generic-null DVR statement, not an equality with the old
Q-generated graviton lattice or with pointwise null constraint kernels.

## 1. Fix the actual source and prior support certificates

Use the original canonical D-polynomial operators, with their bound normalization,

    C_sigma=ker M_sigma intersect ker N_old,

where sigma is either sign. The degree30 M_sigma operators are the prior
rank1 constraints supported on q=+8/-8 at generic nonnull momentum. The second
constraint is exactly

    N_old=q² product_(j in {1,2,4,5,6,7,8})(q²-j²s)
           [B8(D,p)-960s⁴].

Here B8 is the normalized polynomial scalar from the935 intertwiner, with eight
D generators and four momenta. The defining global identities, generic images,
and normalization are in the
[two-constraint proof](adynkra-11d-smaller-graviton-two-constraint-proof-20260913.md)
and [its sealed receipt](../results/smaller_graviton_two_constraints_v1/sealed_report.json),
SHA256 ad555d0c2c5cd212ac8d52f57ad95a82abb58ab30bedf33982aa77b575d67b78.

The exact q=+3/-3 two-eigenvalue test gives B8 eigenvalues-5280 and960.
N_old's image is precisely the two672 modules, with D5 orthogonal highest
weights (3/2,3/2,3/2,3/2,+/-3/2). The complementary3696 modules are annihilated.
M_sigma's rank1 image lies in the repeated trivial D5 type at q=+8/-8.
These are actual generic operator-image facts, not just possible channels.

Additional bound references are the
[smaller graviton lift receipt](../results/smaller_global_graviton_lift_v1/sealed_report.json),
SHA256 78ad2b3503684571722086b1af5695d26a35f21a44146380450b113393389f4e,
and the [complete Fock inventory](../results/fock_little_group_scalar_spectrum_v2/validation_report.json),
SHA256 c5a5fa7f05e49d62ccb9df0889e710f08ae819083d1da6de84f2343bfadd7aec.

The source is localized and split using the SAME flat generic-null frame as
the physical socle proof. If it is transported to the physical Q convention,
the constraints are conjugated along with the source. Untransformed constraint
formulas are not silently applied after a charge/dilation change.

## 2. Constraints have no Morita1,16 or9 image channel

After active-Cl16 Morita reduction, the generic ambient module has the form
S_D tensor S_rad tensor S_rad*, with each physical S factor carrying
(44+84 | 128) under the common constant Spin9.
The constraints act on the first two factors, leaving the third dual factor.

For M_sigma, the first-two-factor image is a Spin10 singlet. Its reduced image
therefore has Spin9 character S_rad*. This contains none of1,16 or9.

For N_old, each D5 highest weight (3/2,3/2,3/2,3/2,+/-3/2) restricts to the
single B4 highest weight (3/2,3/2,3/2). Orthogonal interlacing forces all four
entries, so there is no hidden lower Spin9 summand. This representation is672.
Thus the reduced N_old image is contained in two copies of672 tensor S_rad*.

This tensor product contains none of the three required types:

- Scalar1 would require672 to occur in44+84+128, which it does not.
- For16, reciprocity would require672 in16 tensor44 or16 tensor84. Every
  weight of16 has l1 norm2; weights of44 and84 have l1 norms at most2 and3.
  Their tensor products have bounds4 and5, whereas the672 highest weight has
  l1 norm6. The remaining16 tensor128 possibility has integer weights, so it
  cannot contain the half-integer672.
- For9, only672 tensor128 has the correct central parity. Reciprocity would
  require672 in9 tensor128. The128 weights occur in9 tensor16 and have l1
  norm at most3; adding another9 gives bound4, again below6. The other pairs
  are excluded by integer/half-integer weight parity.

These elementary bounds avoid any uncomputed tensor-product decomposition.
They apply to the whole1,16 and9 isotypic spaces, not just selected vectors.

## 3. Generic zero becomes an exact integral identity

Both constraints are Spin9-equivariant operators over the fixed DVR O. The
constant1,16 and9 isotypic submodules are O-direct summands of the finite ambient
Morita module. The generic image calculation in section2 forces each constraint
to vanish on each entire isotypic submodule over Frac(O).

Their target is torsionfree over O. Therefore those restrictions already vanish
identically over O. No extra radical-degree homogeneity conjecture or finite set
of favorable evaluations is needed. Flat localization also commutes with the
polynomial source kernels, so these are elements of the ACTUAL localized C_sigma.

In particular the scalar preimage b belongs to both C_sigma branches. Every
endpoint-preimage c_a in the target16 and c_i in the target9 from the
[25-defect proof](constrained-construction-physical-source-25-defect-proof-20260913.md)
also belongs to both branches. Active inverse Morita transport preserves these
statements because the constraints commute with the active Q algebra.

Since C_sigma is Q-stable and Lorentz-stable, the exact defect vectors satisfy

    k_a=rho_a b-s c_a in C_sigma intersect ker F,
    k_i=j_i b-s c_i in C_sigma intersect ker F.

Thus the new factored source representative, not merely its image, obeys both
existing source constraints over this chart. This conclusion also covers the
new theta28 witness as part of that FULL factored representative; truncating to
its theta28 piece need not separately satisfy the constraints.

## 4. Lift the physical module to the constrained image fiber

Define the distinct image lattice

    M_Csigma=F(C_sigma) subset M=F(U_O).

The actual scalar generator m=F b belongs to M_Csigma. It remains nonzero in
its intrinsic fiber: if m were in s M_Csigma, it would be in sM, contradicting
the established primitive scalar class in M/sM.

Because all c_R belong to C_sigma, the outgoing identities are now

    rho_a m=s F c_a in s M_Csigma,
    j_i m=s F c_i in s M_Csigma.

The active-Cl16 orbit of [m] therefore gives a physical S_Csigma in
M_Csigma/sM_Csigma, killed by radical charges and null rotations. The inclusion
of image lattices induces a map of intrinsic fibers that sends this physical
submodule isomorphically to the previously established S in M/sM: it is a
nonzero map between the corresponding simple active-Cl16 modules.

This does NOT assert that the full map
M_Csigma/sM_Csigma -> M/sM is injective. It need not be; specialization kernels
are precisely why the carrier distinctions have been retained throughout.
Nor is equality M_Csigma=M required for this physical-submodule result.

## 5. What this bridge does and does not close

The actual two-constraint source gap is closed for the new physical module and
its25 defect families, in BOTH branches, over the split generic-null DVR.
It is stronger than working only in the full ordinary scalar and does not weaken
either constraint to evade an obstruction.

The old theorem equating C_sigma with the Q-span of the repaired graviton was
GENERIC at nonnull momentum. It did not identify their integral lattices or
singular fibers. This bridge must not be used to erase the already proved
exclusion of the unchanged transverse44 orbit in M/sM. The new b is a different
source representative, even though it belongs to the same polynomial kernel.

No claim is made here about the pointwise kernel of M_sigma(0),N_old(0), a global
polynomial metric-field lift, equality of whole constrained image fibers,
finite gauge-kernel generators, real compatibility of individual sign branches,
origin behavior, or off-shell irreducibility. Those remain distinct interfaces.
