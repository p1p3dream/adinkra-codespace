# Two-constraint scalar source: bounded survival gate

## Fixed construction and evidence

Use the ordinary scalar module with Q=partial-B theta, D=partial+B theta,
{D,Q}=0. The previously proved constraints are even polynomials in D:

    M_pm=q(q²-4s)(q²-16s)(q²-36s)
         [4095 Omega(D)/256 +/- 8 product_(m=1,3,5,7)(q²-m²s)],
    N=q² product_(m=1,2,4,5,6,7,8)(q²-m²s) [B8(D,p)-960s⁴].

B8 is the normalized 935 intertwiner into Lambda8 S already specified in
the second-constraint proof. It is not a new expanded coefficient table.
The global polynomial graviton lifts are

    U_pm(T)=iota(T) +/- (5120/13) T(p,p)
       [Omega20+2s Omega24+3s² Omega28+4s³ Omega32].

M_pm U_pm=0 and N U_pm=0 are prior global identities. Because both
constraints are even D-polynomials, each kernel is Q-stable. We use those
proved identities, not a fresh replay of enormous constraint matrices.
Their common kernel equals the generated orbit at generic momentum only.
The present gate requires containment, not generic equality.

Pinned prior seals:

- smaller_global_graviton_lift_v1:
  78ad2b3503684571722086b1af5695d26a35f21a44146380450b113393389f4e
- smaller_graviton_two_constraints_v1:
  ad555d0c2c5cd212ac8d52f57ad95a82abb58ab30bedf33982aa77b575d67b78
- constrained_source_descendant560_v1:
  42ed2fd3ac1c3206fa257adec1837b874f98aab3297aac6996e3f8c75adadfcb

Direct source arrays are SCPGRAV1 in
results/scalar_polynomial_graviton_descendants_v1/device.json.bin:
the unchanged h0,h5,h10 at degree16, weights (4,0,0,0,0),
(2,0,0,0,0), and zero. The exact row arrays are H310QD01 in
results/constrained_source_descendant560_v1/normal.json.bin and H310AN01
in results/constrained_scalar_hook31000_anchor_v1/normal.json.bin.
These are source-state arrays and extraction covectors in the previously
matched convention, not a raw identification with physical field columns.

## Required convention join

The old source ray has B_C(a,31-a)=m_a=-c_a chi_a. The physical e10
charge transport already gives B'=2i B_C. Do not discard this factor.
Let c=1+i and T_c f(theta)=f(c theta). Then

    Q'=c T_c Q_old T_c^-1,
    D'=c T_c D_old T_c^-1,
    U'_pm=c^-16 T_c U_pm,
    M'_pm=T_c M_pm T_c^-1, N'=T_c N T_c^-1.

These are constant Gaussian conjugations, not momentum denominators.
The leading theta16 component remains exactly h_T. Higher lift components
are multiplied by c^(k-16), with factors -4,16,-64,256 at k=20,24,28,32.
The source constraints being tested are these transported constraints,
not the untransformed formulas silently reused with B'. The existing
vector/spin physical join pins the reference point to physical e10.
A tiny complete complementary-pair calculation checks the conjugation
orientation, charge factor, {D',Q'}=0 and {Q',Q'}=-2B'. The inherited
exterior bridge supplies cross-pair Koszul signs and tensor-product extension.

## Actual restriction, not further ambient generation

The first560 extraction row is the combined row

    r560=(theta0 wedge u45 + 2i partial31 u45)/8279040,

supported at theta13 and theta11 respectively. The bosonic row is
r45=u45/8279040 at theta12. No independent normalization is allowed.
For each of the three saved graviton fixtures, test all ordered DISTINCT
three-charge or four-charge words whose weights allow a contraction:

    r560 Q'_a Q'_b Q'_c U'_pm
      = (r560 at theta13) partial_a partial_b partial_c h_T,
    r45 Q'_a Q'_b Q'_c Q'_d U'_pm
      = r45 partial_a partial_b partial_c partial_d h_T.

Indices are a<b<c<d and operators act rightmost first. This is exact by
degree: fewer than four charges cannot bring theta16 to theta12; three
charges reach theta13 only by three derivatives; theta11 and every repair
term are inaccessible. The relative theta13/theta11 coefficient is retained
in the bound input. Its theta11 contribution is structurally zero in this
gate, not deleted or independently renormalized.

Use a row-oriented sum and an independent source-oriented sum, exact signed
integer arithmetic with an absolute-sum overflow bound. Enumerate and sort
charge words on device. Reverse the first two derivatives as a sign control. Independently recompute
the source-oriented sum with one deterministically chosen contributing source
coordinate deleted. Require the exact predicted change and nonzero sensitivity
for every weight-compatible word, including when the original sum cancels.
Freeze all direct input and producer hashes before four-mode validation.
The report may pass implementation checks with every contraction zero.

## Interpretation and stopping rule

Any nonzero three-charge result proves the previously constructed560 row is
nonzero on the actual transported two-constraint source, in BOTH sign branches.
A nonzero four-charge result gives the corresponding45 witness. The stable
Spin(10) kernel and prior highest-weight check then certify the channel in
the restricted row image. The 560 and45 refer to this nonnull little group.
No additional source constraints, physical gauge descent, full target SUSY
join, irreducibility, or singular-fiber equality is proved.

A zero result means only these three fixtures and these first word lengths
failed to give a witness. It is not a zero restriction theorem. Stop and
report it, rather than falling back to an ambient-survival claim.
