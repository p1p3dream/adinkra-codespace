# A finite polynomial constraint presentation for the smaller generic module

## The new operator

Let B(D,p) be the scalar obtained from the unique Spin(11) intertwiner
Sym^4_0 V -> Lambda^8 S, evaluated on STF(p^4), with Weyl-ordered D's.
The target copy is the bound 935-dimensional summand with highest seed ID5
in GRAVSEE1. It occurs with multiplicity one. Its restriction to Spin(10)
contains a unique scalar line. The nonzero vector STF(e^4) spans the source
scalar line. Therefore there is a unique normalization of this intertwiner
whose value at the reference unit momentum e is the constructed scalar
seed SCALP4S1. This fixes B without assuming unknown Clebsch coefficients.
It is a polynomial Lorentz scalar with eight D's and four momenta. The
full tensor coefficient table is specified by this normalized irreducible
intertwiner, not expanded component by component in this certificate.

The scalar seed is produced by four short-root lowerings from the bound
935 highest vector, followed by the D5 Casimir factors (C-20)(C-48).
Every positive long-root residual vanishes, and the result is nonzero.
The seed construction has 60,408 independently replayed lowering checks
and 323,520 highest-weight checks, with zero discrepancies.

## Complete two-eigenvalue test on the relevant charge sectors

At p=e the exact Clifford matrix of B commutes with q on every entry.
There are 3,140,062 independent packed/sequential matrix checks. On each
q=+3 and q=-3 sector, dimension 4,368, its eigenvalue on the bound 672
highest module is -5,280. On the complement it is 960.

The complement value is first obtained from the trace, then validated by
the full matrix identity
(B+5280 I)(B-960 I)=0
on both sectors, with 134,880 exact product checks. No assumption about
the complement's irreducibility is needed. Distinct roots imply that
P=(960 I-B)/6240, restricted to q=+3 and q=-3 and zero elsewhere, is an
idempotent. Its numerator trace is 8,386,560, giving rank exactly 1,344.
The known two 672-dimensional eigenspaces exhaust its image.
This is a finite-momentum matrix projector, not a local superfield projector.

## Clear denominators to obtain a local constraint

Use the previously fixed scalar operator q and s=p^2. Define

G(q,s) = q^2 product_(m in {1,2,4,5,6,7,8}) (q^2-m^2 s),
N(D,p) = G(q,s) [B(D,p)-960 s^4].

This is polynomial. With momentum assigned twice the D weight, N has
weighted degree 48. At p=e, G vanishes on all charge sectors except
q=+3 and q=-3, where G=-2,395,008,000. Hence N has exactly the same
rank-1,344 image as P. The matrix commutation [B,q]=0 extends globally
by Lorentz covariance, homogeneity and density of the nonnull locus.
Under p=t e and the corresponding Clifford rescaling D~sqrt(t), B scales
as t^8=s^4 and q scales as t. Thus the displayed homogenization is exact.
No inverse p^2 occurs in the polynomial operator N.

## The repaired graviton obeys both constraints

Use the smaller regular lift from the preceding certificate:

U_+(T,p)=iota(T)+(5120/13) T(p,p)
 [Omega_20+2s Omega_24+3s^2 Omega_28+4s^3 Omega_32],

and use the opposite correction sign for U_-.
The earlier degree-30 operators satisfy M_+ U_+=0 and M_- U_-=0.

The new product gate checks H0(B-960), H5(B-960), and H10(B-960)
on the complete q=+3/-3 target columns in the bound input-major matrix
convention. Check counts are 188,672, 368,144 and 458,944, all zero.
The scalar repair vanishes on these two charge sectors, so these are also
the corrected products. Each reference vector generates its entire
54, 10 or 1 stabilizer summand, and N is a stabilizer scalar. This gives
all 65 ray identities. Covariance and homogeneity extend them to
N U_+=N U_-=0 globally, including null and zero momentum.

As a control, the old top-only repair fails this new constraint in
116,736 entries. The correction change is essential.

## Exact generic presentation

At nonnull momentum M_+ or M_- has rank one, supported in the even
q=+8/-8 sector. N has rank 1,344, supported in the odd q=+3/-3 sectors.
Their images are disjoint. In the regular Clifford module, the common
kernel therefore has dimension
65,536*(65,536-1-1,344) = 4,206,821,376.

The preceding all-65 generated-module certificate gives exactly this
same dimension for the SUSY orbit of U_+ or U_-. That orbit is contained
in the common kernel, since both even D constraints commute with Q.
Equal finite dimensions prove, at generic momentum,

SUSY-span(U_+) = ker M_+ intersect ker N,
SUSY-span(U_-) = ker M_- intersect ker N.

This supplies the previously missing additional polynomial constraint.
It is not an equality of fibers at every singular momentum, an analysis
of momentum torsion, a local direct-sum splitting, or an irreducibility
certificate. Null-momentum physical cohomology, a much smaller module,
and an off-shell supergravity formulation remain separate work.

## Validation

All three new families pass memcheck, synccheck, normal execution and
byte-identical replay. Scalar seed payload:
d43090ac2d0bbdebe513b932ed9ac53acbdb61694ac932244f959d0683aa212c.
Spectrum payload:
3458b4f558c1b1b3574b7c168b83446849e71e92f3c131cf2339564ab81c4d99.
Constraint-product payload:
de39385bc3d8307d703e2730a6857342f5d1739e38863f92b6f6cb43102b252e.
All numerical algebra runs on the GPU; compilation, orchestration,
artifact hashing and written proof assembly remain host work.
