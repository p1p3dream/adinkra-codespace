# Exact sl2 control for the scalar14 q/N compression

Independent analytic audit of the pinned three-factor operator formulas.
No GPU computation is launched by this note. It does not determine the
primitive A sign or construct the image-fiber socle.

## 1. Three-factor Clifford calculation, including signs

Let g_a act on the active Fock256, with

    {g_a,g_b}=2h_ab I,       Pi g_a=-g_a Pi,       Pi²=I.

Here h_ab=-c_a delta_(a+b,15), c_a=(-1)^popcount(a&5), so h^-1 has the
same complementary-pair entries. Let x_a,y_a,z_a be g_a on the first,
second and transpose/dual third factor respectively. The z_a=g_a^T also
satisfy the same Clifford anticommutators. Operators on distinct ordinary
tensor factors commute; the displayed Pi factors already implement the
required graded conventions.

The pinned coordinate circuit is exactly

    q = (1/2) sum h^ab (Pi x_a) tensor (Pi y_b) tensor I,
    B = N-8I = -(1/2) sum h^ab I tensor y_a tensor z_b.

These are the same signs as the saved -c and+c formulas, not a replacement
by three ungraded unit charge matrices. Define C=[q,B]. The identities

    [Pi y_a,y_b]=2h_ab Pi,
    {x_a,x_b}=2h_ab,
    {z_a,z_b}=2h_ab

give

    C=-(1/2) sum h^ab (Pi x_a) tensor Pi tensor z_b,
    [q,C]=B,
    [B,C]=-q.

For example [B,C] uses y_a Pi=-Pi y_a and the THIRD-factor Clifford
anticommutator, producing the negative q sign. The [q,C] calculation
uses the FIRST-factor anticommutator and produces B, not-B. This pins the
normalization independently of any computed eigenvalue fit.

Consequently

    [q,[q,N]]=N-8I,
    [N,[N,q]]=q.

Set

    E=q-C=2q0,       F=q+C=2q1,

where q0=(q+[N,q])/2 and q1=(q-[N,q])/2. Then

    [B,E]=E,       [B,F]=-F,       [E,F]=2B,
    [q0,q1]=(N-8I)/2.

This is the standard finite-dimensional sl2 algebra with B=H/2. The
Casimir q²+B²-C² is j(j+1) on spin j. These full operator identities
hold before restricting to the14 Spin9 scalar invariants.

## 2. The complete scalar14 representation is spin6 plus a singleton

The separately bound full inventory gives q eigenvalues-6,...,6, each
once, with one extra zero. Over characteristic zero sl2 modules are
semisimple, and q=(E+F)/2 is conjugate to B. Therefore that spectrum forces

    scalar14 = spin6 (dimension13) direct_sum spin0 (dimension1).

It follows that N has degrees2,3,...,14, each once, with degree8 twice.
The Casimir has eigenvalue42 on the13-dimensional block and0 on the
singleton. The singleton satisfies q=0 and N=8.

These are exact independent controls on compressed q/N, not an excuse to
replace their actual joined coordinate action by an arbitrary isomorphic
14-dimensional model. The Clifford formulas, scalar basis, physical/Fock
join and pivot interpolation still have to bind the matrices.

A rational ladder can now replace generic14 diagonalization: isolate the
Casimir42 block, select its degree2 line, apply E through degree14, and
retain the separate singleton. Standard E/F coefficients and the12-step
termination supply independent controls. Every ladder scale remains bound
when reconstructing the original invariant-basis coordinates.

## 3. The primitive gate can be one sign with canonical normalization

Let P=(-1)^N on the scalar space. Since q shifts degree by one,
Pq=-qP. Since the primitive A has eight radical factors, it preserves N
parity: AP=PA. Bind the saved identities Aq=-qA and A²=660² on the
|q|6 sector.

Choose any exact nonzero q=+6 vector w+, and DEFINE w-=P w+. This fixes
the relative scale of the one-dimensional q=-6 line. The preceding
identities imply

    A w+=a w-,       A w-=a w+,
    a²=660².

Thus a=+660 or-660 over the characteristic-zero field. An actual primitive
coefficient evaluation must decide this sign. Spectra and sl2 alone cannot.
Use at least one independent output coordinate and a sign mutation control
in addition to the defining coordinate. Every747372 primitive coefficient
and the1/256 scale remain part of that evaluation.

The saved formula

    Fhat(1)=87178291200 (A+660I) P_(|q|6)

then selects P-even parity if a=+660 and P-odd parity if a=-660. Its rank
is one, and its singleton component is zero. No full A14 matrix is needed.

## 4. Conditional scalar image content

In the spin6 module, a q=+6 eigenvector and the dual q=+6 covector have
nonzero components at every N degree2 through14. This follows directly
from the standard sl2 highest-weight polynomial realization or its finite
ladder recurrence. Projecting onto one N parity therefore gives:

- a=+660: output maximum degree14, input minimum degree2;
- a=-660: output maximum degree13, input minimum degree3.

For the polynomial scaling

    Fhat(s)_(k,l)=s^[8+(l-k)/2] Fhat(1)_(k,l),

the exact scalar image content exponent is respectively2 or3. This is a
conditional inference, not yet a measured primitive sign or image lattice.
The constant rank-one coefficient scales must still be retained to export
an actual generator and its integral preimage. Neither parity permits
dividing away its s content and then calling the saturation generator an
image-module generator.

## 5. Smaller exact coordinate gate

The now-even J maps Fock coordinates to physical representatives. Let the
sealed physical ordinary invariant Gram be G=G2/2, with G^-1=I18/18, and
J^-1=Ninv/192. First convert trilinear functional values to tensor
components using the fixed BBB+ and BFF- super-evaluation signs. For the
vector-vector-covector circuit,

    T_F=(J^-1 tensor J^-1 tensor J^T)
          (G^-1 tensor G^-1 tensor I) C_tensor.

Equivalently define U=J^-1 G^-1. A coordinate T(i,j,k) is the trilinear
formula evaluated on the physical vectors U's row i, U's row j and J's
column k, with the declared typed sign. Its common denominator is
(192*18)^2 before any explicitly recorded constant cancellation. There
is no need to materialize14 tensors of dimension16m.

Choose14 independent evaluation coordinates and prove their14-by14 value
matrix invertible exactly. At each pivot, q or N requires only the pinned
16 signed-permutation gathers plus N's8I term. Since q and N preserve the
Spin9 invariant space and that space is exactly the certified14-dimensional
span, solving these pivot systems determines their complete restricted
operators. Additional disjoint-coordinate checks are valuable independent
controls; the rigorous completeness argument is invariance plus the full
basis plus pivot invertibility, not sampling alone.

Require exact brackets above, the independent q spectrum, N's stated
degree multiplicities, and parity support. Those controls catch misplaced
third-factor transpose, omitted Pi, wrong relative tensor signs and most
normalization errors. They do not replace the actual coordinate gate or
the primitive sign test. Freeze all denominator and accumulator bounds;
no unchecked integer-overflow or modular-zero claim is permitted.

## 6. Smaller physical-covariant circuit and3/5/6 blocks

The owner proposes to retain covariant physical coefficients for q/N rather
than transform all tensor coordinates to Fock. This is valid conjugation,
provided the mixed-variance and graded signs are retained. The even join
gives

    J g_a J^-1=Pi_phys sum_alpha R2'_(alpha,16+a) Q_alpha /2.

Check the complete active charge-label contraction

    sum_a c_a R2'_(alpha,16+a) R2'_(beta,31-a)
       =2 delta_(alpha,beta)

for active physical indices0 through15. The saved physical Q convention
has {Q_alpha,Q_beta}=4 delta_(alpha,beta), with the denominator6 retained
in the fermion-from-boson arrow. Then the mixed-variance operators are

    q_phys=-(1/4) sum Q_alpha tensor Q_alpha tensor I,
    N_phys=8I+(1/4) sum I tensor Pi Q_alpha tensor (Pi Q_alpha)^T.

Conjugating by G on the FIRST TWO indices, and by identity on the third,
gives the covariant coefficient circuit

    q_C=-(1/4) sum (G Q_alpha G^-1)_1 (G Q_alpha G^-1)_2,
    N_C=8I+(1/4) sum (G Pi Q_alpha G^-1)_2 (Pi Q_alpha)^T_3.

The third transpose is the exact right-multiplication coordinate action.
It is not an inferred adjoint, and no unproved Q-adjoint form is used.
The BBB+/BFF- tensor-evaluation convention must be applied consistently.

q leaves the THIRD physical field type fixed. N leaves the FIRST type
fixed. The complete scalar space therefore splits into3/5/6-sized blocks
for each operator, but with different groupings of the14 basis tensors.
The pinned branching gives the sharper independent spectra:

| Fixed type | Dimension | q, fixing third type | N, fixing first type |
|---|---:|---|---|
| h44 | 3 | -4,0,4 | 4,8,12 |
| A84 | 5 | -6,-2,0,2,6 | 2,6,8,10,14 |
| psi128 | 6 | -5,-3,-1,1,3,5 | 3,5,7,9,11,13 |

Thus only70 matrix positions per operator are eligible, rather than196.
The remaining126 entries are structural zeros. Recovering these blocks
from typed pivots is enough once full invariant completeness is bound.
This avoids both full16m tensors and a generic14-dimensional eigensolve,
while retaining the exact physical-to-covariant coordinate interpretation.

## 7. Parity and primitive slice need no full third-factor transform

The PBW parity operator has the direct coordinate formula

    P=(-1)^N=I tensor Pi tensor Pi

on mixed-variance tensors; the third Pi is its ordinary diagonal transpose.
G commutes with Pi, so the same formula holds in the physical covariant
coefficient circuit. The P-even scalar subspace has dimension8 (seven
spin6 weights plus the singleton); P-odd has dimension6. This is another
independent parity check requiring no spectral construction of P.

q=+/-6 occurs only in the block with THIRD physical type A84. For the
single primitive sign measurement, A acts as identity on that third
factor. It is therefore legitimate to use HYBRID coordinates
Fock tensor Fock tensor physical-dual, fixing one physical A84 index k.
The only required64k slice is

    X_k=U C_tensor[:,:,k] U^T,       U=J^-1 G^-1.

There is no need to sum J columns over the third index or transform the
whole trilinear tensor. On this slice P is simply second-factor parity.
An independent nonzero output coordinate and the full invariant/eigenline
premises still justify the amplitude/sign test. This coordinate shortcut
does not change A, its original coefficient normalization, or the image
carrier.

## 8. Read-only producer audit before launch

Reviewed cuda/constrained_construction_scalar14_qn_v1.cu directly with its
owner. The six physical coefficient lengths, two-entry independent
embeddings,18/9 projector divisions, typed permutations, BBB/BFF signs,
Gram conjugation denominator216, and right third-factor transpose are
consistent with the frozen formulas. The one-dimensional typed pivots and
three2-by2 AFF inversions reconstruct the exact complete basis. The1568
operator-coordinate comparisons include42 additional coordinates besides
the14 pivots.

The initial implementation lacked some pre-product overflow checks after
raw operator evaluation. The owner added guards for pivot numerators and
denominators, replay dot products, shifts and Casimir traces. The reviewed
updated paths guard these products before arithmetic, fail closed on bound
failure, use rational content reduction and make no modular-zero claim.
The header offsets match the sealed join ABI and the scalar14 producer's
Data/Result payload layout. Output uses the fifth argument and rejects
aliases with all four inputs for both report and payload.

No mathematical/index defect was found in this bounded updated circuit.
This is source review, not a claimed successful run. Final acceptance still
requires the bound four-mode receipt. Direct parity checks and the sharper
per-type spectral checks above are recommended independent controls; the
exact global sl2/Casimir identities already suffice for the claimed
spin6-plus-singleton representation once the actual compression passes.
