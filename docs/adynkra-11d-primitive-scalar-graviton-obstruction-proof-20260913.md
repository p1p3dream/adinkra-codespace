# The pure primitive scalar constraint has no undressed graviton lift

## Statement and scope

Let Omega(D) be the particular nonzero homogeneous degree16 primitive
scalar operator constructed in the bound receipts. It has a genuine,
large non-null kernel. Nevertheless there is no formal solution

  Omega(D(t e0)) U_h(t)=0,  U_h(t)=h+O(t),

for the recorded primitive degree16 graviton highest vector h. In
particular this pure constraint cannot retain arbitrary independent
undressed65-dimensional graviton data. The result permits all positive
momentum corrections and all theta degrees, not just the raw h tested
previously. It does not exclude mixtures with other scalar operators,
derivative-dressed data, gauge subquotients, compensators or other parents.

## Exact spectral witness

On the complete65536-dimensional minimal Clifford module, q is diagonal
with eigenvalues-8,...,8. The already certified42260-dimensional kernel of
Omega has the following q-eigenspace dimensions:

  q: -8 -7 -6  -5   -4   -3   -2    -1  0    1    2    3    4   5 6  7 8
  n:  0 16  0 560 1050 4368 3696 11440 0 11440 3696 4368 1050 560 0 16 0

All3140062 matrix coordinates are checked. The operator anticommutes with
q, the exported kernel basis is q-homogeneous, and it has no support at
q=0,+/-6,+/-8. In particular the nonzero polynomial

  R(q,s)=product_(m in {1,2,3,4,5,7}) (q^2-m^2 s)

annihilates every kernel vector at s=1. This follows directly from the
complete coordinate support of the integer basis, not from eigenvalue
sampling. A separate direct product check also verifies that
q*product_(m=1..7)(q^2-m^2) annihilates the kernel while remaining nonzero
on the two extreme Fock states.

The basis is complete over Q by the earlier matching rank and integer
null-vector certificate. Matrix storage is input-major: its directly
exported N solves A N=0 for A=O^T, where O is the original column-action
matrix. The bound matrix-orientation note and full GPU join give an
involution J with OJ=JA and qJ=-Jq. Hence the original kernel basis is JN.
Because R is even in q, its vanishing on N transfers to JN. This convention
conversion is necessary before applying the regular-module comparison.
Through the bound exterior/regular-Clifford comparison, Omega acts by left
multiplication on the full matrix algebra.
Every column of a matrix in that kernel lies in the minimal-module kernel.
Therefore R(q,1) also annihilates the entire regular-module kernel.

## From one exact fiber to all formal corrections on the ray

Extend scalars to Q((sqrt(t))). Let S_t act on exterior polynomials by
substitution theta -> sqrt(t) theta. Then

  S_t^-1 D(t) S_t=sqrt(t) D(1),
  S_t^-1 Omega(D(t)) S_t=t^8 Omega(D(1)),
  S_t^-1 R(q(t),t^2) S_t=t^12 R(q(1),1).

The constant-matrix kernel statement survives this field extension.
Consequently any formal U_h(t) satisfying the Omega constraint also
satisfies R(q(t),t^2)U_h(t)=0. The identity holds back in the formal-series
module because its inclusion in the Laurent-series extension is injective.

Now use the previously proved momentum-independent projection Pi onto the
primitive middle Lefschetz component, followed by projection to Z=0.
It commutes with q(t), and q(t)Pi_0=0. The recorded h has a nonzero Pi_0
component, verified by the graviton chirality histogram. Thus

  0=Pi_0 R(q(t),t^2)U_h(t)
   =705600 t^12 Pi_0 U_h(t)

is impossible: at least one coordinate of Pi_0 U_h(t) has nonzero constant
term. A nonzero scalar polynomial cannot annihilate that formal series.
This rules out every correction, including the finite U18,...,U32 family.
There is no need to solve the larger repair system after this witness.

## Relation to the direct graviton images

The preceding raw-image test found nonzero images for descendants0 and10,
and a zero image for descendant5. Those facts alone did not exclude
higher-theta repair. The new annihilator argument is the additional step
that excludes regular undressed repair for the highest graviton datum.

The q-support payload is
bbe45eaf11dcf472e377e1c016fb56ad10b3be484b7f27ae9cd6ef649fc5bd6e.
All four GPU validation modes agree, with zero anticommutator, homogeneity
and annihilator residuals. Normal execution0.201 seconds. This is a bounded
negative result for the pure Omega constraint, not an irreducibility theorem.
