# A smaller global regular graviton lift and its exact generic SUSY orbit

## Result and scope

The top-only degree-30 lift generated the entire generic constraint kernel,
with Clifford multiplicity 65,535. The scalar-corrected lift below has
Clifford multiplicity exactly **64,191**, and hence generic SUSY orbit
dimension **4,206,821,376**. This is a proper generated submodule of the
previous 4,294,901,760-dimensional kernel, removing 88,080,384 dimensions.
It is still enormous. This is not irreducibility, an off-shell supergravity
formulation, a new Einstein equation, or a local direct-sum projector.

## Explicit polynomial lift

Use the previous normalization H = Sym^2_0 V, iota(v1^2)=h0,
e=z/sqrt(2), G(z,z)=2, s=G(p,p). Let L be the invariant alternating
spin pairing regarded as an exterior 2-form. Write Omega_(2j)=L^j/j!;
in the canonical sorted paired masks its coefficients are products of
(-1)^popcount(a & 21) for occupied pairs (a,31-a).

For the already bound degree-30 scalar constraints M_+ and M_-, define

U_+(T,p) = iota(T) + (5120/13) T(p,p)
  [Omega_20 + 2s Omega_24 + 3s^2 Omega_28 + 4s^3 Omega_32],

U_-(T,p) = iota(T) - (5120/13) T(p,p)
  [Omega_20 + 2s Omega_24 + 3s^2 Omega_28 + 4s^3 Omega_32].

Then M_+ U_+=0 and M_- U_-=0. There are no inverse momentum factors.
Each term has theta degree minus twice momentum degree equal to 16.
This is a data embedding into a constrained SUSY-invariant space, not a
SUSY intertwiner from a standalone graviton multiplet.

## Global identity from the complete ray test

The three bound reference graviton vectors are T0=v1^2, T5=2v1 z,
and T10=2z^2-4v5 v(-5). Their T(e,e) values are 0,0,4 and they generate
54+10+1 under the nonnull stabilizer Spin(10).

At p=e the scalar Omega_(2j) is diagonal in the bound Clifford basis.
Its value B_j(q) is the coefficient of t^j in
(1+t)^(8-q) (1-t)^(8+q). The producer independently checks this using
state-by-state signed-product DP and sequential paired Clifford action.
For j=10,12,14,16 the T10 correction coefficients are
(20480/13) times (1,2,3,4).

The resulting diagonal correction R(q) has R(8)=R(-8)=18,923,520.
The old top-only repair has exactly these same two values. The bound
M constraints are supported only on the q=+8 and q=-8 subspace, so their
residual is unchanged by substituting R for that top-only correction.
The h0 and h5 components are unchanged. Thus all three stabilizer
components satisfy the same exact constraint identities as before.
Lorentz covariance, homogeneity and the dense nonnull locus give the
global polynomial identity, including null and zero momentum.

## Exact rank of the scalar component

The new R vanishes on odd q except q=+7 and q=-7, which together have
32 states. The raw h10 matrix vanishes on the entire odd sector, checked
entry by entry. The corrected even block has modular rank 32,767.
Its exact upper bound is 32,767 because it annihilates the already bound
one-dimensional even constraint image. Thus its rank is exactly 32,767.
The odd block has rank 32, from its explicitly nonzero diagonal values.
The scalar component rank is therefore exactly 32,799, not merely a
modular estimate. This alone would not determine the full graviton orbit.

## Common odd kernel for all mixed graviton components

The 65,536-dimensional irreducible Clifford module has two distinguished
Fock states, 6015 and 11199, with doubled Spin(10) highest weights
(3,3,3,3,3) and (3,3,3,3,-3). Each weight occurs once. At its respective
q=+3 or q=-3, every positive-long-root target weight is absent. Thus
these states are genuine highest vectors. The exact D5 Weyl dimension
formula gives dimension 672 for each generated irreducible module.
Their distinct highest weights and opposite q values make their sum
direct, with dimension 1,344.

All ten mixed graviton components are constructed from the bound h5
using the canonical long-root lowering maps. Every component annihilates
both highest states by exact Clifford action. The calculation also checks
the transposed matrices on the complementary lowest states, establishing
the corresponding dual common-kernel statement. This avoids relying on
an implicit row-versus-column convention for the regular module.

If all operators H_a in a Lorentz-covariant vector family annihilate u,
then they also annihilate every Lie descendant of u: use
H_a J u = J H_a u - [J,H_a]u, and [J,H_a] is a linear combination of
operators in that same family. Hence the two whole 672-dimensional
modules, not just their highest states, are annihilated by all ten maps.

A specific nonnull mixed component, formed from the highest and lowest
vector components, has modular rank 31,424 and vanishes on the even
sector. The common 1,344-dimensional odd kernel gives the upper bound
32,768-1,344=31,424. Thus this rank is exact and the common odd kernel
is exhausted. All mixed-vector conclusions are independently certified
in both the forward and transposed conventions where needed.

## Full all-65 generated module

The uncorrected transverse h0 has no odd input or output support, checked
in the complete ray support screen. Spin(10) covariance extends this to
all 54 transverse components. The scalar component also annihilates the
two common odd modules because R vanishes at q=+3 and q=-3. Therefore
all 65 lifted graviton matrices share the 1,344-dimensional odd kernel,
as well as the one-dimensional even M image.

This bounds their joint matrix rank by 65,536-1,344-1=64,191.
The scalar component supplies 32,767 independent even directions, and
the tested mixed component supplies 31,424 independent odd directions.
Their sum gives the matching lower bound 64,191. The joint rank is exact.
As in the prior regular-Clifford argument, multiplying by N=65,536
converts this rank into the dimension of the generated graded SUSY ideal.
The common kernels are parity-stable, so the graded-action conventions
do not alter the span or this count.

## Other tested scalar profiles

The producer also constructs profiles retaining only absolute odd charge
1, 3 or 5. Their scalar component ranks are 55,647, 41,503 and 33,887.
Profiles retaining charge 1 or 5 still vanish at charge 3, so the same
all-65 rank 64,191 holds, for either sign branch. Retaining charge 3 instead
fills the common odd kernel and restores full all-65 rank 65,535.
These are bounded results for the explicitly constructed scalar profiles,
not optimization over the full four-scalar family or all 13 corrections.

## Validation and unresolved work

The scalar-profile v2 run checks 262,144 diagonal values, 169,133 paired
subset actions and 34,540,682 matrix entries across eleven variants.
The mixed-vector rank run checks 5,260,160 lowering coordinates and
11,979,400 independently assembled matrix entries. The all-ten common
kernel v2 run checks 23,795,840 independent action terms, with 154,080
nonzero terms cancelling, and 5,917,680 lowering coordinates. All pass
memcheck, synccheck, normal execution and byte-identical replay.

The transverse support screen's first solver version failed its independent
row-space check and is excluded. Its corrected version includes diagonal,
row-swap and zero-matrix calibrations, normalized-pivot checks and a full
1,330,520-row audit. Its bounded negative screens are not a rank-minimum
or universal nonexistence theorem.

The non-scalar corrections can change the mixed 10 and scalar branches.
Their complete source joins and a search for a much smaller generated
module remain open. An explicit additional polynomial constraint selecting
this new smaller module is also not yet constructed. No claim of local
splitting, off-shell closure or irreducibility follows from this certificate.
