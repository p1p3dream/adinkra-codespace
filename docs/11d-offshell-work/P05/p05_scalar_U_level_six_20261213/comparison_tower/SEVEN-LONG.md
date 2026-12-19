# First-jet constraints with arbitrary top multiplicities

Use the strict free deletion assumptions of [SEVEN-SUPPORT](SEVEN-SUPPORT.md).
This tests the discarded free quotient C before equations, not a general
gauge quotient. The inequalities below do not require a seven-type support.

## The spinor row

Use doubled heights, the indexed transpose, and the mixed first jet of
[TOP-FOUR](TOP-FOUR.md). At the highest first height m denote the
multiplicities of transverse types T_i = (3^i,1^(4-i)) by t_i.
Write s=t_0, z=t_1. Put c_j=sum(t_i, 1<=i<=j). One height down let
u_j count G_j, the exterior j-blades, and h_j count H_j, the hook
(4,2^(j-1),0^(4-j)). Let

    L0 = max(0,2s-u0),
    Lj = max(0,2s-u_j,2s+2c_j-u_j-h_j),   j=1,...,4.

By the minuscule rule **all** feeders of G_j are T_0 through T_j,
each once per copy. There can be other feeders of H_j. The G_j
to H_j gamma transfer has rank c_j on multiplicities: the S=T_0
part is absent at H_j. For T_1,T_2 the positive squared norms
include 95040, 285120, 506880 in units 1/1920 at (1,1),(1,2),(2,2)
respectively in [the blade table](ten_top_blades.log).
For T_3,T_4 the [additional entries](ten_seven_loops.log) follow
from the two Casimir equations of TOP-FOUR with c(T_i)=9+i(10-i).
[Independent construction](ten_seven_loops.rs) removes all lower
Casimir eigenvalues on the right spinor times exterior i, checks
the remaining eigenvalue and the nine left gammas on one blade.
Signed permutations are transitive on blades of given size.
All five G4 self-transfers are nonzero (ordinary volume duality
on S; the other four numerators are 774144,435456,193536,48384).

A_j,B_j are the two first kernels **intersected** with S multiplicities
and their dual, dimensions a_j,b_j. Then a_j+b_j >= Lj: capacity
gives the plain bound and projecting away from S costs at most
h_j dimensions across the two kernels by hook orthogonality, as
in [FIVE-MIXED](FIVE-MIXED.md). This is not a splitting assumption.

For m>=11, b2=0 by [SPIN-SWAP](SPIN-SWAP.md), so L2<=s. On both
sides [THREE-KERNELS](../compensator/THREE-KERNELS.md) puts the
grade 2 and 3 kernels in the grade 0 kernel by the alternating
row, applied to transposed raising for the dual. They are disjoint:
the G1,G4 profiles with a constant appended have determinant 7
in [both frames](../minimal_tower/edge641/channels.log).
A1 and A2 are disjoint by [SPIN-HOLES](SPIN-HOLES.md), determinant
14 for G3,G4. These arguments use the whole-top return identity
before projection back to one line; unrelated top copies cannot
supply missing first projections.

* A2 + A3 is direct in A0, which annihilates B1.
* A1 + A2 is direct in Ann(B3): A1 annihilates B0 containing B3,
  and A2 annihilates B3 by the consecutive-blade transfer.

Adding gives **L1 + 2 L2 + L3 <= 2s**. Without L3 and without the
outer zero truncations this includes

    u1 + 2u2 >= 4s + max(0,2z-h1) + 2 max(0,2(z+t2)-h2).

Also L0+L1<=2s by the cross transfers and L0+L4<=2s by disjointness
on each side. The direct sum and cross transfer of TOP-FOUR give
L2+L3+L4<=2s and L3+2L4<=2s.

## Hook intersections

[The tight calculation](seven-local/TIGHT.md) extends to
[signed surpluses](seven-local/HOOK.md). For arbitrary additional
tops apply the latter proof with **pure Z intersections** at the four
hooks. Their combined kernel dimensions at j are at least 2z-h_j
by restricting the two first maps. Thus in that proof replace the
surpluses by h_j-z, retaining the positive hook-chain transfers on Z
from [the hook control](ten_hook_control.log). A pure Z line still
cannot miss all hooks and G4 by the unit charge of torus weight zero:
the Z maximum is 12 against 6,8,10 on G1,G2,G3.

At G4 keep the full kernels. In the proof's notation E now comprises
**every non-Z feeder** of G4, dimension s+c4-z. Only the pure Z
hook intersections constrain the Z components there. The quotient
pairing is still perfect by the five nonzero loops above; the other
spectators pair separately, not with Z. The same radical quotient
and telescoping proof therefore gives, with d=u4-s-c4,

    d >= 0,   d + (h1-z) + 2 sum(h_j-z, j=2,3,4) >= z.

## Seven-type ledger

Rust edition 2021, optimized with overflow checks. Each step is
necessary only. None treats a boundary ray as a positive support.

1. [Clauses](ten_seven_clauses.rs) agree in both orders on 737696
   of 606252889440 supports. The last [log line](ten_seven_clauses.log)
   records the SHA-256 of the scratch list, seven bytes per descending
   ID tuple in ascending tuple order. [Rank](ten_seven_rank.rs) takes
   that path and index modulo four. The four 184424-record shards,
   concatenated in index order, leave 13932. The common active normals
   of a two-face have rank five. Use all unsigned and signed branch
   checks of [FIVE-MIXED](FIVE-MIXED.md) before interpreting supports.
2. [Aperture](ten_seven_aperture.log) uses SIX-SINGLET, SIX-FACES
   and SIX-PLANE directly on the rank rays: 4361 cuts. No triple19
   conclusion was needed. The [integer search](ten_seven_prefix.rs)
   reached its 200000000-prefix limit. Count only its [1052 complete
   records](ten_seven_prefix.partial): 94 empty, 958 first witnesses
   for weaker constraints. No conclusion from the interruption.
3. The untruncated two-grade inequality above excludes 2857 more.
   The first development run incorrectly expected no prior witness
   at a plain cut even for mixed tops. [Continuation](ten_seven_extension.rs)
   retains its 443 emitted records, not the assertion. The
   [audit](ten_seven_audit.rs) takes the binary list, checks IDs and
   shard totals and reconstructs **every** price, rejecting all sign
   mutations. It reads the support inside brackets, not digits in tags.
   [Result](ten_seven_check.log): 108 earlier weak witnesses removed;
   the capped support is excluded analytically by x77+x45<=0.
4. [Fan](ten_seven_fan.rs) intersects the remaining 6620 cones with
   all the displayed inequalities. Its [ledger](ten_seven_fan.log)
   uses same for inherited rays and narrow for replacement rays.
   [Independent dual](ten_seven_dual.rs) regenerates prices from
   explicit coordinates. For each cut, its [certificate](ten_seven_dual.log)
   is a list of (zero-based price index, positive multiplier). The
   first seven prices are the coordinate units. The sum is nonpositive
   on every original rank ray but includes a strictly positive coordinate
   of any full support. No trust in the new facet enumeration is needed
   for these 3155 exclusions. For the other **3465**, the verifier
   checks price signs and joint coordinate coverage, not existence.
   No result from the independent all-pairs mixed job enters this count.

The strict free deletion problem remains open. No change to the 256
nonzero-null states, ordinary origin cohomology 583, matched-image
defect 329273, or the +2 component versus -4 raw normalization.
