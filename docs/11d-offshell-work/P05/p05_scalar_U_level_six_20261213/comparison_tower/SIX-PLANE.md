# From six supports to one by first-derivative tests

Assume [FREE-DELETION](FREE-DELETION.md), characteristic zero. Continue
[SIX-FACES](SIX-FACES.md). Of the six remaining supports of size six,
five fail at every positive multiplicity. The last one is **not** a
construction. Larger supports are not tested here.

## Two mixed form supports

For 45,44,43,28,27 and either 8 or 18 see [the fixed-label
proof](six-local/forms43/DECISION.md). Its disjointness assertion
concerns forward multiplicities. With the same Z copy and the same
unit label, the universal grade-two Z projection lands inside the
universal grade-three image. Every forward grade-two line is short.
A shared multiplicity would violate injectivity even allowing the
16-dimensional additional output. The cycle count then needs 92b
where at most 54b are available.

## Three supports with 29

For 45,44,29,28,20 and one of 9,11,19, use the first three doubled
coordinates as in [THREE-FACE](THREE-FACE.md). Write A=3 of SL(3),
S=4 of Spin(5), E the t=x29 copies. The whole top at height 23 is
A x S x E. The lowering labels are A x S. Number the first input slots

    0,1,2    Sym^2 A x (1,5,10)
    3,4,5    Alt^2 A x (1,5,10)

where Alt^2 S=1+5, Sym^2 S=10. These are distinct and each has
multiplicity t. At 22 the capacity of 2 is t, and 3 and 4 together
have multiplicity 2t, even with package 19. [Join](ten_plane_join.rs)
checks these on every input column separately. Negative roots outside
the Levi lower height by at least two, so these two layers read
directly from the full character.

Let K_i in E be the first action kernels, D_i in E* the corresponding
kernels on the indexed dual. The two image dimensions on multiplicities
sum to at most capacity: raising after lowering vanishes on the top by
anticommutation. The differentiated transverse bracket pairs K_i and
D_j to zero on each nonzero gamma transfer i to j (THREE-FACE).
There is a loop at 2: symmetrize gamma(s) tensor s for invertible
gamma. The edge 3 to 4 and its reverse are nonzero: a transverse
gamma is traceless and self-adjoint for the symplectic form, taking
the invariant bivector, acting on one factor, to a nonzero primitive
bivector. This follows also from V=Alt^2_0 S. Thus
dim K_i + dim D_j <= t on those three ordered pairs. Capacity gives
the opposite inequality in sum. Hence

    D2 = Ann K2,    D3 = Ann K4,    D4 = Ann K3.

### Line tests, including spectators

Use a momentum component pairing the first two A axes. Normalize the
return F so {F(u),X(u)}=p(u,u) I, p(u,v)=(a wedge b)_01 Omega(s,r)
on labels u=a x s, v=b x r, Omega_01=Omega_23=1 (skew). F raises by
one, so kills the top. These are derivatives in a free module; modulo
the square of the momentum ideal the linear coordinates are independent
with coefficients in the vertex fibre. No grading on the quotient is
assumed. Set

    D(u,v)=X(u)F(v)+F(u)X(v)-p(u,v)I.

It is skew by the polarized bracket. On top, (D+p I)(u,v)z=F(u)X(v)z.
On the first layer, D(u,v)X(v)z=p(v,v)X(u)z-p(u,v)X(v)z, using
X(v)^2=0. With any linear functional g on that layer, write
L(u,z)=g X(u)z and B(u,v;w,z)=g D(u,v) X(w)z. Therefore

    B(u,v;w,z)+B(u,w;v,z)
        = 2p(v,w)L(u,z)-p(u,v)L(w,z)-p(u,w)L(v,z).

B is skew in the first pair and kills every first relation in the
last pair. No invariance of the first image under D is required.
These identities apply also on the indexed dual. All are linear
in arbitrary top inputs, so apply on any one line or specified
two-plane of multiplicities, even if other copies mix.

[Direct integer elimination](ten_plane_verify.rs) uses redundant
tensor generators. Internal missing labels 0,1,2,3 mean slots 3,4,2,5.
Tests 0 and 6 forbid missing 3 with 4 or with 5, using only the top
identity, functional at coordinate 8. Test 4 forbids missing 3 and 2:
5 is then present by test 6, so prescribe L=(a wedge b)_02 s_0 r_0.
Test 3 forbids missing 4 and 2: 3 is then present by test 0, so use
L=(a wedge b)_02 Omega(s,r). Such functionals exist by Schur and
extension from the image on that line. No absence of 0,1,5 is assumed.
Each elimination gives a nonzero integer contradiction, not an
inference from deficient modular rank.

### The two-plane contradiction

Thus K2,K3,K4 are pairwise disjoint, and so are their dual-side
counterparts. Each pair of kernel dimensions sums to at most t,
and by the annihilators at least t. All three equal t/2. Odd t is
impossible. Otherwise K2 is a graph between complementary K3,K4.
Choose nonzero a in K3, b in K4 with a+b in K2. Impose only the
three corresponding first relations. Direct test 5 prescribes the
slot 3 functional on b and zero on a, available since b is not in K3.
It gives 0 = -1 after row reduction.

Independently, subtract the particular solution
p(v,w)L(u,z)-p(u,w)L(v,z) from B. The difference is alternating in
u,v,w. Eliminating this unknown gives the [line table](ten_smalljet.log)
and [extra plane relations](ten_small_read.log). Positive top or
skew gain suffices for each exact missing mask: even one extra row
forbids an arbitrary top functional or a functional on the actual
first image. All six missing is impossible by unit-label injection.
For the plane, in indices 4i+s for both factors, adding 12 to the
second index on b, the first extra relation projects under wedge 02
times Omega to 4a+20b in K3. This would put b in K3. The [reader](ten_plane_join.log)
checks the projection and all 62 nontrivial proper masks.
Both constructions used checked i128 arithmetic with gcd row reductions;
the [checked builds](ten_plane_checked.log) match the original binaries.

## Residual support

45,44,28,27,19,18 remains. The [four-coordinate corner](six-local/mixed19/DECISION.md)
forces x19=x18=x45=x44, leaving three cone rays, not three solutions.
The measured dimensions of waves, origin cohomology and matched defect
are not counts of these support positions.
