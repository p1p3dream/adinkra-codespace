# A strict cross-pairing that does not identify equations with fields

This is an ambient test of [MARGINS](MARGINS.md), not a new kinetic operator on a single 117.
The comparison and completeness statements below are assumptions, not
a recomputation of the component complex.
Retain the premises of the
[finite comparison](../../../../adynkra-11d-finite-koszul-comparison-20260913.md)
and [graded resolution](../../../../adynkra-11d-pure-spinor-finite-comparison-20260912.md).
Write A_i=T tensor Gamma_i tensor exterior(theta) and D_i:A_i -> A_(i+1)
as in the [reference](../../p05_117_transverse_restriction_20261212/regular/strict_parent/README.md).
Suspend alternating terms to make D even, with alternating charge signs.

## Opposite modules

Use two distinct incoming presentations

    N(p)=coker D_2(p),   R(p)=coker D_4(-p)^st.

Here st means the graded dual map; the differential is even in these
conventions. On the dual take (Q_s phi)(a)=-(-1)^|phi| phi(Q_s a)
with the inner charge at -p. Transposition of the odd bracket contributes
a minus, cancelled by momentum reversal. Thus the strict brackets on
R have momentum p. The local cross form is

    R(-p) x N(p) -> k,     (phi,a) -> phi(D_3(p) a)

on fibres (over the base use the involution p -> -p). Both incoming
images vanish by D squared, and charge invariance follows from
intertwining. The two radicals on a fibre are dual degree-four and
ordinary degree-three cohomology respectively. At zero both have the
ordinary 583 spin types Sym^2 V + exterior^3 V + V tensor S (all
self-dual). After factoring them out this is the perfect
pairing of the image of D_3 with its dual. This would be a doubling
if both presentations were used as fields of an action. It is not a
self-pairing of either one.

## Infinite tail versus momentum Tor

The dual tail beginning at A_4^* has infinitely many terms. This
does **not** imply infinite Tor over the momentum ring. Over the local
ring split off unit pairs from the original free complex in increasing
degree. Each term is finite; each degree is affected by only adjacent
eliminations. The remaining ranks are the fibre cohomology dimensions
1,11,98,583,583,98,11,1, then zero by the resolution premise. In
particular all terms beyond seven are contractible tails. This
argument is about the whole complex, before cutting at degree four.

The finite comparison gives the ordinary minimal complex: project
the comparison map onto the remaining finite summands. Its reduction
is an isomorphism by the zero-momentum comparison, hence so is each
component by Nakayama. Dualizing reverses the finite block and the
unit pairs separately. Cutting the dual at degree four can retain
a free field from a cut unit pair; it cannot add positive Tor.
The transpose of the ordinary outgoing tower is precisely the
incoming gradient and form tower up to invertible constants. It is
exact in positive incoming positions: symmetric and spinor gradients
are injective over T, and the form part is the Koszul wedge complex
on the momentum variables. Thus the dual tail resolves R, and its
positive momentum Tor in order is 98,11,1 then zero, with the same
spin types. No charge transport through the minimal cancellation is
assumed. All charges stay on the original complexes.

Over the fraction field the ordinary kinetic symbol is exact modulo
gauge (non-null transverse metric, form and spinor equations). Thus
D_3 induces a perfect generic pairing. Both ranks are 5146 regular
units. But their origin tops over the charge order are Gamma_3 and
Gamma_4 dual, of dimensions 5632 and 46618. They cannot be identified
by an invertible local charge map. [Checks](opposite.log) include a
one-mode sign control, not a replacement for the geometric identities.

## Opposite asymmetry and a separate Koszul calculation

The third H-syzygy for N is free, so C=0 in the notation of NEUTRAL.
The opposite pair equation in MARGINS gives b_N=1, b_R=0 and the
shifted character C(R)=u^(-3) f. In particular the third syzygy for R
should have 512 charge classes at the second charge.

Here is an independent calculation. The third syzygy in the dual tail
is coker D_7^st by exactness, so its vertex fibre is the dual of
ker d_7 for d=lambda partial_theta. Its single-charge homology is
dual to that on ker d_7. In the full polynomial complex with
d+Q_z=(lambda+z) partial_theta, truncate at degree seven with ker d_7 at the top.
In the quotient by this truncation filter by total lambda plus theta
degree, so d preserves degree and Q_z lowers it. The leading d complex
is exact. More explicitly, use the following finite descent.
This inclusion is a quasi-isomorphism: any cycle of larger
highest lambda degree has d-closed leading term, removable by a d
primitive since d-homology vanishes above seven. Subtract the full
boundary and iterate. The same reduction applied to a primitive
of a truncated boundary reduces it into the truncated complex. The
quotient by the top kernel has only degrees zero to six, acyclic by
taking Q_z first (filter by lambda degree). Consequently the desired
dimension is the total Koszul homology of Gamma at -z. This uses
finite polynomials, not an interchange of an infinite product and
dualization.

Near a spinor of nonzero vacuum coordinate normalize that coordinate
to one. Triangular spin rotations eliminate degrees one and two:
use 1+C(v)P, then the exponential of a creation bivector. These are
invertible changes with the eliminated coordinates retained as smooth
parameters. The ideal is covariant. For the remaining spinor
1+tau_3+sigma_4+rho_5, the five creation equations and the parity
equation eliminate sigma and rho linearly; the five contraction
equations are the four-by-four Pfaffians of the five-by-five skew
matrix dual to tau. [All coefficients](slice.log) were checked with
one-term sign mutations. At the triple word one skew entry is a
unit, splitting off an invertible skew pair. The residual three
entries must vanish. With the six linear slots this is a regular
sequence of nine. Its Koszul Betti total is 512, as predicted.

At the Cartan point the skew matrix is zero. For completeness the
five Pfaffians have Betti numbers 1,5,5,1: take the signed Pfaffian
column, the skew matrix and the transposed row. The compositions
vanish by alternating expansion. Away from the vertex the same
invertible-pair split reduces this complex to the Koszul resolution
on the three residual entries plus unit pairs. Positive homology
would therefore have finite length. Over the regular local ring on
ten entries the first incoming map is injective; its cokernel has
depth at least nine and contains no finite-length submodule. This
kills the next homology, and the following cokernel has depth at least
eight, giving the same conclusion. All maps are minimal at zero.
Tensoring the six linear equations gives total 768. This is a real
example of the twelve-slot **syzygy** vacuum, not a smaller field
presentation or a self-pairing.

## The opposite presentation also has no local charge projector

At the vertex, dual theta is regular over the exterior charge algebra.
The first radical relations of R are Gamma_5 dual included in
S tensor Gamma_4 dual by dual multiplication. This inclusion is
injective because multiplication onto Gamma_5 is surjective. Any
even charge projector preserves these relations in the associated
graded. Transposing gives maps P_4 and P_5 with

    P_5(l u)= l P_4(u)   for every linear form l and u in Gamma_4.

Two regular linear forms x,y exist: the length-nine polynomial free
resolution in 32 variables gives depth at least 23 at the graded
maximal ideal by successive depth bounds; avoid the associated primes
twice over the infinite field. Comparing xyv in both orders gives
y P_4(xv)=x P_4(yv). Reduce modulo x, divide by x and cancel to obtain
P_3 with P_4(lv)=l P_3(v) for every l. Repeat down to degree zero.
The top map is scalar. An idempotent with zero top raises the exterior
radical filtration and is nilpotent, hence zero; apply this also to the
complement. A local summand with zero fibre vanishes by Nakayama.
This uses no equivariance of the projector beyond charge commutation.

The generic proper Casimir sector of the reference transports to the
dual generic sector via the cross form. Its intersection with R gives
a nonzero proper stable submodule (clear denominators). Thus this is
another **reducible but locally indecomposable** ambient module, not
strict irreducibility. Nothing here changes the matched 329273 defect
or treats all generic directions as nonzero-null waves.
