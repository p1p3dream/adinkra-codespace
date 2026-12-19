# Neither polynomial volume kernel loses the ordinary punctured wave

Use the actual incoming N of [OPPOSITE](OPPOSITE.md), **not** a
single isotype and not an equation quotient. This supplies a second
reducibility test independent of the large deletion construction.
The [gauge jump](GAUGE-JUMP.md) is 88. Its proof only uses the
linear bracket projected onto height m, not m-1: at n=0 the error
can reach height 7 but the top is 8.

Let z be the spin centre -1, w the antisymmetric 32-charge volume,
and a² the nonzero constant in w² = a² (p²)^16. Work in the split
characteristic-zero setting. In the usual rational Clifford frame
this constant is already a square: the volume sign is
(-1)^(32 times 31 / 2) = +1, the nondegenerate alternating spin
pairing has square determinant, and the slash determinant is
(p²)^16 by the two equal eigenspaces. A change of charge basis
changes the constant by a square. Write

    B± = z w ± a (p²)^8,      N± = ker B± .

The sign argument in [INVISIBLE117](INVISIBLE117.md) and the
gauge jump prove both N± have strictly intermediate generic rank.
Each is saturated and B± B∓=0. Each has a fibre inclusion away from
the vertex by torsion-freeness of the quotient and the orbit
argument in [ACTUAL117](ACTUAL117.md). Equivalently use a DVR at
the generic null prime and transport along the orbit.

## Why both null restrictions work

At nonzero null momentum the 16 radical charges Y span the
radical space and the complementary 16 active charges are
nondegenerate. The specialization of w is a nonzero constant
times the product of all Y followed by the active volume. The
latter is invertible.

The specialized N is projective over the fibre charge algebra:
as in [WAVE3](WAVE3.md), the positive incoming resolution splits
there, since it is a finite exact resolution by free terms over
a Frobenius algebra. On a free term the image of the product of
all Y equals the joint kernel of the Y, by an exterior PBW basis.
Taking a direct summand preserves this identity. The ordinary
wave lies in this joint kernel: it is stable under all charges
and simple for the active algebra, so the nilpotent ideal generated
by the Y acts as zero. Thus on the null fibre

    ordinary wave ⊂ im(z w) = im(B± at null) ⊂ fibre of N∓ .

Here z also preserves the joint kernel. The last containment
uses the factorization of the **opposite** polynomial operator
through the integral kernel before base change. It does not
exchange kernel and base change. In particular two subfamilies
disjoint generically can share the entire wave on this fibre.

Restrict the old d into A⁴ to either subfamily, retaining all
incoming gauges on its preimage in A³. At every nonzero momentum
this is an actual subspace after gauge. Off the cone the kernel
is zero; on it the kernel is exactly the old 256. The first
normal followed by projection to the old equation cokernel agrees
with the original first normal by differentiating the inclusion:
the derivative of the lift contributes an old equation image.
In particular the physical normal remains injective. There is no
assertion that the unused equation rows are independent, that the
raw vertex is preserved, or that there is a kinetic form on one
kernel. For a polynomial T-split restriction preserving even the
ordinary vertex use [GLOBAL731](GLOBAL731.md) instead.
