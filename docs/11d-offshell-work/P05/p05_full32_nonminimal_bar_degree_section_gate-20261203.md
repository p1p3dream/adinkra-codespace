# Finite polynomial sections: use subspaces of bounded barred degree, not count quotients

At a fixed nonzero null momentum let W be minimal fields modulo actual gauge, P its space of solutions, and U=W/P. The [fourth-power certificate](p05_full32_nonminimal_null_rotation_raw_lift-20261203.md) excludes any section formed from an ordinary raw gauge complement followed by multiplication by exp(r theta/2). It does not exclude arbitrary nonminimal polynomials.

For b≥0 let V_b be the image in the actual nonminimal field/gauge quotient of representatives with at most b powers of barred lambda. This is an increasing union of **submodules**: corrected rigid charges can multiply by r but not by barred lambda, and geometric null rotations preserve barred degree. At fixed ghost number and fixed b the holomorphic degree is also bounded; the exterior degrees are finite. Every polynomial section at fixed momentum lands in one V_b, since the source W is finite dimensional and only finitely many lifts of a basis are required. This is not the inverse system of quotients which discard high-count errors.

Membership of a proposed gauge difference in the full gauge image can be tested honestly at finite b. Its count-zero part must be ordinary minimal gauge. In positive nonminimal count, being closed is necessary and sufficient by the contraction h/N, and that primitive raises barred degree by at most one. In particular one must not restrict the gauge parameter to be bar-free when testing a bar-free field. This bound on primitives is not a bound on the degree of a possible section.

**First exact gate at b=0.** Let F^m be the restrictions of constant-coefficient ambient m-forms to the smooth barred cone. Relations among these constant forms do not involve the independent minimal variables. On bar-free representatives Q acts by d_min, coefficient by coefficient. At r-degree zero the field quotient is W. At every positive r-degree the full gauge image kills precisely the d_min-closed vectors, hence that slot of V_0 is U tensor F^m. In particular F¹ has all 32 labels: a constant covector vanishing on all barred tangent spaces vanishes on all radial vectors and the cone spans the spin representation.

The minimal projection is the identity on the W slot. Write a proposed section through r-degree one as \(s(w)=w+\sum_j r_j T^j w+\cdots\) with r on the left and odd \(T^j:W\to U\). For each corrected charge, equality in the actual quotient forces
\[
  T^j S_i^W+S_i^U T^j=\tfrac12\delta_i{}^j\,\pi_U.
\]
Geometric covariance additionally requires \(\sum_j r_j T^j\) to intertwine each little-group generator. All T vary, not merely those coming from a raw choice of representatives. This is a finite linear feasibility problem in a genuinely larger sector than the excluded construction. A rank obstruction here would exclude V_0 only; passing it would still require the equations at higher r-degree. The existence of polynomial solutions for arbitrary b remains open.
