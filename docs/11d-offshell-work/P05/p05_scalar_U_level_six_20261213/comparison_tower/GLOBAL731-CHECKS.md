# Checks on the deletion and its raw gauge realization

This supplements the unchanged [construction](GLOBAL731.md). The
independent hand review is bound to its SHA-256
16217eb49ba7cf38cc357732c4b19f2450c1515607744adf55fcacd95f6b3a1b.
It reports no error and suggests the following clarifications.

1. The overall D2 suspension sign does not enter the cancellation.
   Both irreducible types of the height-two source are absent in L.
   It is important that the gauge relation use **left** products,
   not a right product substituted into the same matrix formula.
2. At one frame, after stripping, identify the output as
   F* tensor (F')* tensor L. The image on the top read is exactly

       { sum_j l_j* tensor v* tensor l_j : v* in (F')* },

   with dual bases on L and its dual embedded in F*. There is
   one freely variable v*, not a separate one per j. The transpose
   generates the stripped dual image under Spin(10). Project this
   generating Spin(9) space to each isotype tau tensor D_tau.
   Equivalently consider the induced map D_tau* to Hom_Spin(9)
   of the generating space into tau. It is injective, since a
   functional killing the generators kills their entire orbit.
3. The two-raise assertion is proved in [WHOLE19](WHOLE19.md):
   a vector is orthogonal to all second and deeper descendants
   when killed by all double raises. The compact metric can be
   chosen orthogonally across lengths. Spin(11) preserves the
   grading, and the different k in each family have distinct
   lengths; the second family is counted modulo the first.
4. The large minor exists by these representation-theoretic bounds
   on the actual image. Neither reader builds that minor. The
   second reader does not even import the package inventory.
5. On the radical socle of the free charge module the nine null
   translations act as zero. In PBW order every such vector already
   contains all sixteen Y's and the action replaces one X by another
   Y. The assertion does not hold on an arbitrary quotient by
   the same proof. This is why constant rank of the embedding at
   null is needed before using the extreme R read on the wave.
6. The mixed dual lift is the separate height-one argument in
   [MIXED](MIXED.md). The strict field restriction below does not
   require choosing a lift of that map to a free equation cover.

## Raw fields and actual gauge, without equations

Write P:A3 -> C for the constructed map on the cubic superfield
cover. Set A3' = ker P. This is a polynomial direct summand for
the momentum ring by the constant minor. More explicitly, invert
its square pivot block over the polynomial ring and graph the
remaining columns to get a free basis for the kernel. A rotation
and every charge preserve the kernel even if this basis change is
not an intertwiner. Use the **unchanged** incoming maps

    A0 -> A1 -> A2 -> A3'.

The last factors through A3' by the relation calculation. At every
base change the kernel identification holds and the actual gauge
quotient is A3'/im D2 = ker pi inside N, also on the fibre since
C is free. All translation brackets hold already on A3', with no
field equation used. In particular this is a proper invariant
saturated family of intermediate generic rank on the ordinary
incoming module. It is not just a choice of generic columns.

For field equations one may restrict the literal D3. Its kernel
modulo gauge on every nonzero null fibre is unchanged: pi kills
the entire wave there by the equivariant polynomial identity and
transitivity. With D3 alone keep track of the extra output
directions; to remove the matching opposite variables use the
mixed pair construction. In the local mixed setting the unit
summand is split by momentum maps, so the 583 at the vertex is
also preserved. Independently, on the cubic vertex the ordinary
kernel representatives have theta degrees three and four, hence
charge lengths 29 and 28 respectively on the filled generator.
The map at zero, of exterior degree 15, vanishes on them.

This does not give an invariant complement in the field module
and does not identify the restriction with the selected carrier.
In particular the equations and gauge hypotheses of the ordinary
comparison must not be silently assigned to that carrier.
