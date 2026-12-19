# The PBW29 quadratic strict-flat three-form target

20 November 2026. The pure exterior-degree-29 strict-flat three-form on the full polynomial null shell has no coefficients of momentum degree zero or one. Its quadratic target is a **single 128,128-dimensional Spin(11) irrep**, with doubled dominant weight \((5,5,5,1,1)\), or Dynkin label \((0,0,2,0,1)\). This is an independent exact-shell gauge target, not a new independent off-shell gauge arrow.

## Exact target calculation

For a pure PBW grade greater than 16, the [active contraction test](physical-fk-frozen-flat31-quadratic-target-20261119.md#why-the-longitudinal-component-vanishes) removes the double-null longitudinal potential. The simultaneous exterior and interior momentum conditions then give \(A=p\wedge\iota_p B\) on the polynomial shell, with constant donor \(B\) at quadratic order. The exterior volume identifies the PBW29 coefficient with three alternating spinor slots. Thus the constant donor has dimension
\[
\dim(\Lambda^3 V\otimes\Lambda^3\Sigma)=165\binom{32}{3}=818{,}400.
\]
The literal strict gravitino condition in each selected spinor slot is exactly the [constant projected gamma trace](physical-fk-frozen-flat30-quadratic-target-20261119.md#exact-calculation). Each spectator pair in the other two alternating slots is retained.

The exact Racah-Speiser decomposition gives 15 highest weights. For all of them the rational simple-root equations attain the independent highest-weight multiplicity, and the projected trace on that complete highest-weight space has full rank except for the one-dimensional highest line at \((5,5,5,1,1)\). This line has the single exterior coefficient \((1,3,7)\otimes(27,30,31)\) in the pinned weight basis. It passes the original cubic harmonic residual separately in each of its three spinor slots. The generalized replay also recovers exactly the older PBW30 controls: \(1\oplus7{,}865\oplus23{,}595\). The dimension 128,128 is therefore an exact target dimension, not a modular lower bound.

## Actual frozen-source comparison

Matching polynomial and PBW weight fixes source weight 30 for the frame and 31 for the scale. The all-degree harmonic character calculation gives **8,543** covariant source columns. There is no degree-zero source column. Through momentum degree two there are 15 degree-one \(H_{28}\) columns, 173 degree-two \(H_{26}\) columns and two degree-two scale columns, hence **190** in all.

The complete signed simple-root input matrices for these first source orders give GPU ranks **179/194**, **17,317/17,490** and **2/4**. The rank-17,317 block has 67,772 original rows; its CUDA elimination takes 16.46 seconds. Independent characteristic-zero reconstruction checks the kernels against every original root row and returns exactly 15, 173 and two integer basis columns. The count neither assumes nor proves that their literal three-form and metric response contains the normalized target.

## Exact exclusion through source momentum degree two

Grade 23 is the lowest possible three-form output of the cubic derivatives on \(H_{26}\), and grade 25 is the lowest metric output. The literal test retains every row down to those bounds and imposes zero ordinary gauge-quotient metric. It uses the original 45,705-record strict three-form plan at the pinned null direction. On **114,220** rows the CUDA coefficient and augmented ranks are 186 and 187 modulo 257. An independent 187-square minor in the augmented matrix has determinant **74 modulo 257**.

Here the coefficient upper bound is **not** inferred from the modular rank. The 190-dimensional covariant domain contains exactly four independent known vector gauge columns from momentum-degree-one vector parameters of PBW degree 27. Their count is the harmonic multiplicity in \(R_1\otimes V\otimes\Lambda^{27}\Sigma\); there is no such degree-zero parameter. The literal vector gauge applies one charge to the frame and one momentum to the scale, so these four images stay within the tested source orders. The metric gradient is injective on the nonzero null orbit, proving independence, while the established literal gauge identity makes both the quotient metric and the three-form zero. Hence rank is at most 186 over characteristic zero. The modular lower bounds now prove **exact ranks 186 and 187** over characteristic zero. No source of momentum degree at most two can lift this irrep. The arbitrary source cutoff cannot evade this via noncovariant representatives: a nonzero image on the irreducible target would give an equivariant preimage by complete reducibility of the finite homogeneous source spaces.

The earliest viable continuation is momentum degree three, which adds **754** covariants. This is not an exclusion of the full 8,543-column frozen source. The [sealed obstruction and replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat29-quadratic-target-20261120/literal-degree2/) preserve the exact rank argument and the original literal payloads.

[Exact target, inventory and source basis receipts](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat29-quadratic-target-20261120/).

The [exact degree-three continuation](physical-fk-frozen-flat29-quadratic-exact-20261120.md) verifies a rational lift on the full literal layout. The obstruction through degree two is sharp.
