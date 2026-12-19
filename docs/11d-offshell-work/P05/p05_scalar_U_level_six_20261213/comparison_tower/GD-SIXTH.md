# G+D, sixth scalar jet: one residual tested, not an exact zero

After the [fifth-order lift](GD-FIFTH.md) both theta-five inputs pass the tested compressed sixth-order equations modulo 2147483647. **The reduction of the contrast is zero, not a rational vanishing certificate.** The arithmetic gives lower bounds over characteristic zero. It cannot promote a zero or a rank defect. Computations concern a vertex-local candidate, not physical state counts.

## A single possible missing dimension

In the conventions of GD-FIFTH, the Cartan corrections at theta 17 solve every required cycle by GD-CARTAN5. The D target is B3 at theta 15. For harmonics 0,2,4,6 its dimensions are 2,13,20,7. The scalar ideal arrow is onto by GD-ORIGIN (both sl2 arrows are nonzero at 17). The same return table as at order five, on the three remaining sectors, gives ranks **13,19,7**. The middle 19 is only a lower bound. At k=4 the twenty B3 columns at theta 17 are Omega times the twenty at 15, an isomorphism by symplectic Lefschetz. Contraction gives 13 pivots, the correct G rank by exactness at theta >16 and alternating the incoming dimensions. Thus the remaining question at this order concerns at most one scalar error, not twenty.

Use the k=4 modular D functional annihilating the 19 returned directions. With no change below order four, combine the fifteen order-four and twenty-eight order-five equations of GD-FIFTH with thirteen G probes and this functional. With columns grouped as 21,38,20 the rank is 56, not 57. Include order-three H1 times p² and the three cubic equations plus cleared quartic mask. Rank becomes 60 of 61. The three rows at order three are complete as in GD-CUBIC. The mixed terms are G1 and D1 on the preceding order, D2 on the order before it. Here the notation counts **compressed** rows, omitting the nineteen independently soluble D directions. These ranks are modular. [Upper join](gd_six_jet.log), [extra probes](gd_six_test.log), [lower border](gd_six_lower.log).

## Checking the first trace

At order six and k=4 the momentum polynomial contains one trace. Only the leading harmonic and the first trace of lower orders can affect it, since the maps preserve the ideal (p²). Normalize the metric on the dual vector arguments so u,v are opposite null vectors with (u,v)=1, u the highest argument (tag 10). For nine mutually orthonormal transverse directions e_i take N_i u=e_i, N_i e_j=-delta_ij v, N_i v=0. In a Witt frame contract repeated transverse indices with the inverse metric. The programs derive N_i from iterated negative simple commutators starting with the first long lowering, and check the vector metric against all ten simple actions. On a lowest coefficient argument the N_i act on the exterior value alone. This is essential: moving a momentum tag without transporting the output does not compute a trace.

For a harmonic covariant x of degree r let R(w)=F1(w)x(u^r). Put S1=sum N_i R(e_i), S2=sum N_i² R(u). The H_(r-1) coefficient of F1 x, after removing p², at the highest argument is

    [(r+8)(2r+9) R(v) + (2r+9) S1 - S2] / [(2r+7)(2r+9)].

For F2 use symmetric polarization R(w,z)=F2(w,z)x(u^r). Put T=sum R(e_i,e_i), S1=sum N_i R(e_i,u), S2=sum N_i² R(u,u). The H_r coefficient after removing p² is

    [(2r+16)(2r+11) R(v,u) + 2(2r+11) S1 - 2 S2 - (2r+11) T]
    / [(2r+7)(2r+11)].

Indeed on a harmonic P of degree n, sum N_i² P(u^n) equals -n(2n+7) P(v,u^(n-1)), by the trace relation and sum N_i² u=-9v. Differentiate the product along v, subtract the derivative of its leading harmonic by this formula, then divide by 2 since the derivative of p² is 2. Expanding N_i on each factor gives the displayed numerators. The [control](gd_six_control.log) compares both formulas with direct Laplacians on 108 products of a null linear form to power r and a linear form to power one or two.

## Downward computation of the contrast

Start with the modular dependence of the 61 rows. Its restriction to trace-free unknowns at orders 4 and 5 is calculated by the formulas above. At order 5 a direct I3 solve hit the original sparse bound; it gave no rank. Use Omega on the 17 degree-13 columns and additional Clifford vector and Omega columns instead. [First trace](gd_six_trace.log), [order four](gd_six_four.log), and [joint Cartan columns](gd_six_top.log) give 41 independent top conditions (24 and 17) but adjoining the contrast does not increase rank. The unaugmented 41 is full on the target cycle spaces. The earlier no-argument invocation read no data.

Continue subtracting the dependence on the preceding pivots, using both trace formulas on the first-trace rows and ordinary highest products on top rows. The [descent](gd_six_descend.log) gives 12,6,3 independent top constraints at orders 3,2,1 respectively. The line labeled 20 means the order-two trace, not order twenty; it has two independent constraints. The final two coordinates on the degree-five leading inputs both vanish modulo the prime.

No hypothesis about rational lifting of a left relation is used. The [independent elimination](gd_six_control.rs) checks the 57-row block on its original 79 columns (not after the seven new columns), the 61-row and 42-row dependencies, both planted signs, and the polarization constants. The first width check incorrectly included the seven new columns and rejected that comparison. The modular data do not bound rational denominators; [single-prime reconstruction diagnostics](gd_six_price.log) provide no proof. Either prove an exact relation or exhibit an extra pivot. A nonzero contrast on one leading input alone would not exclude a line.

At a non-null momentum the invariant dimension of D(ker G) can be computed without the vertex assumption. In [G-LOW](G-LOW.md) subtract X of GD-EXACT from (1408-55)F+2, restore the charge factor F, and take Spin(10) invariants: 764-103+4-197=468 against 496 in B3 exterior(theta). The [28 missing dimensions](gd_six_generic.log) are **not** identified with specific jet relations. In particular one cannot assume that D takes values in Cartan cycles.
