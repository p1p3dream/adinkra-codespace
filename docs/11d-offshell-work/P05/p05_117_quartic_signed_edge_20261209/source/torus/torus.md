# Exact projective torus of the marked scalar integrand

The full four-dimensional compact Cartan does **not** preserve the fixed lambda rails projectively. The exact usable subgroup in this diagonal family has t2 arbitrary and S=t3t4t5 with S²=1. This distinction matters for interpolation.

## Actual signed basis and vacuum

For j=2,3,4,5 the literal raw commutator [Γ_j,Γ_{j+5}] is diagonal with entries w_j(i)=1−2 bit_{5−j}(i), where i is the label mod 16. This holds on all 32 raw lambda and theta coordinates. The spin torus t_j^{w_j(i)} conjugates Γ_j by t_j², Γ_{j+5} by t_j^−², and fixes the other slashes. In diagonal grid coordinates A_j=Γ_j−2Γ_{j+5}, B_j=Γ_j+2Γ_{j+5}, put
$$
 X_j=a_j+b_j,\qquad Y_j=2(b_j-a_j),\qquad Z_j=X_jY_j .
$$
The vector transforms as (X_j,Y_j)→(t_j² X_j,t_j^−²Y_j), and the norm is v0²+Σ Z_j. The first axis Γ0 is fixed. On (e0,e7,e24,e31), weights of j=2 are (1,1,−1,−1) while each other j has (1,−1,1,−1). Hence the separate radical and active rails are rescaled by t2 S and t2^−1 S exactly when S²=1.

In active-first exterior coordinates the literal raw Ω factor `∏(1+h_i θ_i θ_(15−i))` is unchanged by the torus. This does *not* make its compensated spin multiplicity vacuum trivial. The true Spin implementer on the left Fock vacuum has weight −½Σ_{i=0}^7 w(i)=(−4,0,0,0); using a vacuum-fixed left oscillator action would omit this. Thus after left Spin transport is factored out, the right vacuum has opposite weight (4,0,0,0). Right creators in mask u contribute Σ w(15−i). The radical inverse-coordinate exterior complement in slot m contributes Σ w(i) for the removed indices, because the total raw torus determinant of that exterior block is one. On a lambda bidegree (r,4−r) the inverse argument contributes −r w(0)−(4−r)w(8). The exact combined phase exponent is therefore
$$
 (4,0,0,0)-r w(0)-(4-r)w(8)+\sum_{i\in u}w(15-i)+\sum_{i\in m}w(i).
$$
It is not the right oscillator phase alone. The torus commutes with the longitudinal slashes and preserves the normal parameter.

The source metadata check matches all 216,712 hashed archive addresses (including their verified count law) with compensated weight (0,−6,−6,−6), (0,−4,−4,−4), or (0,−2,−2,−2), multiplicities 49,985 / 116,742 / 49,985. The detector has the first two weights, with multiplicities 24 / 20. None of the values of source coefficient numerators/denominators was decoded or evaluated. The archived full compact-scalar cochain supplies the covariance premise. Acting on a raw value then changes it only by these phases on the fixed projective rails; the phases are all one for S²=1. Cyclic ordinary left trace cancels the left frame conjugation. If using the co-rotating Khat test rather than the scalar trace, its equivariance cancels the same conjugation inside the trace; holding Khat fixed as the axis moves is not that test. Enforcing only source cohomology invariance would be insufficient.

## Exact polynomial reduction and moment

In monomial coordinates let d_j be the exponent of X_j minus that of Y_j. The proved torus invariance imposes d2=0 and d3=d4=d5. For homogeneous octic the neutral group d=0 has 70 monomials, common d=±1 has 15 each, and common d=±2 has 5 each, for 110 total. This leaves genuine allowed charged nuisance monomials; neither the four-dimensional torus nor the 70-term unprojected polynomial claim is proved. The invariant algebra has generators v0, all four Z_j, U=X3X4X5 and V=Y3Y4Y5 with UV=Z3Z4Z5. The octic polynomial is globally even, so simultaneous negation of (v0,U,V) preserves the value. Two arbitrary grid points with identical signatures by these invariants have the same polynomial evaluation without requiring a rational transporter or a closed torus orbit.

The full invariant sphere metric kills all terms with nonzero d_j, even though the raw scalar polynomial may have them. For a neutral monomial v0^{2z}∏ Z_j^{c_j} with z+Σc_j=4, its moment is
$$
 {16 (2z-1)!!\, 2^{\sum c_j}\prod_j c_j!\over 9\cdot 11\cdot 13\cdot 15}.
$$
This follows from the inverse null-pair metric coefficient 2 and c_j! pairings of X to Y. Exact reduced interpolation must annihilate the 40 nuisance monomials as linear constraints, or prove an additional projector first. A direct invariant-signature merge (no interpolation needed) gives 463 representatives with all original 2241 global IDs traced and rational weights summed in torus-orbit.tsv. This is stronger than the 689-representative sign-only merge. All q agree inside a signature. No raw evaluator or physical read.

The authoritative Rust verifier src/bin/torus.rs pins gamma, detector, source and grid bytes, checks every raw Cartan/slash weight, and records metadata-only source and detector character counts by order, lambda bidegree, right-popcount and dual-exterior-popcount. It verifies the 256-slot left spin weights and trace-zero normalization and rejects all 44 addresses under each of the wrong-vacuum, wrong right-label and unsupported full-torus mutations. Rebuild with cargo build --release --offline --bin torus and run target/release/torus GAMMA DETECTOR SEED GRID OUTPUT_DIR. The separate Rust classes checker and normal-classes.md record the theta/down/up bookkeeping.
