# Pivot audit and signed controls

## Alternate elimination

Choose m rows of the projected, normalized marked lift Z with unit minor. After a row permutation write Z as the vertical stack of P and Q, with P invertible over O. Write J Z in the same rows as C and D. The assertion that the transformed lift is in the projected image requires, for some scalar polynomial s of degree at most one,

    C + P B^T = s P + t² V,
    D + Q B^T = s Q + t² W,

where V and W are integral. The first equality forces B integral. Eliminate it without any knowledge of s: D - Q P^{-1} C is zero modulo t². This is the lower-left block condition for preserving the graph of Q P^{-1}. It forbids even simultaneous cancellations between changes of multiplicity basis and the spin implementer. At J = 0 the top equality forces a scalar reduction on the whole multiplicity, not just on the physical cokernel. A constant projector on a proper multiplicity summand cannot satisfy it. Unlike the parent averaging proof, this uses no rotation action on the kernel of the quotient.

The unit minor comes from taking the image lattice of the multiplicity map and the nonzero count-five lift. An arbitrary generic basis is unsafe: in diag(1,t³) coordinates a t⁻¹ E21 pole on the right produces only a t² error. The jets control explicitly includes this negative example.

## Exact tests

Run `sh check.sh`. The script checks the five upstream decision and audit manifests and the archived gamma digest, then compiles both Rust controls with overflow trapping and compares their outputs byte for byte. These are algebra controls, not new field evaluations or a formal verification of the premises.

* [action.rs](action.rs) builds eight paired sum/difference axes from Γ2 through Γ5 and Γ7 through Γ10, and the ninth from Γ0. It checks signed squares and anticommutation. The archived creator order is (0,1,2,4,8,3,5,6); the complementary annihilator has factor 2h_i. For M = Γ_a Γ_b the signed lift is Σ h_i q(M e_i) q(e_{15-i}), acting by commutator as 4M on labels. Since the plane generator on spinor labels is M/2, this integral lift is eight times the normalized generator. All 630 distinct plane brackets are checked. The signed negative sum of squares is 64 times the quadratic Casimir. It is 1152 I on X. The D4 sum satisfies (C - 448)(C - 960) = 0. Parity on creator positions 0,5,6,7 splits the space into two 64s; on each the scaled projector 960 I - C has trace 4096 and square 512 times itself. Both eight-dimensional images are stable under all 28 D4 generators and not under the eight additional planes. A flipped plane sign and a wrong generator normalization are distinguished. See [output](action.log).
* [jets.rs](jets.rs) independently computes D4 Weyl dimensions from the four interlacing weights, not the signed Casimir. It also multiplies explicit Laurent matrices for all m from 1 to 128 with a moving unimodular pivot and, for m below 128, a moving bottom row. It tests scalar shifts, 8256 individual pole injections, 127 plane leaks, 127 leaks invisible on the limiting plane and 127 wrong signs. See [output](jets.log). These cases check the conventions of the general elimination, not an exhaustive search over rotation operators.
