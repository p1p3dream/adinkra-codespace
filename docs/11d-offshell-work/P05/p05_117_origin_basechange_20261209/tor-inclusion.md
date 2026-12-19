# The section-tail inclusion is zero on every vertex Tor

Let S=k[p_0,…,p_10] be standard graded, R=S/(p²), and k=R/m at the vertex. Work in characteristic zero, extending to a splitting field for the representation calculation. With the already established section model, W is a direct sum of three R-towers, and the actual C is the corresponding direct sum of their tails. Grade each tower with its own bottom in degree zero. All statements may afterward be shifted to the original grading on that tower. This changes no vanishing of the inclusion maps.

## Geometry establishes linear S-resolution strands

The projective cone base is X=Q⁹=Spin(11)/P₁ in P¹⁰, with O(1) of weight e₁. The transverse bundles come from the irreducible Levi types μ and trivial action of the parabolic radical, as in [the section model](../p05_117_reflexive_wave_vertex_20261208.md). Extend each Levi type to the normalized parabolic weight λ₀=(μ₁,μ) so the twist in degree zero is the bottom; the irreducible bundle in the Borel–Weil–Bott convention uses the dual fibre. The twists have weights λ_t=(μ₁+t,μ). The three μ in orthogonal coordinates are (2,0,0,0), (3/2,1/2,1/2,1/2), and (1,1,1,0) for 44,128,84.

Apply [parabolic Borel–Weil–Bott](https://aif.centre-mersenne.org/item/10.5802/aif.3539.pdf#page=5): singular λ_t+ρ gives no cohomology; otherwise its sole cohomology degree is the number of positive roots paired negatively with it. The positive roots are e_i and e_i±e_j for i<j, and twice ρ=(9,7,5,3,1). Only chain comparisons involving the first shifted coordinate ever change. In the only possible relevant negative range −9≤t≤−1 the nonzero cohomology groups are:

| tower | (twist t, cohomology degree q) |
|---:|---|
| 44 | (−3,1), (−2,1) |
| 128 | (−2,1) |
| 84 | (−7,6), (−4,3) |

Each has t<−q. Nonnegative t give a dominant weight, hence no higher groups. Degrees q>9 vanish by dimension. The Rust check enumerates all 25 positive roots and every needed integer twist, and also finds a nonzero case at t=−1−q for each bundle. There are no negative global sections, since λ_t is not dominant when t<0; a singular or regular nondominant weight cannot give H⁰. This agrees with the archived bottom and momentum grading.

Writing E for one such bundle and j_X:X→P¹⁰, its entire section module W_T=Γ_*(E) is saturated: H⁰_m(W_T)=H¹_m(W_T)=0 by the section/local-cohomology exact sequence. For q≥1, H^(q+1)_m(W_T)_t=H^q(X,E(t)), as for j_X*E on P¹⁰. All those groups vanish at t≥−q, so reg_S(W_T)≤0. The bottom generates at degree zero and implies equality. Thus Tor_i^S(W_T,k) lies only in internal degree i. This argument uses the full bundle and all relevant twists, not just a Hilbert-series recognition.

## Transfer to the quadric coordinate ring

The change-of-rings spectral sequence from S→R has E²_(i,q)=Tor_i^R(M,Tor_q^S(R,k)) and abuts to Tor^S_(i+q)(M,k). The second coefficient factor is k in degree q=0, k(−2) in degree q=1, and zero otherwise, from the resolution by the one quadratic equation. The only possible differential from row zero maps (i,0) to (i−2,1), so in total degree i the row-zero kernel is a graded subquotient of Tor_i^S(M,k). If the S-resolution is a-linear, this kernel vanishes in internal degrees j>i+a. By induction on i, the destination Tor_(i−2)^R(M,k)(−2) also vanishes in these j, so Tor_i^R(M,k)_j=0 there. For a module generated in degree a, the minimal R-resolution has no degrees below i+a. Hence S-linearity implies R-linearity in this quadratic case, without a finite-projective-dimension assumption over R. In particular W_T is R-linear at degree zero.

## Inclusion and defect

For a tail threshold t_T>0, write C_T=(W_T)_(≥t_T) and D_T=W_T/C_T. The cone multiplication onto each next summand implies generation of C_T in degree t_T. Even without an upper regularity bound for the tail, its minimal R-resolution starts at internal degree i+t_T in homological degree i. Thus the inclusion C_T→W_T gives **zero on every Tor_i^R(-,k)**, including i=0. The established thresholds are (3,4,4) in the order (44,128,84), so this applies to the actual inclusion. It also applies to any strictly positive tail thresholds in the same section model.

In fact the tail is t_T-linear. D_T has no degrees beyond t_T−1, so the S-Koszul complex bounds Tor_(i+1)^S(D_T,k) by i+t_T. The sequence 0→C_T→W_T→D_T→0 then bounds Tor_i^S(C_T,k) by i+t_T; the lower bound comes from generation at degree t_T. The quadratic change-of-rings argument gives the same result over R. Consequently

    Tor_0^R(D_T,k) = Tor_0^R(W_T,k);
    0 -> Tor_i^R(W_T,k) -> Tor_i^R(D_T,k) -> Tor_(i−1)^R(C_T,k) -> 0,   i≥1.

The two outer terms in the second line have internal degrees i and i+t_T−1. Because the actual thresholds exceed one, these distinct grades canonically identify the two defect strands tower by tower. The identification is graded and Spin(11)-equivariant. As a further bookkeeping consequence, the ungraded Poincaré series of D_T is the sum of that of W_T and s times that of C_T, while the two individual linear series can be recovered from their graded Hilbert series using H_R(z)=(1+z)/(1−z)^10. No lifting of W or C through the field/gauge differential is used.

This is a result about the inclusion and quotient of section modules over the reduced cone. It does not identify any raw specialized gauge cohomology, remove a presentation differential, or reinterpret a nonzero-null state as a zero-momentum gauge parameter.

## Replay and bindings

Run rustc --edition=2024 -O -C overflow-checks=yes tor_bwb.rs and compare stdout with tor-bwb.tsv. This is only exact root arithmetic. The inputs are the [section model](../p05_117_reflexive_wave_vertex_20261208.md) and the [established tail thresholds](../p05_117_vertex_exact_thresholds_20261209/README.md). No physical or rank computation was replayed.
