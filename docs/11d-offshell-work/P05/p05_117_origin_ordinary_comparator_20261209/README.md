# Ordinary gravitational comparator at literal zero momentum

Work over a characteristic-zero splitting field with the normalized ordinary polynomial component complex on T=Q[p_0,…,p_10]. No momentum variable is inverted. The forward arrows are

    C0 --s--> C1 --r--> C2 --K--> C3 --E--> C4 --K^T--> C5 --r^T--> C6 --s^T--> C7.

Here s is multiplication by p on the scalar reducibility parameter, r is p wedge on the one-form and enters only the two-form gauge slot, and K consists of the symmetric gradient, exterior p wedge, and spinor-valued gradient. E is the archived normalized kinetic symbol diag(−K_B,h/4, −K_B,A/2, K_F) with ordinary coefficient transposes. Its bosonic entries are homogeneous degree two and the fermionic entries degree one. Every entry of every arrow is in the ideal (p_0,…,p_10). **Each specialized matrix is literally zero**, including all reducibility and Noether arrows. These are matrices of the free coefficient complex; the literal fibre is already its derived fibre over T. Specializing only a generic solution or the global cohomology sheaves need not give the same result.

## All eight cochain degrees

Write V for the 11-vector and Σ for the 32-spinor of Spin(11) (or of the split form after base change). Stars denote the polarized dual coefficient slots. The ghosts in the right column are the archived BV coordinate ghost convention, not the increasing cochain-degree labels.

| Cochain degree | Ordinary cohomology at p=0 | Dim | BV coordinate ghost | BV even, odd |
|---:|---|---:|---:|---:|
| 0 | scalar | 1 | 3 | 0,1 |
| 1 | V | 11 | 2 | 11,0 |
| 2 | V ⊕ Λ²V ⊕ Σ | 98 | 1 | 32,66 |
| 3 | Sym²V ⊕ Λ³V ⊕ V⊗Σ | 583 | 0 | 231,352 |
| 4 | (Sym²V ⊕ Λ³V ⊕ V⊗Σ)* | 583 | −1 | 352,231 |
| 5 | (V ⊕ Λ²V ⊕ Σ)* | 98 | −2 | 66,32 |
| 6 | V* | 11 | −3 | 0,11 |
| 7 | scalar dual | 1 | −4 | 1,0 |

The intrinsic tensor versus spinorial distinction is separate from the BV parity shift. In degrees 3 and 4 the Spin(11) tensor components have dimensions 1+65+165 and the spinorial components 32+320. The metric trace splits onto the scalar, and Clifford insertion divided by 11 splits the gamma trace onto Σ. In particular no trace or gamma trace is removed by a differential at the origin; these are decompositions of the unrestricted field/equation coordinates. The usual 44+84|128 belongs to the nonzero null *fibre*, not this specialization. Charge action and its module structure are not asserted merely from these underlying dimensions.

## Bound independent checks

Rust reads the immutable EQSUSYP1 polynomial kinetic payload, removes its identically zero bosonic pad row/column and verifies its block symmetry. It constructs the ordinary gauge and reducibility polynomials in the same ordered coordinates. It checks r s and K r coefficientwise, and checks every exact coefficient of E K using the actual exported Euler blocks. Transposition then checks the other arrows. The nonzero central scalings are irrelevant to the composition check because the metric, form and spinor blocks never mix. Clifford anticommutators and the gamma trace section are checked directly in the paired H1760 frame. The result in origin.json encodes each zero matrix by its shape and zero nonzero-entry count, together with the full spectrum.

There is also the archival polynomial chain comparison with the ordinary minimal pure-spinor source. At p=0 the differential of the latter is lambda times contraction by theta. Its Koszul homology is Tor of the pure-spinor coordinate ring and the residue field, from the archived exact minimal lambda resolution F0…F9. A Betti block of internal degree d at F_i gives theta degree i and lambda degree d−i. Summing by lambda degree reproduces every row above. The homological index i is not the component ghost degree. The comparison uses the bound published Betti completeness premise and finite Koszul perturbation without p-denominators, so it specializes to p=0. It does not say that the curved D(lambda,0) is zero as a lambda-polynomial matrix: that is a different complex, namely the bound minimal resolution up to constant block rescaling.

This receipt is **only** the ordinary gravitational comparator, not the selected standalone 117 complex, its zero-momentum fibre, the reflexive null-wave module, or a recalculation of tower thresholds. No selected physical coefficients were read.

## Replay

Run the standalone release executable with the archived EQSUSYP1 binary, H1760MJ1 Clifford file, explicit resolution report, and component curved-lift report, in that order. Every input is SHA-256 pinned in the executable. The linear gauge formulas and Euler normalization are those of adynkra-11d-linear-equation-bridge-20260912.md and adynkra-11d-equation-complex-transpose-extension-20260912.md; the polynomial comparison is adynkra-11d-finite-koszul-comparison-20260913.md.

## Image of ordinary cohomology under base change from the null cone

This is a different map from the literal fibre calculation above. Let R=T/(p²), m its homogeneous vertex ideal and κ=R/m. In each degree the natural map

    H^g(C tensor R) tensor_R κ  ->  H^g(C tensor κ)

takes the constant term of a null-cone cycle. Every boundary has zero constant term. Because the incoming and outgoing formulas have positive degree and each forward arrow is homogeneous on every separate source/target block, the lowest-degree equation on any cycle says that its constant term is itself annihilated by the outgoing polynomial arrow over R. The bosonic and fermionic orders of E do not mix. Conversely an exact common constant polynomial kernel vector is itself a cycle and gives that class in the image. This characterizes the image, not the kernel of the base-change map.

The Rust verifier evaluates the actual coefficient arrows at the twenty rational null axes p=(1,±e_i), i=1,…,10, with metric diag(−,+,…,+). For E the bosonic array evaluates as E_00+E_ii±E_0i from the pinned EQSUSYP1 binary; the spinor block evaluates as E_0±E_i. The normalization constants on the separate blocks are units. It stacks the resulting maps by sector and also verifies that the sector ranks add in the actual target space. Nonzero modular pivots supply characteristic-zero lower bounds on these axis ranks. For the complementary bounds every reported constant generator is independently annihilated by the entire outgoing polynomial arrow, not just by its axis samples. This avoids assuming that arbitrary quadratic coefficients are determined by these axis samples.

| Degree | Ordinary at p=0 | Image from null-cone cohomology | Surviving Spin(11) slots |
|---:|---:|---:|---|
| 0 | 1 | 0 | |
| 1 | 11 | 0 | |
| 2 | 98 | 0 | |
| 3 | 583 | 0 | |
| 4 | 583 | 0 | |
| 5 | 98 | 43 | V* ⊕ Σ*, metric- and spinor-gauge identity slots |
| 6 | 11 | 0 | |
| 7 | 1 | 1 | scalar dual |

The 43 classes in degree five survive because the transpose of p wedge acts only on the two-form parameter dual. The degree-seven scalar survives because there is no outgoing arrow. In particular no ordinary field or central equation class at the literal origin is the specialization of a null-cone cohomology class by this map. This does not equate the ordinary module to the separately selected standalone 117 presentation, and no selected quantities enter the computation.

Replay with the null_base_change release binary and the pinned Euler payload as its sole argument. The separate null-base-change.json receipt contains the rational axis order, exact constant coordinate witnesses, and modular pivot row/column witnesses for every stacked sector.
