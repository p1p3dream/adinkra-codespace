# First excited 84 tower: exact generic source preflight

This treats the B5 weight (2,1,1,1,0), dimension 3003. It does not test occurrence in the matched module, regularity, or a physical coefficient. The ordinary and pole rank panels for 1144 and 1408 are not replayed.

## Actual D5 restriction

B5→D5 interlacing gives μ₁∈{1,2}, μ₂=μ₃=1, μ₄∈{0,1}, μ₅=0. In the signed characteristic-zero model this yields four multiplicity-one branches:

| D5 weight | Dimension | Tensor realization on W=p⊥ |
|---|---:|---|
| (1,1,1,0,0) | 120 | Λ³W |
| (1,1,1,1,0) | 210 | Λ⁴W |
| (2,1,1,0,0) | 945 | traceless hook in W⊗Λ³W |
| (2,1,1,1,0) | 1728 | traceless hook in W⊗Λ⁴W |

The B5 realization is the intersection of the kernels of total wedge and Clifford-free metric contraction on V⊗Λ⁴V. These two images are Λ⁵V and Λ³V, leaving 11·330−462−165=3003. The ordinary Weyl dimension agrees independently. The restriction can also be seen without character interlacing: decompose by p-legs as A + I_p(B)+p⊗C+p⊗(p∧D), where I_p(B) wedges p on the form factor. The hook equations become wedge(A)=0, C=wedge(B), contraction(B)=0, and contraction(A)=−p²D. Thus the free pieces are the W hook of A, the W hook and exterior pieces of B, and D.

## Selected generic Hom roster

Use the established selected geometric Weyl-character target 560₀ ⊕ 560₁, with the degree-j exterior creator factor of a fixed signed polarization. The Rust calculation forms the exact exterior character with integer coefficients and takes the D5 signed Weyl alternant. It does not infer multiplicities from one finite field. The following is the low half of the roster for odd creator polarization Fock1; entries are Hom multiplicities on the two labeled geometric halves:

| Source | geom0 at j=1,3,5,7 | geom1 at j=1,3,5,7 |
|---|---|---|
| 120 | 0, 2, 0, 1 | 1, 0, 3, 0 |
| 210 | 1, 0, 2, 0 | 0, 3, 0, 2 |
| 945 | 1, 0, 5, 0 | 0, 3, 0, 5 |
| 1728 | 0, 4, 0, 6 | 1, 0, 6, 0 |
| Both | 2, 6, 7, 7 | 2, 6, 9, 7 |

For the other creator polarization the two geometry columns interchange. The complete per-branch signed-character roster, both polarizations, is in roster.log. Summing both geometry halves in either fixed polarization gives, in degrees j=1,3,5,7,9,11,13,15, the list **4,12,16,14,14,16,12,4**, total **92**. Every even degree is zero: an even exterior product of chiral half-spin weights has integral coordinates, and adding the geometric 560's half-integral weights cannot give an integral source weight.

The sheet reflection takes the fixed-chart creator number j to 16−j with the corresponding geometry reflection. The two halves of each such pair give one rational descent direction, not two separately descending source directions. Over the split reference field the positive and negative deck eigenspaces each have dimension **46**; the usual sheet parameter compensates the odd eigenspace when forming a rational family. There is no self-paired j8 ambiguity or hidden middle-grade subspace in this case. The counts concern generic Hom directions. They are not dimensions of regular lifts or ranks on pole rows.

## Marked source probe and limitations

In the signed SQPGATE1 normalization use k=w₁, ℓ=w₆/2 and u=w₂∧w₃∧w₄. The tensor v*=ℓ⊗(ℓ∧u) has total wedge and metric trace zero. Contract the vector and exterior slots with k and project to k⊥/k: the resulting detector output is exactly +u. For fixed k this is the transverse 84 quotient. Indeed the lowest boost grade of the hook is −2, consisting exactly of ℓ⊗(ℓ∧Λ³E). Opposite null rotations kill it, and irreducibility plus PBW identify the quotient by positive null rotations with that grade. This does not identify a selected physical detector or the charge insertion/sign needed to compare the ordinary 84 in a higher tower.

At p=k−2ℓ, n=k+2ℓ, put G(u)=Σ w_i⊗(w^i∧u) on W, with metric-dual w^i, so contraction(G(u))=7u. The proposed v* has A=n⊗(n∧u)/16, B=−n⊗u/16, C=−n∧u/16, D=u/16 in the decomposition above. Write H(α)=Σ w_i⊗ι_(w^i)α. Its wedge is 4α for α of degree four. Then the actual signed projections are:

- 1728: A−G(u)/28.
- 945: I_p(B+H(n∧u)/64).
- 210: −I_p(H(n∧u))/64 + p⊗C.
- 120: G(u)/28 + p⊗(p∧u)/16.

All four are nonzero and satisfy both hook equations separately. The Rust probe verifies the literal unit detector and the four signed projections at a common integer scale 1792. This gives a candidate source input with all generic branches present, not a marked D5 lowering-word atlas or a selected native operator. In particular, an actual normalized ordinary read, the momentum/order normalization for this excited tower, a sufficient exact regularity test, and physical coefficient acquisition remain separate prerequisites. A nonzero generic marked source does not imply occurrence.

## Reproduce

Compile count.rs and probe.rs separately with rustc --edition=2021 -O -C overflow-checks=yes and run without arguments. Outputs are roster.log and probe.log. No seed or device file is needed. The probe uses the already calibrated metric slot pairs rather than opening or replaying a prior source panel.
