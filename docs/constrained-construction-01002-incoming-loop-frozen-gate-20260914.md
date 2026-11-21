# Exact incoming loop centralizer

## Frozen scope

Source: the five sealed degree-14 `01002` highest vectors. Targets: complete degree-15 `01001` (two copies), degree-13 `01001` (two), and degree-15 `11001` (three). The last target basis is the sealed full-output columns 0, 2, 3, whose independence and completeness follow from the rank-three thin certificate and multiplicity inventory. This is a six-arrow exterior multiplicity diagram, not the full ordinary-source supercharge diagram.

Let G be the source Gram, A_a the outgoing maps, T_a their target Grams, and H_a=A_a^T T_a A_a. Seven Grams are exported: G, three H_a, and three T_a. Their ranks must be 5,2,2,3,2,2,3. Positive common content may be removed from each entire Gram, never separately from its rows or columns.

## Pairing and sufficiency

C_(i,31-i)=(-1)^popcount(i&21), C^2=-I, C^T C=I. The invariant exterior pairing B_k(x,y)=x^T exterior^k(C)y obeys B_k(x,exterior^k(C)y)=(-1)^k x^T y. Highest-to-lowest transport therefore identifies the invariant multiplicity pairing with the coefficient Gram, with the displayed degree sign. The Clebsch spinor-times-degree14 domain and the degree15/13 targets all have odd total degree, so these signs cancel. The shared irreducible Clebsch embedding introduces one nonzero common scalar per channel, which does not affect commutation. It does not authorize a Euclidean transpose in an arbitrary multiplicity basis.

The incoming arrow is a nonzero scalar times G^-1 A_a^T T_a. Since each A_a has full row rank, compatibility with both arrows is equivalent to [X,L_a]=0, L_a=G^-1 H_a. Indeed ker L_a=ker A_a (real coefficient Gram and rank), so a commuting X descends to a unique target endomorphism; surjectivity then proves incoming compatibility.

The OUTGOING algebra need not be adjoint closed. The centralizer of the G-self-adjoint loops is adjoint closed. Consequently every true solution X and V=G^-1 X^T G lie in the sealed nine-dimensional outgoing algebra. Writing each in its sealed basis gives the exhaustive 18-variable equations

    G V = X^T G,
    V^T H_a = H_a X.

An independent full 100-by-50 system uses unrestricted X,Z:

    G X = Z G,
    Z H_a = H_a X.

GPU modular elimination gives a rational rank lower bound; exact independent characteristic-zero kernel vectors from the 18-variable solve give the opposite bound. Acceptance requires the two bounds agree. Modular zero alone is never used as a rational identity.

## Arithmetic and controls

All coefficient arithmetic is on the GPU. Host code only parses or copies literal artifacts, launches kernels, exports and hashes. Seven full-coordinate Grams use signed128 reductions with input absolute values bounded by 2^32 and fewer than 2^20 coordinates, hence every sum is below 2^84. Primitive Gram entries and exact-elimination entries must be at most 2^60. E basis entries must be at most 2^50. Equation construction is below 2^114; fraction-free 18-variable operations below 2^125; complete 50-variable witness replay below 2^126. Every failure is fail-closed and exported.

The independent modular prime is 2147483647, with all multiplication below 2^62. Export rank, pivots and pivot-product certificate. Verify the reconstructed full witness matrix has the claimed independent rank modulo the same prime; together with exact full residuals this closes any invalid-restriction loophole. Mutate a full-system coefficient of the identity witness and require an actual nonzero residual. Check complete C pairing mask signs and all ten simple source Lie/C identities. Report an explicit scaled idempotent if a certified basis element supplies one, otherwise do not infer absence from that limited search.

Expected peak device storage below 64 MiB, no ambient 2^32 expansion. Four modes: normal, memcheck, synccheck, deterministic replay. Existing seals remain unchanged.

## Independent audit clarifications

The fixed Clebsch embedding pulls the tensor-product contravariant form back to one COMMON nonzero scalar times G across all five source copies, including all cross-copy entries. It is not five independently chosen normalizations. The incoming arrows here are precisely the invariant exterior wedge/contraction adjoints of the declared outgoing channels, not arbitrary reverse arrows.

The modular `moddet` field is the signed elimination pivot product. Its sign includes row swaps involving rows not ultimately selected, so it is not asserted to equal the determinant of the ordered exported pivot-row/pivot-column minor. The full elimination, nonzero pivots, exact kernel witnesses and independent witness rank establish the certified rank bounds.
