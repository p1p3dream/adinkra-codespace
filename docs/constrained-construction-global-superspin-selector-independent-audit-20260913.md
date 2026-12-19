# Independent audit of the global superspin selector

September 13, 2026. This is a read-only audit of the convention gate, the
joint-kernel argument, the actual-source repair, and the origin boundary. It
does not alter any sealed output and contains no new target-action run.

## Conclusion

The convention identity and the coefficient `+1/48` are correct in the bound
source convention. The fixed-null component family is exactly 36 corrected
Spin9 rotations plus nine null rotations. In the full intrinsic image fiber,
the unique even Morita Spin9 scalar and its certified nonzero socle generator
are sufficient to prove exact rank-256 kernel equality.

The original v1 actual-source inference was not valid: an inclusion of DVR
lattices need not remain injective after reduction modulo `s`. The separate
actual-C repair fixes this without asserting whole-fiber injectivity. It proves
equality of the complete Morita type-1 image lattices before specialization,
so the specialization kernel has no scalar isotypic part. Since every selector
solution must have that type, no extra actual-C solution can hide there.

Subject to binding that repair beside the v1 receipt, no blocking issue remains
on the complex nonzero null cone or its pointwise Majorana real form. The v1
selector receipt must not be cited alone for actual-C equality.

## 1. Independent convention and sign check

Let

    B=H(p)C,                    {Q_i,Q_j}=-2 B_ij,
    A=Gamma_abc C,              S=A_ij Q_i Q_j.

For antisymmetric `A`, direct use of the odd algebra gives

    [Q_i Q_j,Q_k]=-2 B_jk Q_i+2 B_ik Q_j,
    [S,Q_k]=-4(AB)_ik Q_i.

The normalization `W=p_[a J_bc]` contributes a factor `1/3`, while
`Sigma_ab=[L_a,L_b]/4` contributes `1/4`. Consequently

    12[W_abc,Q]
      =p_a[L_b,L_c]+p_b[L_c,L_a]+p_c[L_a,L_b].

For `Delta=W+cS`, the bilinear contribution to `12[Delta,Q]` is
`-48c AB`. The exact integer matrix identity is

    cyclic(p[L,L])-AB=H(p)^T Gamma_abc.

Therefore `c=+1/48`. The plus sign is forced by the repository anticommutator
sign. An opposite sign gives `cyclic+AB` and does not satisfy the identity.

I independently decoded the bound `SQPGATE1` gamma payload and `DUAL3201`
charge payload and replayed the identities with integer matrix products on the
CPU. The replay gave:

    C^T=-C, C^2=-1                                      pass
    {L_a,L_b}=2 eta_ab                                  123904 entries
    H_a C symmetric                                      11264 entries
    Gamma_abc C antisymmetric                           168960 entries
    cyclic(p[L,L])-AB=H(p)^T Gamma_abc                 1858560 entries
    null-frame slash coefficient containment            168960 entries
    rank H(H_1+H_6)=16                                      pass

There is one index-orientation point worth stating explicitly. For fixed
`Q_k`, the coefficients of `[Delta,Q_k]` are a column of
`H(p)^T Gamma_abc`. It is those coefficient columns, not the matrix rows, that
belong to the slash-generator span. At the frozen null point, writing
`N=H_1+H_6` and `B=NC`, the independent replay checked

    (H(p)^T Gamma_abc)^T B=0

for every triple. Since `B` is symmetric of rank 16 and the row space of `N`
is its 16-dimensional left radical, this proves the required containment.
The proof note's phrase "lies in the row span" is correct only with this
column-of-the-commutator interpretation.

## 2. The 45 components and their meaning

At `p=H_1+H_6`, the covector is `q=e^1-e^6`. Choose the nine-dimensional
screen with indices

    0,2,3,4,5,7,8,9,10

and a complementary null covector `n`. Exterior multiplication by `q` has

    ker(q wedge -)=q wedge V,       dim ker=10,
    rank=55-10=45.

The sealed unit minor and ten explicit kernel vectors certify these two
bounds. In the adapted light-cone basis the image has the direct component
split

    q wedge Lambda^2(screen)        36 components,
    q wedge n wedge screen           9 components.

The first family contains `J_ij` and the active-Clifford bilinear correction.
It is exactly the corrected Spin9 action. In the second family, the quadratic
term has no active-active block after the slash condition, so it vanishes in
the radical quotient; the remaining operator is the stabilizing null rotation.
Thus the second family sets all nine little-group translations to zero. The
ten-dimensional kernel of exterior multiplication consists of the unused
opposite-null and boost directions in lower-index bivector coordinates. It is
not a missing family of stabilizer equations.

The GPU gate certifies the coefficient and the exterior rank, while this
light-cone decomposition supplies the operator interpretation. Rank 45 alone
would not have supplied that interpretation.

## 3. Exact kernel in the full image fiber

The slash equation is annihilation by all 16 radical supercharges. After
active-Cl16 Morita reduction, its kernel is therefore the radical socle. The
36 corrected rotation equations then restrict the multiplicity vector to the
Spin9 scalar subspace, and the remaining nine equations require trivial
null-rotation action.

The full reduced Morita character is

    S_b tensor (84+36),
    S_b,even=44+84,       S_b,odd=128.

It has exactly one scalar, in the even `84 tensor 84` channel, and no odd
scalar. This is stronger than uniqueness of the physical isomorphism class.
Uniqueness of one already constructed physical submodule by itself would not
exclude different socle constituents. Here every joint solution is first
forced to be a Spin9 scalar, and the complete character bounds that space by
one line.

The primitive scalar class is nonzero, is killed by all radical charges and
all corrected null rotations, and its active-Cl16 orbit is the sealed
`(44+84|128)` module. Hence the one-line upper bound is attained. Morita
inversion gives an exact 256-dimensional joint kernel in the full intrinsic
image fiber.

## 4. Original actual-C blocker and its repair

The v1 theorem said that `M_C subset M` allowed the actual-source fiber to be
intersected with the full fiber. This is false in general because

    M_C/sM_C -> M/sM

need not be injective. The actual-C premise explicitly leaves whole
specialized injectivity unproved. This was a blocking gap in the v1 argument.

The repair uses only the required isotypic lattice. Apply the constant active
Morita idempotent and constant rational Spin9 scalar projector. Their
denominators are coefficient-field units, so their images are DVR direct
summands and commute with reduction modulo `s`. The actual-source proof shows
that both constraints vanish identically on the entire type-1 source summand:

    U_type1 subset C_sigma.

Since `F` commutes with the active Clifford action and with Spin9,

    F(U)_type1=F(U_type1)
                subset F(C_sigma)_type1
                subset F(U)_type1.

Thus

    (M_Csigma)_type1=M_type1

as integral DVR lattices, not merely as generic vector spaces. Reduction is
therefore an isomorphism on the complete type-1 part, and the kernel of the
whole specialized inclusion has zero type-1 component. The equality also
retains parity: the constraints and `F` are even, while the full character has
one even scalar and no odd scalar.

Every actual-C selector solution is forced by slash and the 36 corrected
rotations into this same type-1 sector. It follows that the noninjective parts
of the specialized inclusion cannot create another solution. The known
physical orbit lies in each sign branch and maps isomorphically to the full
physical orbit. This proves exact actual-C kernel equality while making no
claim about any other isotypic component.

## 5. Covariance, gluing, and real descent

The orbital term in `p_[a J_bc]` cancels identically, so the selector is an
`A`-linear polynomial operator on the null-coordinate module. Right `Q`
commutes with the even left-`D` image operator and preserves both source
constraints. The total Lorentz action preserves the image and the constraints.
The exact commutator identity proves stability under all supercharges once the
slash equation holds.

`Spin(11,C)` is transitive on the nonzero complex null-vector orbit. The
fixed-frame equality therefore transports to every point of that orbit.
The 36 rotations and nine null rotations give the complete stabilizer action,
so the fibers glue equivariantly rather than depending on a complementary
null vector or a moving Morita vacuum.

The gamma matrices, charge matrix, coefficient `1/48`, source constraints,
and image operator are canonical-real. The existing actual-C real receipt
proves that each sign branch is preserved separately by the pointwise
Majorana involution. Covariance then preserves the repaired kernel equality
and restricts the involution to the physical subbundle. No Fourier
momentum-sign convention is added by this claim.

## 6. Origin and base-change boundary

All equality statements above are on the punctured null cone. At the origin,
the combined operator is

    Sigma:N -> N^197,

not a map into a free module. The target `N^197` may itself contain
origin-supported torsion. Therefore the raw kernel need not equal the
saturated closure, and torsion in `N` need not be killed by `Sigma`.

With `T=H^0_m(N)`, `K=ker Sigma`, and `K_sat=(K :_N m^infinity)`, the possible
saturation defect is detected by the origin-supported image of
`Sigma|K_sat` in `T^197`. Kernel formation also need not commute with the
origin fiber. The relevant injectivity and surjectivity defects require an
actual finite presentation and its Tor boundary maps. None of the punctured
orbit, covariance, or scalar-isotypic arguments determines them.

Accordingly this audit proves no rank-256 origin fiber, no local freeness at
the vertex, no equality between the raw kernel and a chosen saturated closure,
and no free gauge resolution.

## 7. Bound receipts

- Global convention seal:
  `54364197459e3b6996e260c9b3b1f207564517e4c20e91005048cd377aef055d`.
- Historical v1 selector seal, valid only with the repair for actual C:
  `6733938f56ad156cd6620df8f10eee3395fd59b2460d1d34cf17c09b12db1f00`.
- Actual-C base-change repair:
  `3468ca607c893ccb5bd120077e3dcb1acdd1a4175bdc972f79c4497aa3b98695`.
- Generic-null socle seal:
  `0d5ba98896e8dfa6d9e5a0574e3a2c1f1a25f1e4de5011ed6244561cb71555cf`.
- Physical actual-C seal:
  `5423aabebccc62df63dd92151f292c7b836b562c7ea0c2526c11ca94e13e3a98`.
- Actual-C pointwise real seal:
  `56e089446603fc77369957c9c45fc38ea36f10c59cf062df468f18ee52ef460e`.
- Origin/Tor interface gate:
  `4ab59c1bea8e8a9b4086ba1450525dcd1adbe1894e7aa466c7dd0444c0ff4be6`.

The v1 selector seal is an analytic join and reports no direct actual-image
joint-kernel matrix computation. The repaired theorem is exact because of the
complete character, the nonzero outgoing socle certificate, and the
type-1 lattice equality, not because the analytic receipt wrote rank 256.
