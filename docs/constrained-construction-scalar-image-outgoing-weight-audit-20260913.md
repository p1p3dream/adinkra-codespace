# Independent outgoing weight and overlap audit

This note audits the proposed structural outgoing-zero argument. It uses the separately established target-envelope inventories as premises: target16 has spin7 plus spin6 as its entire q²=36 support envelope, and target9 has spin7. Lower sl2 spins have no q=±6 and are annihilated by F. No commutator between A and the sl2 Casimir is assumed.

## Scalar input and coefficient field

Let c=115075344384000 and F=Fhat/c. This constant is a unit in the characteristic-zero coefficient field. Set t²=s and T=t^N. The pinned PBW formulas give F(s)=t16 T^-1 F(1)T. The newly certified actual image generator is m(s)=t19 T^-1u, with u[12,13]=(12,1) and N degrees3,5,7,9,11,13. It is not divided by s3. F(1)u=u.

## Constant N2 overlap

For spin6, use Sym12 with B=N-8. N2 is the extreme weight-6 monomial y12. Changing from B to q axes replaces y by a nonzero scalar times x-y. The q=+6 coefficient is nonzero (unnormalized coefficient1).

For spin7, use Sym14. N2 is weight-6, represented by x y13. After the same axis change its q=+6 coefficient is the coefficient of x13 y in (x+y)(x-y)13, namely1-13=-12. This is nonzero. Phase, square-root and basis normalizations are nonzero coefficient-field units and do not affect surjectivity.

Parity P=(-1)^N commutes with the q²=36 projector and exchanges the q=±6 lines. Each spin therefore has one P-even line in that pair, and the displayed nonzero coefficient proves projection of its constant N2 line onto that line is onto. Direct sum yields the required surjectivity for16, and the spin7 argument alone gives9. More explicitly, on the even q-pair the projection-overlap scalars are alpha6=2(1/64)^2=1/2048 and alpha7=2(-12/128)^2=9/512. The spin7 source and target monomial binomial norms coincide (both14). Thus a constant preimage is b2=P_N2[(512/9)Pi7+2048Pi6]z, omitting Pi6 for target9. These are representation identities independent of physical basis normalization.

## Radical action

A reduced radical generator has homogeneous weight1:

    R(s)=t T^-1 R(1)T.

This follows directly from exterior creation plus/minus s times contraction in the fixed D-PBW model. It flips P and commutes with F, since it is the reduced right-Q action and F is even left-D multiplication. The active parity factor has weight0 and does not alter the argument.

Thus R(s)m(s)=t20 T^-1 z with z=R(1)u. It is in the even q²=36 target envelope and F(1)z=z. Choose a constant N2 vector b2 whose q²=36 projection is z. Since F kills the complementary q spectrum, F(1)b2=z. Consequently

    R(s)m(s)=s F(s)b2 in sM.

All expressions descend to s: output degrees are even and all powers of t are even. This is an integral image-membership proof, not merely vanishing in the ambient specialization.

## Corrected null rotations

In the fixed null frame p(s)=k+(s/2)n, the stabilizer lift is J_i(s)=(k-(s/2)n) wedge e_i. Its spinor action is off-diagonal in the fixed active/radical split: active maps to radical with constant coefficient; radical maps to active with coefficient proportional to s. The label action must use the pinned covariant-spinor transpose, not silently the untransposed gamma action. Independently, its off-diagonal coefficients satisfy L B+B L^T=0 for B=diag(s h_r,h_t); the constant active-to-radical block forces the reverse block to carry s. This verifies the same direction in the declared D-generator convention. The induced PBW derivation therefore changes radical exterior degree by+1, or by-1 with a factor s. It has the same homogeneous weight1 and flips P. There is no active-active block for this stabilizer generator.

To descend to Morita multiplicity subtract T_J=-(1/2)g^ab Q_a R_b, where [J,Q_b]=R_b. Direct Clifford expansion gives [T_J,Q_c]=R_c. Active Q has weight0, radical R weight1, so T_J and corrected J have weight1. Each commutes with F; the raw J does because it fixes p(s) and F is covariant, and the correction does because it is built from right-Q actions. Both commute with q. A fixed active-Clifford idempotent gives an algebraic Morita splitting without a moving-frame differentiation term.

The same constant N2 projection proof for target9 yields corrected J m in sM. Once radical action is zero modulo sM, the correction T_J is zero on the generated physical submodule, so raw and corrected null rotations agree there. Both are then zero.

## Scope and pending join

The above is conditional on the exact target-envelope inventory and its same q/N normalization. It does not require actual target A matrices or preservation of the sl2 Casimir by A. The nonzero scalar class is supplied by the separately certified primitive image generator, not by its saturated vector w=m/s3. This argument concerns a physical equation-kernel submodule of the image-sheaf fiber. It does not create a direct quotient, identify the source-constrained lattice, prove an off-shell irreducible scalar reduction, or recover the old pointwise null image.
