# Exact marked-to-compact-Morita trace bridge

Let S be the 256-state left active Clifford simple, M the actual compact cochain multiplicity, and T one of the even irreducibles 44 or 84. Use the signed left oscillator highest masks 0 and 192, not the archived right-dual highest masks 255 and 63. The left creation and annihilation frame has +2H on annihilations. The matrix unit from 192 to 0 is −P0 S7 S6/4, with S6 first; extracting just one fixed left component is not a compact-singlet projector.

Choose the exact PBW basis v_i = D_i x on the marked highest x and let xi_i be its dual left functionals, extended by zero to the other compact types. For a compact-equivariant F the expression

    m_T = (1/dim T) sum_i (xi_i tensor 1) rho_raw(D_i) F(x)

is the partial trace of F on T and hence an actual compact singlet in the cochain multiplicity. For an equivariant ordinary map F(x)=x tensor m, it gives m without any dimension factor. There is no need to acquire independent physical coefficient arrays on 44 or 84 different inputs; formal covariance gives every descendant from one marked cochain. A fixed highest choice alone can leak nonsinglets before the quotient. The finite oscillator checker verifies the left root/charge commutators, all Cartans, all dual pairs, and the commutation of the resulting compact projectors with every generator.

Each listed chronological root acts as four times the archived generator on all relevant factors. Acting on a polynomial cochain includes the λ polynomial, left active slot, right multiplicity and dual exterior slots; evaluation at the fixed gravitational point is after the compact transport. The adjoint order is the reverse of the stored chronological list. Moving the root action to the input side via equivariance is equivalent and can avoid working with the full polynomial array.

contractions.json binds the 44-term normalized scalar detector with the exact left trace. Its leaf lists [word_id,detector_row_id,t,dual_num,dual_den,normalized_residue]; the exact factor is dual_num/dual_den times the detector coefficient divided by dim(T). After the word, the raw coordinate is (r,t,u,dual_mask) from the two row tables. The 44 has 5016 formal leaves and 43 cached nonidentity compact actions, depth at most 16. The 84 has 7744 leaves and 83 actions, depth at most 18. These are not physical raw address counts. The relative scale between chosen ordinary axes and oscillator axes must be respected in absolute comparisons; zero versus nonzero is independent of nonzero axis normalization.

This bridge alone reads no seed and certifies no candidate regularity, closure, or occurrence. Compile offline release. Invoke the main binary with pinned signed operator tables and the archived right-dual highest control. Invoke bind with the resulting bridge and pinned detector.
