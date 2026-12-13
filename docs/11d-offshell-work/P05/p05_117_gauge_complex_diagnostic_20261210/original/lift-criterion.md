# Original selected 117 strict Hom gate

Read-only audit, 2026-12-10. Original F -> S, both opposite traits. The symbols F,S refer to the actual saturated selected lattices and the equation suspension, not a minimal active retract.

## Exact two-column certificate

Over R=Q[delta]_(delta) (extend constants for opposite g if needed), choose any generic basis (b1,b2) of the even reciprocal joint Hom, including charge and generic stabilizer invariance. Generic reciprocity identifies A=(Phi_-)^st and B=Phi_+; D_-^st A=B D_+. The space really has two dimensions over Frac(R); its splitting extension adjoins sqrt(-delta), and is ramified. Let r_j be the two-component row coordinates of all entries in A and B in integral bases on F±,S±. The row lattice M=sum R r_j has full rank. The full integral strict Hom is the dual row lattice M^vee. These raw entries cannot be replaced by entries in an unsaturated Laurent cyclic frame.

Choose lifts of one nonzero plus equation class and opposite physical field with nonzero benchmark pairing. Form the same two-component row w by evaluating the two B on these lifts. It belongs to M. Changing the lifts changes w by delta M, by chain reciprocity and the D0 equations. Active Schur simplicity means this one marked scalar detects the whole physical Hom; a nonzero scalar can be rescaled by a unit to the fixed benchmark. The exact yes/no obstruction is w in delta M (all vanish) versus w outside delta M (a strict lift exists). Equivalently if
    a = min_{i,j} v_delta det(r_i,r_j),
    b = min_j v_delta det(w,r_j),
then b>=a and all vanish iff b>a. Proof: det M has valuation a; in a basis of M the second difference is the minimum valuation of w's two coefficients. Thus one rank-two determinant valuation and one marked wedge valuation are enough, but each needs certificates for the global minima.

On a single geometric line after the quadratic extension, use the ramified DVR, generator b, and m=min valuations of the entry rows. If r is the marked scalar valuation, the primitive generator pi^-m b lifts at the geometric closed point iff r=m. This test is not equivalent to the descended two-column test: generic sheet projectors need not preserve either lattice and mixed sheets can cancel leading poles. The physical residue of the original trait is mod delta; new closed-point tests over the ramified DVR are mod pi, with delta a unit times pi^2.

## Choice-free modular formulation

Use a finite free variable module X of even integral chain components; impose an integral operator T with chain, Ward, generic stabilizer and reciprocity equations (clear any fixed denominators; choose a finite Lie algebra generating set whose generic kernel is exactly the joint Hom). Strict maps form ker T. Let e be the largest finite Smith order of T (0 if all nonzero factors are units). For any N>=e+1, ker(T mod delta^N) has precisely the same reduction mod delta as ker T. In Smith coordinates each nonzero direction is divisible by delta^(N-e_i), and kernel directions are free. Thus append the marked scalar residue equation and solve at finite order with a proved e-bound. Any nonzero rank-maximal minor gives an upper bound on e via valuation. A failure at any truncation is definitive, but success through a guessed jet order is not.

## Actual producers inspected / missing data

- docs/11d-offshell-work/P05/p05_117_kinetic_test_20261209/generic/README.md and generic/SHA256SUMS: generic symmetric Schur lines, norm-clearing existence and explicitly no measured pole orders or residues on actual F,S. Producer is an existence proof, not two rational pairing matrices.
- Same package frame/README.md and selected-opposite-v2.json: binds single117-field-eta.json.gz (a5439eb4...) and D_eta-single117-equation.json.gz (8bc08b2b...) and checks an adjacently transported equation coefficient; these are evaluated compact Morita coefficients, neither saturated bases nor an ambient trace on arbitrary products. The Laurent representative is explicitly not assumed integral. selected-ward-test.json is the ordered-product rank receipt, not a Hom frame.
- docs/11d-offshell-work/P05/p05_117_coupled_aux_gate_20261209/inventory/README.md: exact generic Hom dimension two, explicitly not an integral saturation or first-normal calculation.
- docs/11d-offshell-work/P05/p05_full32_standalone_117_punctured_null_review-20261208.md: gives the actual cap/intersection and proves its bases exist but does not list these bases. Standalone archive SHA-256 a1aaca4d6aa10ded43b91defa7cf41d15c1452198572dfa43e122e7bee8bcf3f.
- docs/11d-offshell-work/P05/p05_117_onshell_complex_20261209/{README.md,ordinary/README.md}: benchmark ordinary +2 for A234 in the equation convention and a constructed minimal active bilinear, not an evaluation of either generic comparison.
- docs/11d-offshell-work/P05/p05_full32_cartan_opposite_isotropic_pair-20261203.md and previous radical extension: crossing-sector Ward controls in the larger Cartan model, neither generic joint intertwiners nor lattice generation for selected 117. The selected kinetic note explicitly disallows transferring the larger signed rank defect by restriction.
- docs/11d-offshell-work/P05/p05_117_selected_four_input_joint_pilot_20261208.md gives actual Laurent reads but for maps from a source 4-form into another cochain space, not opposite reciprocal Hom into the field dual. Likewise null-overlap coefficients live on the retract and are not a row of B.

No primitive joint Hom generators, certified conductor/finite Smith bound for T, or even a marked row w of the generic comparisons were found in these producer packages. D's unit/one Smith bounds control D^-1, not the normal pole order of any proposed generic bilinear on the saturated field lattices. No replay or dense solve run.

## Small ramified algebra control (not selected charges)

Let pi²=delta, F=S=R², D=[[0,delta],[1,0]]. The generic split field forms K_±=[[1,±pi],[±pi,delta]] are supported on the two D eigenlines. The comparisons B_±=K_±D^-1=[[±pi/delta,1],[1,±pi]]. The primitive integral single-sheet generator is pi B_±, and its scalar on C=e0, P=e1 is pi, hence zero mod pi. Yet B_++B_-=[[0,2],[2,0]] is descended integral with physical scalar 2. Thus knowing both separate geometric-line obstructions would not decide the original two-column gate.

Conversely the same quadratic generic module can be given S=span_R(1,delta j), F=span_R(delta,delta j) inside K(j), j²=delta, with D inclusion. The two generic Schur forms are evaluations at j=±pi on each argument. Dividing either comparison by delta now gives integral primitive [[1,±delta pi],[±pi,delta²]], with physical scalar 1, because D=diag(delta,1) in these bases. Ramification and a simple crossing alone force neither outcome on a geometric line.

## Sparse marked-tensor obstruction

Dually let Y be the even integral tensor variable module for S_+⊗F_- and S_-⊗F_+, quotienting by the transpose of the constraints above: Ward relations, stabilizer relations, covariance and D-reciprocity. For the resulting Q use its torsion-free quotient Q_tf. Its dual is the integral Hom; the marked tensor xi=e_+⊗p_- has zero response on all facets exactly when xi lies in delta Q_tf. In the unreduced generators this means there is an N>=0 with delta^N xi in delta^(N+1)Y plus the relation span. An explicit sparse relation of this kind would veto the response without a full Hom frame. No such relation is in the inspected producers.
