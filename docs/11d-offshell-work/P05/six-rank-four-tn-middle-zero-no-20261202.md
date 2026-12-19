# Full visible rank four: the common zero-graph chart is excluded

For the fixed c=0 returns and total and visible rank four, the two original graph ranks cannot both be zero. The [probe atlas](six-rank-four-tn-probe-atlas-20261202.md) excludes middle probe rank two on TN and forces augmented rank three, hence restricted core rank at most one. The [three-minor certificate](six-rank-four-tn-middle-one-no-20261202.md) excludes middle probe rank one. Here is the exclusion of the remaining middle probe rank zero. It uses the actual common metric constraints between channels of one tensor but does not require the partner metric equations.

**The reference rank cap.** In the zero-middle-probe family the visible four-row matrix Q satisfies ker Q=span(Aw,Bw) for a nonzero w in four probe coordinates. On each side the middle and outer restricted cores split orthogonally. All four middle source coordinates lie in the augmented kernel. Use G₁₁/2 as the reference metric on both outer diagonals. If the whole middle core is zero this equals the actual outer metric, and the restricted reference outer core has rank at most one. Otherwise the middle core has rank one and the actual outer restriction vanishes; the reference outer metric differs by rank one on each of its two diagonal blocks. In all cases the reference outer restriction must have rank at most two.

**The five-dimensional restriction.** First impose just f₀ A+f₂ B=0 on two six-entry TN rows f₀,f₂. These rows lie in a fixed eight-dimensional space with basis matrix P=[U,V]. The literal reference Gram H on this space is nonsingular on each tensor side. The outer rows must further satisfy f₀,f₂ in rowspan Q, so both must annihilate Aw and Bw. Since UA+VB=0, the four conditions reduce to the three columns

    D(w) = [ UA w , UB w , VA w ].

In these eight coordinates the outer restriction is E={c : c D(w)=0}. If dim E>5, nonsingularity already gives rank(H|E)≥2 dim E−8>2. Otherwise dim E=5, and rank at most two requires its entire three-dimensional orthogonal complement to lie inside E. Equivalently D(w)† H⁻¹ D(w)=0. This is nine equations of bidegree (1,1) in the projective coordinates of w and their conjugates.

**No common zero.** Multiply these nine polynomials by the sixteen monomials of bidegree (1,1). Their 144 coefficient rows span the full 100-dimensional space of bidegree (2,2). The checker records 100-row minors with determinants 54137 and 47770, respectively, modulo 65537 with i mapped to 256, proving full rank over the Gaussian rationals. Hence a simultaneous zero would kill every monomial of bidegree (2,2), including |wⱼ|⁴ for each coordinate. This forces w=0 and excludes all projective patches, without selecting trial metrics or testing sample planes.

[Exact checker](../../../scripts/offshell11/p05_six_rank_four_tn_middle_zero_no.py) · [Minor certificates](six-rank-four-tn-middle-zero-no-20261202.json). At least one original graph must be nonzero; rank four itself is not excluded.
