# Sixth even H4 source discriminator and fifth divided coefficient

No physical sixth coefficient was evaluated. Inputs are the pinned Γ0 grade-four Khat, marked Cayley Ω and root's checked node-0 grade-eight Jhat. At q=1, K=Khat/q and J=Jhat/q equal their normalized physical-axis versions. Work in the marked low-creator oscillator frame.

## Exact degree-eight projector

The source computes the exterior-degree-eight component of K² by wedge, and independently checks all 12,870 pure grade-eight coefficients by explicit ordinary multiplication of the marked 256×256 K matrix and trace-dual evaluation. Let W=pr₈(K²); its decomposition is
$$
 W=\tfrac5{11}Ω-\tfrac5{26}J+U.
$$
The checks use tr_norm(Ω²)=231/2, tr_norm(J²)=546 and tr_norm(K²)=7. Then U is orthogonal to Ω, J, K and I, is paired-sharp even, and
$$
 \operatorname{tr}_{norm}(U K²)=\operatorname{tr}_{norm}(U²)=19845/572.
$$
At a fixed nonnull axis the potential degree-eight lines are the invariant Cayley, Harm₂ and Harm₄. The first two are exactly Ω and J. Since K(v) is quadratic on a fixed orbit, this orthogonal complement is the unique Harm₄ part of the degree-four product, not another invariant. Its 198 ascending pure grade-eight coefficients are exported as u-clifford.tsv.

The even full-entry trace dual reads tr_norm(UZ)/(19845/572); u-full-dual.tsv gives its sparse normalized coefficients. In the actual equal null active label frame, let C_i=[S_i,Z], S^i=h_i S_(15-i). The signed active double bracket is ΔU=32U, so u-charge-dual.tsv reads
$$
 -\frac{1}{32(19845/572)}\sum_i \operatorname{tr}_{norm}([S^i,U]C_i).
$$
Both are exact rational tables in the common native active orientation. Neither assumes a unit metric or uses supertrace.

There is no single pure U charge cell against Ω,K,J. One exact short contrast of the raw label16 (native low S0) commutator is
$$
 \tfrac{53}{63}C_0[1,0]-\tfrac{17}{21}C_0[3,2]
 -\tfrac{23}{42}C_0[6,8]+\tfrac8{63}C_0[22,24].
$$
The source verifies response 1 to U and zero to Ω,K,J (and scalar, automatically). This alternative to the full dual is valid on the filtered single-axis physical matrix described below, not an arbitrary missing-grade cochain.

## Why H4 first has enough spectators at sixth order

With the verified post-embedding count law, d−u=2k and k+u+n=s at normal order s. Thus at order six there are at most twelve axis-bearing replacements. Grade eight demands eight common left theta rails. Pulling them through the co-rotating detector at fixed nonzero q gives q⁴ times an axis-stabilizer action, which fixes the equivariant test. Any additional left pair contracted to grade eight contributes only q and the signed H pairing. A pure Harm₄ test needs four remaining *independent directional* factors; zero or two spectators, or scalar factors made only of q, cannot pair with it on the full compact orbit. Hence it first survives at sixth order, precisely eight left rails and four directional lambda/right spectators with no scalar normal factors. At degree twelve the only even harmonic candidate is H₂ by grade-four exterior duality. It would require all twelve left rails, whose q⁶ stabilizer pull-through leaves no spectators and averages the noninvariant line to zero. Grade ten has the grade-six character and no allowed harmonic. The lower potential lines at this order are I,K,Ω,J. These assertions need complete cochain covariance and compensated multiplicity Reynolds with co-rotated left test; they are not justified by a frozen detector or a single angular value.

## Sixth normalized difference and constant-lift precision

Use the signed common-frame convention (E=M_- - (M_+^\dagger)^{-1} S), where S is the scalar beta Gram in alpha units. Write the paired even M as (aI+T), with scalar a_j and (T=δ^3T_3+δ^4T_4+δ^5T_5+δ^6T_6+\cdots). Here (a_1=9,a_2=93/2,T_3=K/7,T_4=9K/7); the fifth components, whichever are bound, are not substituted for the unknown sixth. Let (S=1+18δ+174δ²+g_3δ³+\cdots). Exact formal inversion gives (a^{-1}I-a^{-2}T^\dagger+a^{-3}(T^\dagger)^2+O(δ^9)). Since the first two nonconstant coefficients of S a^{-2} vanish, its third is (g_3-2a_3-837). Thus the non-scalar contribution to E6 is
$$
 T_{6,-}+T_{6,+}^\dagger+(g_3-2a_3-837)T_3-(T_3)^2,
$$
where the square includes a scalar component that must be included if re-splitting into trace/trace-free parts. With (d_j=[δ^j](a²-S)), the separate scalar term before that re-splitting is (d_6-9d_5+(69/2)d_4+(108-a_3)d_3). This accounts for arbitrary lower scalar g choices; none adds an H4 term. Scalar g3 chosen to match the cubic scalar sets the displayed T3 multiplier to zero. A direct truncated-series control on noncommuting matrices checks these signs and lower coefficients in 175 planted cases.

Projection to U gives (m_{6,-}^{H4}+(m_{6,+}^\dagger)^{H4}-U/49). For the paired same-axis reconstruction grade eight is self-adjoint and H4 is axis-even, so if d6 is the unknown one-edge U coefficient, this becomes ((2d_6-1/49)U). The forced trace contribution is exactly −405/572. A scalar endpoint Gram continuation cannot change it. Zero of this strict trace-free channel would require d6=1/98, **not** d6=0.

For the divided charge at δ⁵ first subtract the *complete* homotopy of each bound lower constant lift (δ^j E_j) (so its upper block includes all higher q-label jet factors), not just its leading commutator. The leftover new coefficient is then ([q_0,E_6]) since the actual endpoint active labels coincide at the null projection. The displayed contrast detects its U coefficient. Changing any lower lift by a higher-order nonconstant tail changes this allocation and can shift the sixth defect; such a tail is not part of the stipulated constant-lift subtraction. Strict seventh claims or a sixth physical numerator are outside this source-only preflight.

Rebuild cargo build --release --offline. Main executable arguments JHAT_CHECKED_TSV THIRD_KHAT_TSV OMEGA_NATIVE_TSV; inputs SHA-bound internally. Run cargo run --release --offline --bin series for independent formal arithmetic. No evaluator or old panel replay.
