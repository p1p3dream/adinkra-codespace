# The frozen null lifting defect is killed by the eighteenth momentum power

19 November 2026. This improves the [earlier finite bound](physical-fk-frozen-null-global-lift-bound-20261119.md) from \(\mathfrak m^{632}\) to \(\mathfrak m^{18}\). It applies to the unchanged selected physical curvature image on the full exact mass shell. No hook-zero equations are added. It does not assert that the vertex defect is nonzero or that 18 is optimal.

## The four-form determines the selected regular physical state

At any nonzero null momentum the selected physical curvature quotient \(\mathcal T_p\) is the [simple 256-dimensional right active module](physical-fk-frozen-null-radical-extension-20261119.md). Projection to the literal ordinary four-form is right-PBW linear and nonzero on the normalized physical state. Thus it is injective on this **regular superfield** quotient. This is not a claim that a single bottom-component four-form determines independent Einstein and gravitino solutions of the ordinary Euler equations.

It follows that a coefficient-linear section \(s_*\) of the frozen curvature map at the reference null point can be defined using only the four-form input. Invert the four-form projection on \(\mathcal T_{p_*}\), lift the result to the old selected source, and extend that map linearly to the ambient spinless four-form with regular PBW coefficients. Averaging the extension under the Spin central involution preserves the section and makes it commute with the centre. One may in particular choose its image to represent the earlier equivariant section of the revised source gauge quotient. No right-PBW splitting of the raw source is used here.

## Multiply the chart transforms before estimating their poles

Let \(a=p\cdot n_*\), \(t^2=a\), \(p=a p_*+v-v^2 n_*/(2a)\), and use the same chart transport \(g=u(v/a)b(a)\). In the vector representation its forward formulas are
\[
g p_*=a p_*+v-\tfrac{v^2}{2a}n_*,\qquad
g e_i=e_i-\tfrac{v_i}{a}n_*,\qquad g n_*=a^{-1}n_* .
\]
The pole part has image in the single \(n_*\) line. In the inverse it has only the \(p_*\) input column. Consequently any exterior power of the vector representation has pole at most \(a^{-1}\), including the four-form. Terms with two pole columns or rows vanish by alternation.

Writing \(H(v)=\Gamma(v)\Gamma(n_*)/2\) and using \(H=\Pi_-H\Pi_+\), the *combined* spin transports are
\[
g_\Sigma=t\Pi_+ +t^{-1}(\Pi_-+H(v)),\qquad
g_\Sigma^{-1}=t\Pi_-+t^{-1}(\Pi_+-H(v)).
\]
Both \(t^{-1}\) coefficients have rank at most 16, even as polynomial matrices in \(v\). Thus on the antisymmetrized PBW space the pole in \(t\) is at most 16 for either transport, across all exterior degrees. The ordered PBW basis changes are polynomial and do not increase poles.

The frame source lies in vector times spinor, so its combined pole in \(t\), including PBW, is at most \(16+2+1=19\); the scalar source needs at most 16. The inverse four-form transport needs at most \(16+2=18\). The transported section from the four-form therefore has pole at most 37 in \(t\). It is even in \(t\) by the central averaging, so its pole in \(a\) is at most **18**. The [exact verification](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-refined-lift-bound.json) checks the complete symbolic inverse product of the vector matrices and the leading-image and leading-domain spinor identities. This estimate avoids counting shear and boost poles separately.

For every physical polynomial section \(y\), this produces a polynomial source lift of \((p\cdot n_*)^{18}y\). The output and selection equations hold on the chart and hence as coefficientwise polynomial identities in the exact mass-shell domain.

## Use the entire null orbit of chart forms

Put \(S=k[p]\) and \(R=S/(p^2)\). The degree-\(d\) homogeneous classes \((p\cdot n)^d\), as \(n\) runs over the null cone, span \(R_d\). To see this directly, a functional on \(R_d\) corresponds under the nondegenerate differential pairing to a harmonic degree-\(d\) polynomial in \(n\), since it annihilates \(p^2S_{d-2}\) before passing to the quotient. If it also kills every null power, this harmonic polynomial vanishes on the irreducible quadric and is divisible by \(n^2\). A nonzero harmonic polynomial cannot have that factor: if \(h=(n^2)^j b\) and \(b\) is homogeneous and not divisible by \(n^2\), reducing the Laplacian at the lowest power of \(n^2\) yields the nonzero coefficient \(2j(11+2\deg b+2(j-1))b\). This is a contradiction. The span result holds after scalar extension and descends in characteristic zero.

Every null chart form to the eighteenth power annihilates the vertex cokernel by covariance. Their span is all of \(R_{18}\), which generates \(\mathfrak m^{18}\). With the notation \(I=F_{\rm ord}(C)\) and \(\mathcal T\) for the independent selected physical curvature module, this proves
\[
\boxed{\ \mathfrak m^{18}\mathcal T\subseteq I\subseteq \mathcal T\ } .
\]
For the revised gauge quotient, the same argument using representatives of its equivariant section shows that its section multiplied by \(\mathfrak m^{18}\) already has representatives in the ordinary polynomial module \(C/G\), rather than only its reflexive hull.

The bound does not identify the annihilator below degree 18, exhibit a nonzero vertex class, or yield an unchanged polynomial matter gauge arrow on the full off-shell space. It reduces the remaining local image calculation to a finite \(\mathfrak m\)-adic range of 18 layers.

The [radical-supported lift continuation](physical-fk-frozen-null-supported-lift-bound-20261119.md) supersedes this exponent with **15** for the original selected physical image. It uses the actual degree-15 and degree-16 lift and cancels the transverse-square factors of the large Clifford shear minors on the exact null cone.
