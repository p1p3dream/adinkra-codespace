# The parity-preserving fixed 77 family has no curvature on any central base

20 November 2026. Impose the ordinary Einstein and Rarita Euler equations, the unchanged four-form descendant, and both actual uncurled gravity laws. For the fixed corrected 77 frame columns with central coefficients and an arbitrary independent parity-preserving scale, **every ordinary curvature is zero over every central coefficient module**. There is no mass-shell, flatness, finite-length or jet-depth hypothesis. This is a physical curvature exclusion for the fixed family; it is not a construction of an off-shell \(F\) or the independent \(K\).

With both parities allowed, the same argument proves zero Riemann and Rarita curvature and confines any remaining four-form to exterior degree 32. Its coefficients still lie in \(qB\cap\operatorname{Ann}_B(\mathfrak m)\). The known unrestricted cubic-jet witness has that exterior degree and is not eliminated by this theorem.

## The only candidate gravitino is a gamma trace

The [arbitrary-base socle theorem](physical-fk-corrected-77-arbitrary-exact-shell-20261120.md#arbitrary-base-the-first-momentum-power-already-kills-all-curvature) puts every possible Rarita curl in exterior degree 32. Its coefficient comes only from the exterior-degree-29 scale row \(s_{29}\): the frame cannot reach degree 32, the strict scale gravitino adds three exterior labels, and any PBW contraction or explicit momentum in the potential is killed by taking the curl, since \(\mathfrak m^2s_d=0\) in the high bands.

Let \(\Sigma\) be the 32-dimensional spinor. The top exterior output of the uncontracted scale gravitino is a constant Spin(11) map from \(\Lambda^{29}\Sigma\) to \(V\otimes\Sigma\), after identification of the invariant exterior volume. Its input is dual to \(\Lambda^3\Sigma\). The Weyl alternant applied to the 4,960 triples of the 32 spin weights gives precisely
\[
 \Lambda^3\Sigma=(00001)\oplus(01001)\oplus(00101)
                =32\oplus1408\oplus3520.
\]
In contrast, \(V\otimes\Sigma=(00001)\oplus(10001)=32\oplus320\). The only common summand is the gamma trace. In particular the top strict scale gravitino has the form \(\psi_{a,32}=\Gamma_a\chi\) for a spinor \(\chi\), as far as its ordinary curl is concerned. This use of Spin(11) is about the constant symbolic readout, not a covariance restriction on the coefficients of \(s\) or on \(B\).

The [literal replay](../scripts/fk/seal_corrected_77_vertex_parity.py) independently checks this assertion without relying on the character count. It applies the actual strict scale three-form table to each degree-29 PBW monomial, inserts the last charge, transports its dual spinor by \(C^{-1}\), and computes \(T^2 D A_3\). The strict projection differs from \(T^2\) only by nonzero scalar factors on the two Clifford bands that can contribute to the vector-spinor; \(T^2\) kills the other bands. The replay finds \(WT(T^2 D A_3)=11\,T^2 D A_3\) in all **1,745,920** coefficient cells, with nonzero image rank **32**. Thus this is a trace-only image, not a vanishing readout.

## Rarita Euler kills the trace curl on every base

Put \(f_a=p_a\chi\); then the potential's curl has entries \(U_{bc}=\Gamma_c f_b-\Gamma_b f_c\). In the literal convention of summing \(b<c\), its Rarita Euler image is
\[
 9(\Gamma_a\Gamma^b f_b-f_a)=9(WT-I)f,
\]
where \(W\) is Clifford wedge and \(T\) Clifford contraction. The identity follows either from the Clifford rules or by expanding all **123,904** cells of the map. On the vector-spinor, \(WT\) has eigenvalues \(0,11\), and \(9(WT-I)\) has eigenvalues \(-9,90\). It is invertible over the coefficient field. Ordinary Euler therefore implies \(f=0\) and \(R_\psi=0\), with no division by momentum and no special-axis evaluation.

## Parity removes the remaining four-form

The metric curvature was already zero over arbitrary \(B\). The unchanged descendant now says \(D_\alpha G_4=0\). On curvature coefficients annihilated by the momentum ideal, a charge acts only by exterior insertion. Thus \(G_4\) is top exterior. The parity-preserving scale row from the spinor source has odd PBW parity, and the strict \(A_3\) readout adds two charges. Its four-form cannot have an exterior-degree-32 band. The fixed frame cannot reach this band either. Hence \(G_4=0\).

This closes the parity-preserving physical-curvature survivor test without interpreting a curvature-flat potential as gauge on a nonflat base. The fixed polynomial frame and independent scale are subject to the same original equations and maps; the proof does not say that different parent constructions have the same obstruction.

## A larger ansatz must reach exterior degree 28 in the frame

The 77-column inventory is not needed for the top-band proof. For the same literal metric and strict matter extraction, the frame contributions to \(h,A_3,\psi\) add at most one, three, and four PBW exterior labels. Thus an **arbitrary frame of exterior degree at most 27**, with arbitrary central coefficient rows, has potential caps \(28,30,31\). Einstein still isolates the pure conformal scale in degrees 29 through 32 and imposes \(\mathfrak m^2s_d=0\) in those degrees. The three top curvature coefficients then have exactly the same structure as above: zero \(\mathsf R_{32}\), and the uncontracted scale symbols \(s_{29},s_{30}\) for \(U_{32},(G_4)_{32}\). Multiplying by any momentum and applying the highest-band argument again localizes all curvature to the first momentum socle, after which the trace and parity proof is unchanged.

Consequently **no increase in momentum order alone** can repair the parity-preserving curvature obstruction while keeping the literal extraction and the frame exterior cap. A nonzero alternative with these same equations must introduce frame exterior degree at least 28 or change the literal extraction or one of the imposed laws. The cutoff is necessary, not a claim of existence at degree 28.

In fact, for an unbounded parity-preserving frame with the same spinor-source parity, \(\mathsf R_{32}=(G_4)_{32}=0\) by parity before solving. The three curled identities reduce the nonzero-curvature question to \(U_{32}\): if it vanishes, the entire curvature vanishes by descending exterior degree. The first possible frame inputs to \(U_{32}\) are degrees 28, 30 and 32 with zero, one and two extra momentum factors, respectively, from PBW contractions or explicit momentum terms in the readout. This identifies a specific high-band test for broader ansätze. It does not conclude what that test returns.

[Literal Clifford and Euler replay receipt](../results/fk_eq40_20261031/physical-fk-corrected-77-vertex-parity-20261120/sealed.json).
