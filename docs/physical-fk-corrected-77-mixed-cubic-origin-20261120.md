# The mixed 77-column operator on full-catalecticant cubic origin bases

20 November 2026. On every graded cubic origin quotient with Hilbert function \((1,11,11,1)\) and perfect multiplication pairing \(B_1\otimes B_2\to B_3\), the full fixed 77 frame family with arbitrary independent scale has **zero ordinary curvature in the parity-preserving category**. This uses ordinary Euler, the unchanged matter descendant, and **both** actual uncurled metric and gravitino laws. If both parities are allowed, the full mixed family has exactly **3,840** four-form operator directions on the exceptional cubic conformal profile, and none on the other cubics. Allowing all 77 frame directions does not enlarge the pure-scale curvature image. The claim is about operators on every regular PBW input, not fields selected by restricting those inputs.

## Momentum degree two

The original 77 frame columns have momentum order two and exterior order at most twelve. Their metric, strict three-form and strict gravitino add at most one, three and four exterior labels. None of these frame potentials has momentum order below two. This does not apply to columns divided by a central quadratic and then admitted as new generators.

Modulo \(\mathfrak m^4\), the frame Einstein tensor is zero by momentum order. The conformal Einstein tensor for the independent scale \(s\) is a nonzero multiple of \((gq-p\otimes p)s\). Its trace gives \(qs=0\), then all \(p_a p_b s=0\). The products \(p_a p_b\) span \(B_2\); they separate the degree-one part of \(s\) by the perfect cubic pairing, and annihilate no nonzero degree-zero coefficient. Thus \(s\) also starts in momentum degree two, and all three potentials start there. The Riemann tensor is zero; the two matter curls can only be in the cubic socle.

Use the reverse **uncurled** law
\[
 D_\alpha\psi-\Omega_\alpha(p h)-\mathcal Q_\alpha(G_4)
 \ \in\ \operatorname{im}(p\,\epsilon).
\]
Here the spin connection is first order in the metric, and \(\mathcal Q_\alpha\) is constant in momenta. Neither term is present in momentum degree two. The degree-two part of \(D_\alpha\psi\) is just exterior insertion on \(\psi_2\); PBW contractions instead raise the momentum degree. Quotient the degree-two vector-spinor coefficients by the **actual** degree-two image of \(p\,\epsilon\). Exterior insertion acts only on the PBW factor and preserves this quotient. Its common kernel is exterior degree 32, by \(\sum_\alpha\iota_\alpha(D_\alpha\wedge -)=(32-d)I\) in degree \(d\). Therefore every \(\psi_{2,d}\) for \(d<32\) is an actual gradient, and its curl vanishes even when the gauge complex on \(B\) is not exact.

## The only high exterior symbols cannot carry Rarita curvature

In exterior degree 30 or 31, the degree-two component of the first uncurled metric law is a conformal metric derivative plus the algebraic metric response to \(\psi_{2,30}\) or \(\psi_{2,31}\), respectively. These gravitino terms are actual gradients by the reverse-law argument. Their metric responses are also actual gradients: \(\Gamma_{(a}p_{b)}\epsilon=p_{(a}\Gamma_{b)}\epsilon\) up to the fixed charge pairing. No frame metric derivative reaches these exterior degrees, as the frame metric has exterior degree at most 13.

Let \(L\subset B_2\) be the space of scalar profiles whose conformal metric is an actual degree-two metric gradient. Applying the same common-kernel identity after projecting to \(B_2/L\) gives
\[
 s_{2,29},\ s_{2,30}\ \in\ L\otimes\text{their PBW coefficient spaces}.
\]
The [cubic conformal profile classification](physical-fk-frozen-cubic-conformal-profile-20261120.md) proves that \(L=0\) except on the explicit exceptional family. There a generator \(s_*\) of \(L\) has \(p_a s_*=\ell_a u\), where \(u\) spans \(B_3\) and the effective covector \(\ell\) is nonnull.

The only as-yet-untested Rarita curl is from \(\psi_{2,32}\). The frame's strict gravitino has exterior degree at most 16. The scale's strict gravitino at momentum degree two adds exactly three exterior labels, so the only possible input for \(\psi_{2,32}\) is \(s_{2,29}\). With no conformal profile it is zero. On the exceptional family, the curl from this input has the form \(u\,\ell\wedge r\). Ordinary Rarita Euler is a constant Clifford contraction of the curl, so it is the independent Euler test at the effective direction \(\ell\), coefficient by coefficient, not a specialization of central momentum. At nonnull \(\ell\) its kernel on closed curls is zero. This proves \(R_\psi=0\) in all cases.

## Four-form and the sharp bound

The unchanged descendant now gives \(D_\alpha G_4=0\). On cubic socle coefficients only exterior insertion survives, so \(G_4\) must be exterior degree 32. The fixed frame contributes at most degree 15, and the scale's strict three-form adds two labels in momentum degree two. The only possible source is \(s_{2,30}\), already confined to the same exceptional conformal line. The attainable target is therefore at most \(u(\ell\wedge\Lambda^3 V^*)\) for each of the 32 source spinor coordinates, or \(120\cdot32=3,840\) coefficient directions. The [pure-scale operator witnesses](physical-fk-corrected-77-origin-scale-boundaries-20261120.md) already attain this entire image, obeying both uncurled laws and the scalar-preserving source gauge identity, so the bound is sharp when both parities are admitted. A parity-preserving scale row is odd in PBW degree, and its four-form stays odd. It cannot hit degree 32.

The [grade and dependency replay](../scripts/fk/seal_corrected_77_mixed_cubic_origin.py) binds the literal degree shifts, normal-form profile, reverse flux and connection input, actual metric response to a gravitino gradient, nonnull Euler test and sharp lower-bound witness. This result neither covers higher-degree nonuniform origin quotients nor supplies the missing frozen independent \(K\).

[Exact grade and dependency receipt](../results/fk_eq40_20261031/physical-fk-corrected-77-mixed-cubic-origin-20261120/sealed.json).

The [filtered cubic-jet continuation](physical-fk-corrected-77-filtered-cubic-jets-20261120.md) proves the full classification for arbitrary local ring quotients killed by the fourth momentum power, including nonhomogeneous relations.
