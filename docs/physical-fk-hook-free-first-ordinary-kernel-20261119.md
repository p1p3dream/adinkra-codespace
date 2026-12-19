# The first ordinary local gauge kernel needs neither hook

19 November 2026. This result is for the matched dual-typed $H_{320}\oplus\Psi$, with the literal Eq. (25) metric and strict ordinary $A_3,\psi$ readouts. No auxiliary source, $X_2$ hook or $X_5$ hook is imposed.

At the first nonzero homogeneous gauge grade, take $H$ linear in $D$ and $\Psi$ of weight two, with $w(D)=1$ and $w(p)=2$. The [exact typed Riemann calculation](physical-fk-dual-local-gauge-and-susy-boundary-20261119.md) leaves 528 independent rational columns in this grade. The two-hook restriction was known to reduce this space to eleven. That result alone could not exclude additional first-order directions without the hook equations.

The momentum-free exterior-degree-four part of the ordinary $A_3$ already supplies 517 independent constraints on those 528 columns. This follows from [two explicit $517\times517$ minors](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/first-ordinary-G4-leading-kernel.json), with determinants 331512738 modulo 1073741783 and 477495214 modulo 1073741723 after scaling the rational matrix by 15840. The underlying operator rows are indexed by three-form coordinate and exterior mask, with zero explicit momentum. They are assembled from the literal 45,705-term $A_3$ plan and the full typed rational Riemann basis, not from the hooks. This band must vanish if the four-form curvature does: $p\wedge$ is injective on a momentum-independent form when $p$ is formal, since a nonzero coefficient on a three-index set is detected by wedging with any outside coordinate. Lower exterior bands cannot cancel it.

For the reverse bound, the eleven known vector directions have independent metric gradients and are exact null vectors of the ordinary curvature map, including the Rarita block. The [all-row strict $A_3$ seal](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/full-A3-gauge-gpu/gauge-seal.json) verifies all 165 potential components on all eleven vectors; their connection variation is zero, so their Rarita variation is zero as well. The new projection also checks 87,120 exact vector-versus-row products, all zero. The first local kernel of $(\mathsf R,G_4)$, hence of $(\mathsf R,G_4,R_\psi)$, is therefore exactly the eleven vector gauges, without either hook.

## The ordinary vector gauges are not complete at higher orders

The first-grade result cannot prolong into an all-order vector-only theorem without the hooks. Work over the central fraction field $L=\mathbf Q(i)(p_0,\ldots,p_{10})$. The ordered PBW algebra $\mathcal A_L$ has the $2^{32}$ exterior words as an $L$-basis, even though multiplication includes Clifford contractions. On this frozen source with no auxiliary connection, the strict gravitino is a fixed projection of $\nabla A_3$. A shift with $h=A_3=0$ therefore has all three ordinary curvatures zero. The map to the two potentials has only $66+165=231$ coordinate rows over $\mathcal A_L$ against 321 source coordinate rows. Rank-nullity over $L$ gives
$$
\dim_L\ker(h,A_3)\ \geq\ (321-66-165)2^{32}=386{,}547{,}056{,}640.
$$
No nonzero ordinary vector gauge lies in this kernel: its metric variation is $p_a\xi_b+p_b\xi_a$, and the diagonal entries already force $\xi_a=0$ for each $a$ when the metric itself is zero. Consequently the same number is a lower bound for the dimension of the ordinary curvature kernel modulo the vector gauge image over $L$. Clearing each witness's central denominators gives genuine polynomial shifts; a polynomial shift outside the vector image over $L$ is also outside that image over the polynomial ring.

A version avoiding all high exterior words already works with $\Psi=0$ and only even $H$ exterior degrees up through 16. Left multiplication by a word of length at most three changes exterior degree by at most three and reverses parity for the frame part of $A_3$. The metric has only one such left derivative. Thus 439,770,246,080 allowed source coefficients map to at most 108,204,659,904 metric and 327,828,293,760 three-form coefficients, leaving **at least 3,737,292,416** potential-invisible directions over $L$ in this band alone. This uses all 66 metric coordinates, so no assumption about a trace reduction is needed. The [exact dimension count](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/hook-free-potential-invisible-dimension-bounds.json) is independent of a numerical rank computation.

These high-order directions are invisible to the potentials themselves. They are source redundancies, not new physical gauge arrows or propagating polarizations. In particular they cannot repair either missing undressed ordinary matter gauge arrow. The conclusion explains why the first-grade kernel can be exactly vector-only while dropping the two hooks changes the all-order quotient.

## Replay

The optimized Rust test projects 7,920 literal coefficients and independently verifies 384 entries against the ordered PBW emitter, including positive controls on both an $H$ and a scale register. The latter test found and fixed a word-packing bug: when the appended source register contains two $D$'s, the emitter now shifts by both packed labels before concatenation. A separate vector-gauge regression test passes with the fix.

    root=results/fk_eq40_20261031
    ADYNKRA_FK_STRICT_A3_FORMAL_PLAN="$root/physical-fk-pure-primitive-source-20261119/strict-A3-formal-plan.bin" \
    ADYNKRA_FK_FIRST_ORDINARY_GAUGE_RECEIPT="/tmp/first-ordinary-G4-leading-kernel.json" \
    cargo test --release --bin adinkra-codespace typed_first_riemann_kernel_restricted_by_literal_ordinary_fourform -- --nocapture

Receipt SHA-256: a08f20b42905345bab3d955fe2357a615997c53e76a987e0815349cb5c7cf406819.
