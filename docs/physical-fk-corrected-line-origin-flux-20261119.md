# The corrected 77-column line at the origin and on the full mass shell

19 November 2026. Scope: the sole corrected scalar-preserving descent line with its canonical polynomial conformal compensation. The result separates the exact mass-shell scheme from the unsaturated curvature equations on origin-supported coefficients.

## A literal four-form coefficient

Let
\[
A_*=8A_1-4A_2-A_{15}+A_{16}+A_{17}-A_{18}
\]
with the already matched B5 source conventions, and add the unique scale that removes its conformal metric coefficient. The [full ordinary Weyl calculation](physical-fk-x5-survivor-ordinary-euler-exclusion-20261119.md) proved zero Weyl on the entire polynomial line, before taking gauge variations. With this scale, the ordinary metric is a pure gradient over the full polynomial ring, so its whole Riemann tensor vanishes.

The previous nonnull four-form test asked whether the operator factored through the source scalar, not whether the literal operator vanished. The new CUDA replay does **not** subtract any scalar multiplier or use a sketch. It checks every raw output slot of the actual compensated highest ordinary four-form row on the B5 chart \(n=(1,1,0,\ldots,0)\), \(n^2=1\). It uses the six authenticated source files and the 2,636-route scale-completed cut. It gives the same counts at all three primes:

| Momentum degree | Weyl exterior degree | Nonzero coefficients |
|---:|---:|---:|
| 3 | 15 | 108,108 |
| 4 | 13 | 153,868 |
| 5 | 11 | 86,372 |
| 6 | 9 | 20,020 |

In the first band, source spinor zero and exterior mask 8355331 have residue \((199296,0)\) at all three primes, in the published plan normalization. A single leading route sign change raises the leading count to 133,452. The same executable source in default scalar-division mode still returns zero on the unchanged input. The [literal replay and exact-source seal](../results/fk_eq40_20261031/physical-fk-corrected-line-origin-flux-20261119/sealed.json) binds the original source digests, actual Clifford table, readout, mutation and per-prime witnesses. The nonzero residue at an admissible prime proves a nonzero characteristic-zero coefficient; no rational reconstruction of its scale is needed.

## An unsaturated origin witness from the actual candidate

Work first over \(T=\mathbb Q(i)[t]/(t^4)\) with \(p=tn\), or over \(S/\mathfrak m^4\) before restricting to this line. Write \(D_I\) for the Weyl exterior word indexed by mask 8355331. In the charge-normalized source, take only spinor coordinate zero nonzero, equal to \(D_{I^c}\) (mask 0xff8081fc, degree 17). This source is scalar-visible: its scalar has leading exterior degree 18. It is not one of the invisible scalar specialization defects.

The leading coefficient above multiplies its complementary word to give a nonzero multiple of \(t^3D_0\cdots D_{31}\) in the ordinary four-form. All other degree-15 words overlap the complement unless their mask is \(I\); every contraction acquires another momentum and vanishes modulo \(t^4\). The residue of the nonzero output remains 199296 in the pinned row. Restriction to this line detects a nonzero output, so the same source is also nonzero over the full fourth-order multivariate jet.

Give \(D\) weight one and \(p\) weight two. The completed frame and scale yield ordinary \(G_4\) of total weight 21, the literal gravitino potential of weight 20, and \(R_\psi\) of weight 22 before applying this source word. On the degree-17 input, exterior degree is at most 32. Thus the gravitino potential has momentum order at least three and its curl order at least four. Consequently, in the jet,
\[
\mathsf R(h)=R_\psi=0,\qquad
G_4\ne0,\qquad p_aG_4=D_\alpha G_4=0.
\]
The last derivative statement uses both the top exterior degree and the top surviving momentum order. It does not replace a nonzero-null chart with a limit of its gauge choice.

This actual candidate therefore satisfies all three ordinary Euler equations, the unchanged **curvature** descendant, and the gauge-invariant metric derivative selector on this unsaturated jet. The metric selector's term involving the potential \(\psi\) has two extra momenta. In the pure-gradient metric gauge, the **curled** reverse gravitino equation also vanishes: its flux term has an additional momentum multiplying \(G_4\). The nonzero literal curl cannot be removed by the ordinary component gauge arrows, since their compositions with the curvature map vanish identically over every base. The [joint uncurled audit](physical-fk-corrected-line-uncurled-origin-20261119.md) proves that the witness fails when both potential relations are imposed in the actual gauge quotient.

## No survivor after exact mass-shell base change

The earlier [literal null four-form replay](physical-fk-x5-survivor-ordinary-euler-exclusion-20261119.md#direct-strict-four-form-test-on-the-null-cone) proved vanishing of the frame four-form on the entire smooth null cone. The unique conformal compensation is also zero there; its pinned null coefficient is verified exactly. Thus the completed literal \(G_4\), coefficient by coefficient in PBW order, is divisible by \(q=p^2\). This follows from the irreducibility of the null quadric and the dense smooth-null vanishing, not from testing nilpotent fibres separately.

For any base obtained from \(S/(q)\), even a nonreduced origin thickening, the completed line therefore has \(G_4=0\). Imposing the unchanged curvature descendant now gives \(W^2R_\psi=0\), without requiring an invertible derivative. The constant \(W^2\) on spinor two-forms has a verified left inverse. Indeed, decompose a spinor two-form into \(U_2+WU_1+W^2u_0\), where \(U_2,U_1\) are Clifford-trace-free. Then \(T^2W^2\) acts by \(84,336,864\) on those three summands. The independent integer and rational replay checks the decomposition and inverse on all 1,760 columns. The left inverse remains valid after every momentum base change. Therefore \(R_\psi=0\) on the exact mass shell if the descendant is imposed. With the metric already pure gauge, the canonically compensated line has no nonzero curvature survivor on the **whole** mass-shell scheme, including its origin-supported coefficient modules.

The displayed origin witness does not contradict this result: its input over \(\mathbb Q(i)[t]/(t^4)\) is not killed by \(q=t^2\), even though its emitted curvature is. Neither statement supplies a nonzero frozen off-shell physical \(F\) or the missing independent matter gauge part of \(K\).

## Independent target Euler filtration

The same distinction can be calculated for independent ordinary potentials, without the 77-column source. Let \(Z_i=P_i/\operatorname{im}K_i\) be the graded quotient over \(S\), with potentials in momentum degree zero. Over \(S\) the usual Einstein, Maxwell and Rarita maps are injective on the quotient \(Z_i\), by their exact generic nonnull ranks. Their momentum orders are \(2,2,1\), while the corresponding curvature orders are \(2,1,1\).

After replacing \(S\) by \(S/\mathfrak m^n\), the Euler kernel modulo the specialized gauge map consists precisely of the top two grades of \(Z_h,Z_A\) and the top grade of \(Z_\psi\). Degrees below these ranges still map injectively into untruncated target degrees; the top outputs vanish only because their degrees have been cut off. The only nonzero ordinary curvature image consists of the four-form in grade \(n-1\), from \((Z_A)_{n-2}\). This first calculation is for the three ordinary Euler rows. For the regular PBW coefficient module one can also impose the unchanged curvature descendant exactly. The Euler curvature image already has zero \(R_\psi\), so the descendant reduces to \(D_\alpha G_4=0\). In the last momentum grade these derivatives act by exterior insertion; their common kernel is precisely the top exterior word. One proof uses \(\sum_i\iota_i(e_i\wedge x)=(32-k)x\) on exterior degree \(k\). Every allowed four-form is attainable there by multiplying its degree-\(n-2\) potential by the top exterior word and taking \(h=\psi=0\). The metric selector and the curled reverse equation also hold on these representatives. Hence for the regular PBW jet the curvature-level coupled system has the same one copy of \((Z_A)_{n-2}\), now confined to the exterior socle, instead of independent copies on all exterior words. This does not determine the uncurled potential-level system.

Write \(s_d=\binom{d+10}{10}\) for \(d\geq0\), and zero otherwise. The relevant dimensions are
\[
\begin{split}
\dim (Z_h)_d&=66s_d-11s_{d-1},\\
\dim (Z_A)_d&=165s_d-55s_{d-1}+11s_{d-2}-s_{d-3},\\
\dim (Z_\psi)_d&=352s_d-32s_{d-1}.
\end{split}
\]
For \(n=4\) the ordinary Euler quotient dimensions are \(22385,53976,98560\); its actual curvature image has dimensions \(0,10296,0\). This is a specialization calculation and does not replace the smooth-null counts \(44,84,128\).


For a general central quotient \(T\), the diagnostic for a base-change defect of the independent ordinary curvature sequence is \(\ker F_T/\operatorname{im}K_T=\operatorname{Tor}_1^S(\operatorname{coker}F_S,T)\), from the exact inclusion of the polynomial curvature image into a free output module. The same argument applies to the ordinary Euler map, which is injective on the polynomial potential quotient. These are target Tor groups, not the separate scalar-source defect \(I/\mathfrak m I\).
