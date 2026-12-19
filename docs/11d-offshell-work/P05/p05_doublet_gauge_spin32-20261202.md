# Actual signed +1 gauges and a transported spin-3/2 witness

2 December 2026. The [next-weight gate](six-next-weight-20261202.md) predicts \(32|32\) physical waves on signed stabilizer weight \(+1\). The literal Euler and gauge arrays give \(10+22|32\) at both tested tilted null covectors. A three-charge chain from the original transported metric hyper seed gives a gauge-invariant, gamma-traceless external spin-\(3/2\) curvature with an exact nonzero formula on the entire real tilt curve away from zero tilt.

## Literal gauge complex

Write \(P\) for momentum on axes \(0,1,2,3,4,7\), with \(q=p_7\). Let \(W_+=\operatorname{span}(z_1,\bar z_3)\), with \(z_1=e_5+i e_6,\ \bar z_3=e_9-i e_{10}\); the neutral vector axes are \(0,1,2,3,4,7,8\). Symmetric and exterior products give 14 metric and 44 three-form coordinates on signed \(+1\). The signed vector-spinors have 88 coordinates: seven neutral vector slots times eight spinors of weight \(+1\), and two positively weighted vector slots times sixteen neutral spinors.

The gauge arrows, in the literal component order, are
\[
 \xi\longmapsto P\otimes\xi+\xi\otimes P,\qquad
 \Lambda\longmapsto P\wedge\Lambda,\qquad
 \epsilon\longmapsto P\otimes\epsilon.
\]
Their signed parameter dimensions are \(2,14,8\). The form reducibility is \(u\mapsto P\wedge u\) from the two-dimensional signed one-form space; the next map from scalars is absent at this weight. For every nonzero neutral \(P\), contraction by a neutral vector with value 1 on \(P\) gives the usual contracting homotopy for exterior multiplication by \(P\). Thus there are exactly two form parameter redundancies, with no further signed reducibility. The gauge ranks are \(2,12,8\).

The checker binds these arrows directly to \(\texttt{EQSUSYP1}\): the gauge residual vanishes coefficientwise on all 56 cubic bosonic and 21 quadratic fermionic monomials. At \(P=e^0\) the literal ranks \(12,32,80\) saturate the complementary kernel dimensions. The signed form reducibility also joins the stored \(\texttt{GHSTHOM1}\) vector-stage relation on 216 charge-pair and momentum-axis combinations. Reversing the exterior sign breaks 28 of those joins. At each tilted null point the literal metric, form and spinor Euler ranks are \(2,10,48\), giving respectively \(10,22,32\) physical modes after actual gauge. The charge arrows from \(\texttt{QGAUGEP1}\) respect the actual gauge images at both points. The time section used below is formed using those images, not by deleting independent field rows indiscriminately.

## A fixed chain from an original hyper seed

Use \(P(t)=(1+t^2,1-t^2,0,0,0,0,0,2t,0,0,0)\). Rotate the original \(z_2=e_7+i e_8\) to \(z'_2=(-p_7e_1+p_1e_7)/p_0+i e_8\). The seed is the original weight-\(+1\) metric polarization
\[
 H_{12}=z_1\otimes z'_2+z'_2\otimes z_1 .
\]
Use the unrescaled archived charge labels, with boson-to-fermion arrays divided by their stored factor six. The chain is
\[
 H_{12}\ \xrightarrow{Q_0}\ \psi^{(1)}\
 \xrightarrow{Q_4}\ (h,C)^{(2)}\
 \xrightarrow{Q_5}\ \psi^{(3)}.
\]
The middle state has both metric and three-form components. At the first point, for instance, \(h_{35}=-8\) and \(C_{235}=8\). At both points the last charge sends the endpoint back to the middle state with the literal charge-square factor.

For \(i=2,3,4\), let \(R_i=P_0\psi_i-P_i\psi_0\) and \(G=(\Gamma_2,\Gamma_3,\Gamma_4)^\mathsf T\), written as three stacked spin matrices. Detect the spin-\(3/2\) component with \(3\Pi R=(3I-GG^\mathsf T)R\). The curl annihilates every actual spinor gauge input. The projector kills every pure external gamma trace and satisfies \(G^\mathsf T(3\Pi R)=0\). All 32 single-charge images of the four original signed seeds give zero in this detector at the primary point. The displayed third-order chain is nonzero. Its time-gauge endpoint satisfies the literal Rarita-Schwinger equation, full gamma trace and null slash checks. The rank of this screen projection on the signed wave space is eight at both points.

The detector is fixed to external axis 2, spin row 0 in the archived Majorana basis, before reading the holdout:

| Case | \((p_0,p_1,p_7)\) | Detector row of \(3\Pi R\) | \(Q_5^2\) on the parent wave |
|---|---|---:|---:|
| Primary | \((5,3,4)\) | \(160\) | \(8\) |
| Opposite-tilt holdout | \((13,5,-12)\) | \(-4992\) | \(32\) |

There is also a direct rational replay on \(P(t)\), without the time-section projector or any fit to the holdout. Every raw prefix obeys the corresponding literal Euler equation along that curve. The locked row is exactly \(4p_0p_7(p_0-p_1)=16t^3(1+t^2)\) in the indicated homogeneous convention. It is nonzero for every real \(t\ne0\).

## What the five-dimensional construction must carry

A five-dimensional realization of this signed sector needs **gravitino gauge content**, not more copies of the scalar hyper and vector matter multiplets. The external \(\psi_\mu\) must carry a physical gamma-traceless vector-spinor curvature, with \(\delta\psi_\mu=\partial_\mu\epsilon\) and a transverse Stückelberg component \(\delta\psi_7=q\epsilon\). This is the linearized Rarita-Schwinger gauge mechanism, not a spinor matter field assigned a vector label. See [Hack and Schenkel, §3.2](https://arxiv.org/abs/1205.3484) for the general linearized gauge system; the ranks, phases and nonzero witness here come from the component arrays.

The old-field realization also has metric vectors \(h_{\mu A}\) and scalars \(h_{7 A},h_{8 A}\), with the vector gauge and its \(q\)-shift on \(h_{7 A}\). Here \(A\) labels the two positively weighted internal directions. The three-form gives external two-forms \(C_{\mu\nu A}\), vectors \(C_{\mu r A}\) with \(r=7,8\), and internal scalars. Their gauge is the reducible form law above. The middle state of the explicit charge chain already involves linked metric vector and two-form entries. There is no external \(h_{\mu\nu}\) at signed \(+1\), so this test demands a gravitino/vector/tensor gauge sector, not an external graviton at this weight. It does not specify an auxiliary inventory, identify a unique off-shell multiplet, or supply a 5D prepotential.

[Receipt](p05_doublet_gauge_spin32-20261202.json): 131190516197d35f0693614886b4757e0af18244b8ae98902cd2d375dfeada1a. Two runs were byte-identical. The sparse table records all four chain states in temporal gauge at both points. Replay:

    PYTHONDONTWRITEBYTECODE=1 python3 scripts/offshell11/p05_doublet_gauge_spin32.py

**Review scope:** Independent read-only inspection found no counterexample conditional on the pinned arrays. The temporal section requires p0 nonzero. The stated detector is polynomial on the specified real tilt curve; the normalized transported seed itself contains 1/p0. No global polynomial seed on the full complex null cone, nor global absence of all one-charge witnesses, is claimed here.
