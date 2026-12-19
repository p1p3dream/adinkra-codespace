# The full corrected 77 test has no curvature on uniform origin jets

20 November 2026. With arbitrary independent scale and arbitrary central coefficients on the fixed 77 frame columns, the ordinary Euler equations, unchanged matter descendant and first uncurled metric law force **all ordinary curvature to vanish on every \(S/\mathfrak m^N\)**. This holds for mixed frame and scale, with no restriction on PBW parity or degree mixing of the scale. The proof does not use the reverse uncurled equation or assume source gauge descent. It concerns uniform momentum ideals, not the nonuniform cubic quotients with known origin survivors.

## The Euler equations leave only a possible top-band four-form

Let \(S=k[p_0,\ldots,p_{10}]\) and \(\mathfrak m=(p)\). In a uniform jet \(S/\mathfrak m^N\), all homogeneous momentum bands of degree less than \(N\) agree with the full polynomial ring. The Riemann and Einstein rows have momentum order two. The four-form curl has order one and Maxwell order two. The Rarita curl and its Euler equation both have order one. These are central orders on the ordinary target coefficients; the PBW words can be treated separately.

The [independent ordinary component target](physical-fk-ordinary-component-curvature-quotient-20261119.md) has zero nonnull Euler cohomology. On the full polynomial ring this says that a homogeneous potential with zero Euler row has zero curvature by nonnull polynomial uniqueness, and hence is an actual polynomial gradient by target exactness. Therefore on the uniform jet:

- The metric bands of momentum degree at most \(N-3\) are actual metric gradients. Higher bands have no Riemann curvature simply by truncation.
- Gravitino bands of degree at most \(N-2\) are actual spinor gradients. Higher bands have no Rarita curl by truncation.
- Three-form bands of degree at most \(N-3\) are actual exterior gradients, and those at degree \(N-1\) have no curl. The only possible \(G_4\) comes from the three-form of momentum degree \(N-2\) and lands in degree \(N-1\).

Thus \(\mathsf R=R_\psi=0\) before using the uncurled law. For \(N=1\) every curvature is already zero. For \(N\ge2\), the unchanged descendant gives \(D_\alpha G_4=0\). In momentum degree \(N-1\), the charges act by exterior insertion only, as contractions raise momentum. Hence the only possible four-form is at exterior degree 32.

## The uncurled metric law forces the critical metric band to top exterior modulo gauge

Use the actual gradient condition
\[
      D_\alpha h+\kappa B_\alpha(\psi)\ \in\ \operatorname{im}(p\odot-).
\]
Take its band of momentum degree \(N-2\). In that band \(\psi_{N-2}\) is a literal spinor gradient by the argument above; its \(B_\alpha\) term is a literal metric gradient. The metric contributions from lower momentum bands are also gradients: their metrics are actual gradients and \(D_\alpha\) commutes with central \(p\). It follows that the exterior insertion \(D_\alpha\wedge h_{N-2}\) is itself an actual metric gradient for every \(\alpha\). The homogeneous identity is polynomial at this band, not just an equation obtained by curling a truncated metric.

Now take the quotient of this momentum band by its literal metric-gradient subspace. Exterior insertion acts only on the Weyl word, so the common annihilator in this quotient is exterior degree 32. In particular the exterior-degree-30 coefficient of \(h_{N-2}\) is an actual polynomial metric gradient.

## A top four-form cannot come from the fixed frame or the independent scale

Every fixed frame map starts from an exterior-degree-12 symbol, and normal ordering never increases its exterior count. Its metric adds at most one charge; its strict three-form adds at most three. Thus no fixed frame contribution gives metric exterior degree 30 or four-form exterior degree 32, even with arbitrary central coefficients.

The remaining metric response at exterior degree 30 is pure conformal, a nonzero fixed multiple of \(\eta s_{N-2,30}\). A pure conformal polynomial metric cannot be a metric gradient unless its coefficient is zero: evaluating a nonisotropic transverse diagonal at generic momentum proves this without needing a polynomial inverse. The preceding uncurled metric test therefore forces \(s_{N-2,30}=0\).

There are only two possible ways for the quadratic scalar potential to give exterior-degree-32 four-form curvature: a degree-30 scale with no contraction or a degree-32 scale with one contraction. The curl adds one momentum and that contraction would add one more. To reach momentum degree \(N-1\), the uncontracted route requires exactly the excluded \(s_{N-2,30}\). The contracted route requires scale momentum degree \(N-3\). Its PBW-degree-32 metric has no frame contribution and is a pure conformal polynomial gradient by the interior-band Euler test, so it too vanishes. Both routes are therefore absent.

Hence the whole fixed mixed frame-and-scale operator has \((\mathsf R,G_4,R_\psi)=(0,0,0)\) on every uniform origin jet. This is a curvature result. It does not equate the top curvature-invisible potential classes with the actual gauge image. The distinction explains why the argument does not extend to [nonuniform cubic origin quotients](physical-fk-corrected-77-origin-scale-boundaries-20261120.md).

The [grade replay](../scripts/fk/seal_corrected_77_uniform_origin.py) checks the 45,705-row strict potential plan, the actual frame weight increments, the independent Euler quotient and the polynomial gravitino-to-metric gauge identity. It also checks both possible top-exterior routes and the momentum boundaries. [Receipt](../results/fk_eq40_20261031/physical-fk-corrected-77-uniform-origin-20261120/sealed.json). The frozen independent \(K\) remains absent.
