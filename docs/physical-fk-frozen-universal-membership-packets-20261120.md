# The remaining universal lift tests are two finite weighted comparisons

20 November 2026. The fourth-power bound on frozen curvature reachability is sharp **if lifts are built only by base change from free coefficient modules**. The literal frozen source improves the uniform bound to the **third** power. The two quadratic matter packet comparisons, Rarita and Einstein, are the only remaining tests for the exact uniform exponent. These tests keep all curvature rows from the original source comparison.

## Why factoring through free coefficients cannot improve the bound

Let \(\mathcal M_G,\mathcal M_\psi,\mathcal M_h\) be the independent central ordinary curvature modules on \(R=k[p]/(p^2)\). Let \(X\) be the projective null quadric. The associated homogeneous bundles represent the polynomial solution modules because the modules are reflexive and their nonzero null fibres have constant rank. Normalize the null-line dilation to give the null covector weight 1. The three ordinary fibres are a transverse form, a transverse gamma-traceless spinor-vector, and a transverse tracefree symmetric tensor, times the indicated null slots:

| Sector | Null-line weight of the curvature fibre | Initial polynomial degree |
|---|---:|---:|
| Maxwell | \(1\) from \(p\wedge A\) | 2 |
| Rarita | \(1+\tfrac12\) from \(p\wedge\psi\), with \(\psi\) in the plus null spinors | 3 |
| Einstein | \(2\) from the two curl slots | 4 |

The [ordinary null little-group calculation](physical-fk-ordinary-null-little-extensions-20261119.md) gives these transverse representations and the trivial action of null translations on the curvature classes. The plus spinor weight follows from the literal boost projectors: \(\slashed p\) maps the minus space to the plus space, with image equal to kernel. The transverse Spin(9) representations are self-dual. Hence the dual bundle is the original twisted by \(\mathcal O_X(d_s)\), with \(d_s=2,3,4\) for the respective sectors. Graded duality of sections gives
\[
          (\mathcal M_s^*)_j\simeq (\mathcal M_s)_{j+d_s} .
\]
Here the grading is ordinary momentum degree, \(*=\operatorname{Hom}_R(-,R)\), and the minimum degree on the right is the known \(d_s\). In particular no nonzero map \(\mathcal M_s\to R\) has negative homogeneous degree. The same statement holds with \(\mathcal M_s\) replaced by its dual after shifting the outgoing maps accordingly.

Any endomorphism of \(\mathcal M_s\) factoring through a finite free module is a sum of maps through \(R\). After decomposing the entries by momentum degree, each nonzero composition has degree at least \(d_s\): an outgoing element of \(\mathcal M_s\) has minimum degree \(d_s\) and a functional has minimum degree zero. Thus no nonzero scalar of degree below \(d_s\) can act through a free module. The [explicit three free factorizations](physical-fk-frozen-universal-dual-split-20261120.md#three-explicit-factorizations-through-central-free-modules) give the reverse inclusion. The stable annihilators are therefore exactly \(\mathfrak m^2,\mathfrak m^3,\mathfrak m^4\) on the three ordinary modules, and the same on their duals.

To apply this to the universal solution module \(\mathscr B\), its natural restriction to \(\mathcal T^*=\operatorname{Hom}_R(\ker E_R,R)\) is an isomorphism on the punctured cone, by local splitting of the ambient equation matrix there. The [reflexive summand](physical-fk-frozen-universal-dual-split-20261120.md) and \(\mathcal T^*\) are both reflexive, so restriction identifies those summands globally, with kernel exactly the 1,144 vertex Weyl directions. A tensor in the image of \(\mathcal T\otimes_R B\) corresponds to a map \(\mathscr B\to B\) that vanishes on this vertex summand and factors through finite free coefficients on \(\mathcal T^*\). In one direction an elementary tensor factors through a copy of \(R\); conversely each map through \(R\) comes from a polynomial solution by reflexivity of \(\mathcal T\). In particular the universal Einstein solution multiplied by a nonzero cubic is **not** a base change of a sum of polynomial selected solutions. Any better frozen-source upper bound must use a genuinely nonflat solution of the source equations, not just reuse free-base lifts.

The same natural restriction identifies \(\operatorname{Ext}^1_S(C_E,S)\to\operatorname{Ext}^1_S(\mathcal T,S)\), with the degree shift from \(q\). Indeed the normal connecting class of a shell vector \(z\) is \([E\widetilde z/q]\); pulling a dual class \([f]\) back evaluates to \(f(\widetilde z)\bmod q\). One can see the formula by pushing out the equation presentation along \(f\), lifting the connecting class, and multiplying its lift by \(q\). Thus for \(\bar C=C_E/\mathcal T\), \(\operatorname{Ext}^1_S(\bar C,S)\) is exactly the 1,144-dimensional vertex module and \(\operatorname{Ext}^2_S(\bar C,S)=0\), since \(C_E\) has a length-one presentation. This conclusion concerns the central dual of the ambient equation complex, not a splitting of the frozen source extension.

## Stage the actual frozen comparisons

Use the three summands \(B_s=\mathcal M_s^*\) of the universal module, with the relative grading inherited from its inclusion in the curvature dual. Let \(x_s\) be the corresponding universal curvature and pick a null linear form \(a\). In exponent two the Maxwell part already lifts by the free factorization, and in exponent three both matter parts already lift by free factorizations. A positive test of exponent two requires **both** Rarita and Einstein membership; exponent three requires only Einstein membership. The split vertex summand is killed by \(a\) and never needs testing here.

For each remaining pair \((s,j)\) solve \(F_{B_s} y=a^j x_s\). The tautological tensor has relative weight zero in \(P_R\otimes_R B_s\). For a coefficient of ordinary dual momentum degree \(\ell\), its actual relative weight in \(B_s\) is \(2\ell-(32-\epsilon_s)\), where \(\epsilon_s=0,1,2\) is the relative sector offset of Maxwell, Rarita and Einstein. This follows by dualizing the top-volume grading \(2d+32-\epsilon_s\). In the unchanged source, a frame has absolute weight increments \((5,6,5)\) into the three curvature sectors, and a scale has \((4,5,4)\). A source coefficient of PBW degree \(r\) contributes only in the following \(r+2\ell\) bands:

| Test | Matter packet \((H,\Psi)\) | Metric packet \((H,\Psi)\) |
|---|---:|---:|
| Rarita, exponent 2 | \((30,31)\) | \((32,33)\) |
| Einstein, exponent 2 | \((29,30)\) | \((31,32)\) |
| Einstein, exponent 3 | \((31,32)\) | \((33,34)\) |

The matter packet must match both matter curvatures and give zero metric curvature. The metric packet must match the metric curvature and give zero matter curvature. The unwanted outputs have the wrong relative weight and cannot cancel against the other packet. Any other source grade contributes only to unwanted bands and can be discarded, since each source grade is unique for either sector. Each dual coefficient space is the known ordinary Cartan representation of weight \(\lambda_s+\ell\omega_1\), and \(0\le\ell\le17\). No unbounded polynomial search is required. By complete reducibility, it suffices to use covariant maps from the harmonic multiplier representation \(V_{j\omega_1}\), rather than searching arbitrary noncovariant inputs to a single null direction.

## Exact covariant counts and division by the highest null form

The covariant source inventory counts the copy multiplicities of each finite Cartan representation \((\mathcal M_s^*)_\ell\) in the tensor product of the multiplier, the external frame or scale, and the corresponding exterior power of the 32-spinor. It uses Weyl alternants and the two 16-spinor halves, with 90 direct multiplier-and-alternant cross-checks. In particular it avoids the unrestricted spaces of more than \(10^{18}\) entries. The counts are:

| Test sector and exponent | Matter frame | Matter scale | Metric frame | Metric scale |
|---|---:|---:|---:|---:|
| Rarita 2 | 2,635 | 28 | 984 | 6 |
| Rarita 3, known lift | 2,724 | 28 | 984 | 6 |
| Einstein 2 | 920 | 10 | 350 | 3 |
| Einstein 3 | 962 | 10 | 350 | 3 |
| Einstein 4, known lift | 962 | 10 | 350 | 3 |

Multiplication by a highest form \(a\) maps the highest-vector space for exponent \(j\) to that for \(j+1\): a raising operator kills each factor and the weights add. This map is injective because the coefficient modules \(B_s\) are torsion-free over the shell. **In every band with equal dimensions, the multiplication map is surjective.** This is divisibility inside the polynomial module, not an assumption that an arbitrary solution admits division by a null momentum.

The explicit fourth-power theorem ensures an Einstein source lift at exponent four. By covariance and complete reducibility it can be chosen in the highest-vector space just counted. Every Einstein source band at exponent four has the same dimension as at exponent three, so the entire lift is \(a\) times an exponent-three source. Since \(F\) commutes with this multiplication and \(P_R\otimes B_s\) is torsion-free over \(R\), cancellation gives a genuine Einstein lift at exponent three. With the Maxwell and Rarita factorizations this proves that \(\mathfrak m^3\) kills the full frozen reachability defect. The first-jet witness still excludes exponent one. Both quadratic metric packets also lift by the same reasoning, since their dimensions remain unchanged down to exponent two. No new scale maps enter either quadratic-to-cubic comparison.

Thus the only possible difference between exponents two and three is carried by **89 new Rarita and 42 new Einstein frame maps** in the cubic matter packet spaces. A concrete first test is to compute their literal curvature image modulo \(aB_s\), retaining zero-metric rows too. If that residual is injective on the quotient of the cubic source by \(a\) times the quadratic sources, the known cubic lift must already be divisible. If it has a kernel, check the divided curvature of those surviving combinations against the quadratic image. The [orthogonal-pair reduction](physical-fk-frozen-universal-orthogonal-pair-20261120.md) gives literal stabilizer matrices for both inputs using just one pair. Neither actual curvature residual computation has been run.

[Grading inventory](../results/fk_eq40_20261031/physical-fk-frozen-universal-membership-packets-20261120/exact.json), [covariant counts including the known lifts](../results/fk_eq40_20261031/physical-fk-frozen-universal-membership-packets-20261120/covariants-with-free-lift-controls.json), and [bandwise division certificate](../results/fk_eq40_20261031/physical-fk-frozen-universal-membership-packets-20261120/covariant-division.json). The cubic verdict is for selected curvature reachability; it does not construct \(K\).
