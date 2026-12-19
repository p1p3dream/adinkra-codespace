# The full orthogonal-pair curvature residual vanishes exactly

20 November 2026. The first residual of the remaining quadratic frozen-source test is **zero on all 131 quotient directions**: 89 Rarita and 42 Einstein. This is a characteristic-zero result for the literal ordinary curvature map, not just a finite-field rank observation. More precisely, the matter curls of the degree-two and degree-three matter packets are divisible by all two or three powers of \(a=p\cdot u\), respectively. The zero residual does not prove the quadratic lift. The remaining test is the divided curvature, not another value on the orthogonal divisor.

## Boost-weight obstruction to a nonzero residual

Use the polynomial realization \(B_s=\mathcal M_s(d_s)\) of the ordinary dual coefficient module, with \(d_s=3\) for Rarita and \(4\) for Einstein. At the ordered orthogonal pair, a boost may scale \(p\) while fixing \(u\). On the ordinary curvature fibre the common \(p\)-line has **doubled** boost weight \(d_s\). Therefore a polynomial coefficient of degree \(\ell\) in \(B_s\) has required boost weight \(2\ell+d_s\) in the remaining tensor factors after evaluating at the pair and stripping that common line. In degree \(r'\) the PBW exterior factor has maximum doubled boost weight \(\min(r',32-r')\), using the 16 plus and 16 minus spins. In the pinned Clifford fixture the half bracket at this pair occupies 16 entries, all with combined charge weight **minus two**. This fixes the orientation of the boost and of the momentum added by a contraction.

Let \(j=2\) or \(3\) be the multiplier degree. The literal matter packet has source degrees \((r+2\ell)=(32-\epsilon_s)+2j-5\) for a frame and \((32-\epsilon_s)+2j-4\) for a scale, where \(\epsilon_s=1,2\) for the Rarita and Einstein dual sectors. In both sectors \(d_s+(32-\epsilon_s)=34\). If a curvature row has output PBW degree \(r'\) and absolute derivative increment \(w\), its explicit central coefficient degree increases by \((r+w-r')/2\). This includes the PBW bracket terms: each bracket uses two charge weights and contributes one momentum power. The [literal source grading](physical-fk-frozen-null-generator-line-lifts-20261119.md#the-two-homogeneous-source-packets) gives frame increments \((5,6,5)\) and scale increments \((4,5,4)\) for the four-form, Rarita curl and Riemann curvature. Thus the required weight and the largest allowed value are:

| Output | Required doubled boost | Allowed doubled boost at most |
|---|---:|---:|
| Four-form | \(34+2j-r'\) | \(34-r'\) |
| Rarita curl | \(35+2j-r'\) | \(35-r'\) |
| Riemann | \(34+2j-r'\) | \(36-r'\) |

For the caps use one plus vector in an exterior power, one additional plus spinor in the Rarita curl, and at most one plus vector in each antisymmetric Riemann pair. These capacities apply to the full literal curvature tensor, not to a projected hook. Each output has too much required weight on the orthogonal pair and is therefore zero. By the [orthogonal-pair extension theorem](physical-fk-frozen-universal-orthogonal-pair-20261120.md), this implies divisibility by \(a\) in the actual central coefficient module, not only smooth-chart vanishing. Dividing by \(a\) lowers the required boost by two. Repeat until the bound becomes attainable. Thus in the polynomial coefficient modules
\[
  F_G(y),F_\psi(y)\in a^j (P\otimes B_s[u]),\qquad
  F_h(y)\in a^{j-1}(P\otimes B_s[u]).
\]
Each inclusion is on the product of the two null cones; the bisector is not localized. If a divided coefficient degree would become negative, the entire component is zero. The replay checks **9,130** band and division inequalities against the literal source grades, ranks and bracket data. Since \(j\ge2\), the entire undivided residual on the divisor is zero.

## What must now be compared

The first possible divided matter values \(a^{-j}(F_G,F_\psi)\) have multiplier degree zero. The divided metric \(a^{-(j-1)}F_h\) has multiplier degree one and must be zero for a matter packet. In particular the quadratic test still requires the **actual frozen image** to contain the prescribed normalized matter target with no cross-curvature. The quotient dimension 89 or 42 alone cannot decide that. One local compilation route is the null line \(u(t)=u_*+t n\) at fixed \(p_*,u_*\), where \(p_*\cdot n=1\) and \(n\) is null and orthogonal to \(u_*\). Here \(a=t\). The needed data are the \(t^j\) matter and \(t^{j-1}\) metric coefficients of the same polynomial covariant, not a fresh arbitrary choice of source at each momentum. No such normal coefficient solve is claimed yet.

## Independent literal controls

All 42 Einstein and 89 Rarita stabilizer vectors were reconstructed over \(\mathbf Q\) using three fields, then substituted in every original integer root row. The literal metric double curl on those bases vanishes exactly, with a checked integer packing bound and 21,120 independent direct readout checks per sector. Two selected higher Einstein bands also reproduce zero on the chosen ordinary four-form rows at both finite primes. The full vanishing follows from the boost proof, not extrapolation from the selective four-form rows.

[Replay and literal checks](../results/fk_eq40_20261031/physical-fk-frozen-universal-orthogonal-pair-20261120/full-boost-divisibility.json). The exact reachability exponent remains between two and three, and the independent off-shell gauge arrow \(K\) remains missing.

The [complementary-pair compiler](physical-fk-frozen-opposite-pair-divided-compiler-20261120.md) replaces the direct normal-jet search by a nilpotent regularity gate and a literal curvature comparison at \(a=1\). It already settles the top cross-metric ranks in both quadratic packets.
