# Exact closure of the generic raw N=8 completed direction

1 December 2026. This continues the [expanded pencil](scalar-superfield-pure-spinor-raw-n8-expanded-pencil-20261201.md) in the same fixed null chart. It certifies a nonzero **closed field**, not a nonzero cohomology class.

At the input ratio \(1:1\), take the \(m=3\) direction
\[
G=1680X_2+51X_3+676Z_9+1260Z_{10}
\]
with the \(m=4\) coefficients \((-103219200,-107520)\) on \((M_{672},M_{128})\). The previously archived nonzero coordinate is \(-46448640\). The new result is \(d_3G_{\rm completed}=0\) in the actual quartic pure-spinor coefficient ring, not merely on the earlier test points. At finite \(t=a/b\) with \(b=1\), the completed field is \((13t-4)/9\) times the one tested here, so the whole generic line is closed.

## Separating set

1. Use the complex transverse \(\operatorname{Spin}(9)\) and independent scalar multiplication of the two spinor halves. Each pure-spinor quadric lies in one of bidegrees \((2,0),(1,1),(0,2)\), so the action preserves the cone. At the fixed canonical point \(\lambda_*=e_0+e_7+e_{24}+e_{31}\), with indices \(0,\ldots,15\) radical, direct contraction gives zero in all eleven quadrics. The rational differential of the action, constructed from 36 Chevalley Lie generators and two scalings, has rank 23, with 15 exact infinitesimal stabilizers. Its orbit is dense: the cone is irreducible of dimension 23. For the geometry of the projective scheme see [Movshev, Proposition 3 and Corollary 10](https://arxiv.org/pdf/1105.0127). There is no additional element of the affine quadratic quotient supported only at the vertex. This also follows from the length-nine resolution over the 32-variable polynomial ring, or the Gorenstein property of the [actual affine quadratic ring](https://link.springer.com/article/10.1007/s00029-025-01024-x).
2. The invariant input makes each output block a transverse-equivariant polynomial map, separately homogeneous in the two halves. The \(b\)-block of \(d_3G_{\rm completed}\) has bidegree \((4-b,b)\) and lies in the fixed Fock/exterior component of \(S_D\otimes\Lambda^{13+b}R\). Its value at \(\lambda_*\) can have only weights of supported monomials of that bidegree. For a stabilizer element \((L,\alpha,\beta)\), its value is killed by the tensor action of \(L\) plus the scalar \((4-b)\alpha+b\beta\). This follows by differentiating equivariance and homogeneity, and uses only necessary conditions on a polynomial value.
3. The weight-restricted value columns number \(404,324,92,4\) in the four bands. Sparse stabilizer matrices have modular pivot ranks \(390,313,86,4\) at 65521. Appending coordinate rows on the nonpivot columns is full column rank modulo that prime, so is full column rank over the rationals. Thus the \(14+11+6=31\) coordinate values in the [receipt](scalar-superfield-pure-spinor-raw-n8-generic-closure-20261201.json) separate the relevant output. No claim is made that this separating set has minimal size. The number 14 in the first band, for example, is an upper bound for possible values before polynomiality, not the global invariant multiplicity 7.
4. All 31 completed residuals vanish over the rationals. The receipt records the active, radical and \(m=4\) pieces separately. Steps 1 to 3 give zero at the whole value space at \(\lambda_*\), then on the dense orbit and in the actual polynomial quotient. This is not inference from a collection of vanishing point samples.

Replay from the repository root with
\[
\texttt{python3 scripts/offshell11/certify\_quartic\_pure\_spinor\_raw\_n8\_orbit\_separation.py}.
\]
Receipt SHA-256: \(\texttt{e44b829fa623c4076c959dccfbc1234f58756901f53d37fee082a59f88f411fd}\).
