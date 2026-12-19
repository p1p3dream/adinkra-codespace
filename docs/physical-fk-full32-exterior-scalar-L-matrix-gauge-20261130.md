# A class obstruction for all polynomial matrix links made from the scalar \(D\)-quadratic

30 November 2026.

The rank-drop screen applies to whole families of listed gauge maps, not just the original slash graph. On any finite number of identical exterior-old field copies, allow arbitrary polynomial matrices in \(q=p^2\) and the single scalar covariant-derivative operator \(L=\tfrac12(C^{-1})_{ab}D_{e_a}D_{e_b}\). Take the actual extra gauge image of those matrices from free copies of the same parameter module, in addition to inherited ordinary gauge on each field. Then **no choice of polynomial matrix and no paired invariant kinetic gives \(128\mid128\) null Euler modes**.

There are two independent filters: the smallest positive gauge-rank drop is at least \(16{,}220{,}160\) per parity, and even after setting that drop to zero an actual nonfree radical quotient has a socle excess forcing at least \(227{,}082{,}240\) Euler modes per parity. This covers rectangular, nondiagonal and linked matrices without an exponent or copy count cutoff. It does not cover additional parameter-kernel generators or other tensor-valued covariant operators.

## Spectrum and actual rank quantum

Let \(\Phi(x,q)\) be the gauge matrix on the copy labels. Its actual additional gauge is \(\operatorname{im}\Phi(L,q)\) after the ordinary inherited gauge. The map commutes with all charges and preserves ordinary gauge because each entry is a polynomial in the same even intertwiner. Field and parameter copies are the same \(V=\Lambda C_{\rm ch}^{\vee}\otimes H\) as in the exterior construction. On every nonzero momentum fibre, the old gauge quotient factor has total dimension \(495\).

At nonnull momentum, \(L\) has the [symplectic quadratic spectrum](physical-fk-full32-exterior-symplectic-D-gauge-20261130.md) \(2j\sqrt q\), \(-8\le j\le8\), with right Clifford multiplicity \(\binom{16}{8+j}\). The actual extra gauge rank in either parity is
\[
  c_0\sum_{j=-8}^{8}
     \binom{16}{8+j}\operatorname{rank}\Phi(2j\sqrt q,q),
 \qquad c_0=495\cdot2^{15}=16{,}220{,}160.
\]
This counts independent image directions in the direct sum of eigenspaces, not parameter columns.

At nonzero null momentum \(L\) acts by multiplication by \(\ell=\sum_i x_i\) in \(B=\mathbb C[x_1,\ldots,x_{16}]/(x_i^2)\), with the active and old factors as in the scalar gauge. The actual extra rank is \(c_0\) times the rank of \(\Phi(\ell,0)\) on the Boolean factors and copy labels. Parity balance also follows from the invertible active odd charge. Consequently the rank drop is a nonnegative multiple of \(c_0\). A positive drop already exceeds the allowed Euler count \(128\) in either parity; a polynomial kinetic annihilating gauge cannot gain rank on specialization.

## Exact null module of arbitrary scalar matrix links

Take the Smith form of \(\Phi(x,0)\) over \(\mathbb C[x]\) localized at \((x)\). Row and column operations remain invertible on substitution \(x=\ell\), because denominators and unit factors have nonzero constant terms and \(\ell^{17}=0\). These transformations commute with all the actual radical charges. Thus the specialized field quotient is a direct sum with:
- no surviving field from a unit pivot;
- a factor \(B/(\ell^e)\) for each Smith exponent \(1\le e\le16\);
- an unchanged \(B\) factor for a zero row or any exponent \(e\ge17\).

Each factor retains the old and active multiplicity labels. This is a statement about the actual specialized image; no new kernel of a fibre map is added to the gauge. In the Boolean model each radical charge acts by \(x_i\) times an invertible matrix on the generating space. After extracting the active matrix factor, let \(m=126{,}720\) be the common multiplicity from \(V\) before the Boolean factor. Every surviving factor has radical top of dimension \(m\); each unchanged factor also has socle of dimension \(m\).

For a truncated factor \(B/(\ell^e)\), the top Boolean degree is \(\lfloor(16+e-1)/2\rfloor\). Its dimension at degree \(d\) is
\[
  \max\!\left(0,\binom{16}{d}-\binom{16}{d-e}\right).
\]
The Boolean addition operator, removal operator and degree grading form the tensor product of 16 two-dimensional \(\mathfrak{sl}_2\) representations. Their raising chains are symmetric about degree 8, so every power \(\ell^e\) has maximal rank between its source and target degrees, giving the formula. All vectors in the last Boolean degree are in the radical socle. The smallest of those last-degree dimensions over \(1\le e\le16\) is 15, so each such factor gives socle excess at least \(14m\). The excesses cannot cancel against unchanged factors.

The opposite Ward dual has socle of dimension equal to the opposite top, and both signs give the same Smith data and multiplicity count. Any invariant kinetic maps the source socle into that target socle. Thus **one** truncated factor forces reduced kernel at least \(14m\), or \(128\cdot14m=227{,}082{,}240\) per parity. If there are no truncated factors but the quotient is nonzero, its unchanged factors form a free regular radical module, and the [graded free-module floor](physical-fk-full32-exterior-graded-kernel-floor-20261130.md) already excludes any nonzero null kernel smaller than \(3{,}111{,}680\) per parity. A zero quotient cannot contain the physical modes either.

The [completed determinantal link](physical-fk-full32-exterior-linked-symplectic-D-20261130.md) is not assumed to be in this scalar matrix class: its allowed parameter kernel is supplied by extra determinantal columns. It has its own distinct occurrence and socle test. An exterior gauge carrying the right spectrum would have to change more than the polynomial functions, matrix size, or link pattern in this single-scalar class.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-exterior-scalar-L-matrix-gauge-exact.json) and [checker](../scripts/fk/seal_component_full32_scalar_L_matrix_gauge.py) verify all 16 exponents, the rank arithmetic and a nondiagonal symbolic Smith control against its direct null matrix. The argument works without forming any full-size field or gauge matrix.
