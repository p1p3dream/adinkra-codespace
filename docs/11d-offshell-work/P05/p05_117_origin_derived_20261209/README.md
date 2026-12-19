# Derived fibre of the actual matched symbol at the vertex

Use the actual reflexive prolongation \(E\xrightarrow D S\) and
its cokernel \(C\), with the selected model and field-of-definition
hypotheses of the [origin extension review](../p05_117_matched_origin_extension_review_20261208.md).
Write \(A\) for the smooth ambient momentum ring, locally at the
vertex, \(R=A/(\delta)\) for the reduced quadric cone, and \(k\)
for the residue field. The accepted [threshold calculation](../p05_117_vertex_exact_thresholds_20261209/README.md)
gives thresholds \(3,4,4\) in the order \(44,128,84\).

## Which derived fibre is computed

The prolonged \(D\) is injective. In degrees \((-1,0)\),
\([E\xrightarrow D S]\simeq C[0]\). Its ambient derived vertex fibre is
therefore \(C\otimes_A^{\mathbf L} k\), with
\(H^{-i}=\operatorname{Tor}^A_i(C,k)\). It is not the fibrewise null
space of \(D\otimes k\), nor cohomology of the original raw
gauge complex evaluated by setting momentum to zero.
No individual presentation of \(E\) or \(S\) is asserted below.

## Minimal linear free resolution over the ambient ring

By the [ordinary sections and right grading](../p05_117_reflexive_wave_vertex_20261208.md)
and the threshold identification of \(C\), as an \(R\)-module it
is the direct sum of the three section tails. Each is generated
by its \(n=0\) degree after an independent grading shift:
\[
 C_\lambda=\bigoplus_{n\ge0} V_{\lambda+n\omega_1},\qquad
 \lambda=(5,2,0,0,0),\
 (11/2,3/2,1/2,1/2,1/2),\
 (5,1,1,1,0).
\]
Each module uses the actual product of sections; the grading
is the one given by the homogeneous cone. Localization at
the accepted \(b(\delta)\) has no effect on \(C\) or its
local minimal Betti numbers.

On the projective quadric \(Q^9=G/P\) of isotropic lines in
the eleven-vector \(V\), denote the tautological line by
\(L=\mathcal O(-1)\), its orthogonal quotient by \(U=L^\perp/L\),
and write \(\lambda=(a,\beta)\) with \(\beta\) the compact Levi
highest weight. Let \(\mathcal V_\lambda\) be the homogeneous
bundle in the section-module convention
\(H^0(Q,\mathcal V_\lambda(n))=V_{\lambda+n\omega_1}\).
The tautological total space \(Z=\operatorname{Tot}(L)\)
inside \(V\times Q\) is cut out by the quotient of \(V\) by
\(L\); its Koszul exterior bundle is \(\xi=(V/L)^*\cong L^\perp\).
Tensor that Koszul resolution by \(\mathcal V_\lambda\) pulled back
from \(Q\); the differential is contraction by the image of
the momentum coordinate in \(V/L\). Push to \(V\) by the
[geometric technique](https://www.cambridge.org/core/books/abs/cohomology-of-vector-bundles-and-syzygies/geometric-technique/23C8D41F7FB060812AB307E3E824A0E2).
The higher images of the twisted structure sheaf on \(Z\)
vanish, because the grading gives the sum of
\(\mathcal V_\lambda(n)\), \(n\ge0\), each dominant.

In fact all the Koszul terms are acyclic for higher \(Q\)-cohomology.
Use
\[
 0\longrightarrow L\otimes\Lambda^{i-1}U
 \longrightarrow\Lambda^i\xi
 \longrightarrow\Lambda^iU\longrightarrow0 .
\]
A compact irreducible \(V_\nu\) in
\(V_\beta\otimes\Lambda^j U\) has first coordinate at
most \(\beta_1+1\), since the exterior vector weights
have no repeated positive first vector weight. Here
\(a-1\ge\beta_1+1\) for each tail. Both \(B_5\) weights
\((a,\nu)\) and \((a-1,\nu)\) are dominant. Thus
Borel–Weil–Bott gives the acyclicity of both filtered
pieces, hence of the full terms. Global sections of the
twisted tautological Koszul complex give the actual free
resolution over the regular ambient ring. Its \(i\)-th term is
\[
 A(-i)\otimes H^0(Q,\mathcal V_\lambda\otimes\Lambda^i\xi).
\]
All adjacent maps are linear, so this is minimal. The
rotation character of the generator space, written using
compact tensor multiplicities \(m_{\beta,j}(\nu)\), is
\[
 \bigoplus_\nu m_{\beta,i}(\nu)\,V_{(a,\nu)}
 \quad\oplus\quad
 \bigoplus_\nu m_{\beta,i-1}(\nu)\,V_{(a-1,\nu)} .
\]
This direct sum is the rotation representation, not a claim
that the homogeneous filtration splits as a vector bundle.
The physical parity follows its \(44,128,84\) tower; derived
homological degree is separate. No supercharge matrix on these
syzygies is inferred by the character.

The Rust [checker](betti.rs) computes the compact tensor
multiplicities by signed Weyl reflection, and verifies their
dimensions and the full ambient Betti dimensions independently
against the Weyl Hilbert-series finite differences. The complete
doubled-weight spectrum is in [tor-spectrum.json](tor-spectrum.json).
Totals in homological order 0 through 10:

| i | dimension |
|---:|---:|
| 0 | 731,105 |
| 1 | 6,128,529 |
| 2 | 23,688,764 |
| 3 | 55,303,865 |
| 4 | 86,014,324 |
| 5 | 92,850,559 |
| 6 | 70,297,502 |
| 7 | 36,797,739 |
| 8 | 12,729,067 |
| 9 | 2,624,908 |
| 10 | 244,838 |

The last term is exactly \(V_{44[2]}\oplus V_{128[3]}\oplus
V_{84[3]}\), since \(\Lambda^{10}\xi=L\otimes\det U=L\).
Thus \(\operatorname{pd}_A C=10\) and both ambient and cone
vertex depths of \(C\) are 1. The ordinary residue-field
cokernel has dimension 731,105, but the derived fibre has
the other ten nonzero homological degrees.

## Cone restriction and matrix factorization

The original \(D,B\) satisfy \(DB=BD=\delta\) on the
actual reflexive modules. They are not assumed to form a
matrix factorization on free modules. Since \(\delta\)
is a nonzerodivisor on \(E\) and \(S\), the literal
null restriction of the matched two-term complex represents
\(C\otimes_A^{\mathbf L}R\). Its homology is \(C\) in two
adjacent degrees, with the degree-one homology carrying
the quadratic internal shift. These two homology objects
do **not** split in \(D(R)\): splitting would give unbounded
\(k\)-Tor after tensoring over \(R\), while the ambient
derived fibre computed above is bounded.
Transitivity gives
\((C\otimes_A^{\mathbf L}R)\otimes_R^{\mathbf L}k
 \simeq C\otimes_A^{\mathbf L}k\).

Separately, \(C\otimes_R^{\mathbf L}k\) is unbounded. For this
different calculation, the [graded Shamash construction](https://pi.math.cornell.edu/~irena/papers/ci.pdf#page=35)
on the ambient linear resolution uses homogeneous higher
homotopies of internal degree \(2q\) and homological degree
\(2q-1\). The higher homotopies exist because multiplication
by \(\delta\) is zero on the module; choosing their homogeneous
components preserves the defining equations. In the resulting
resolution every generator in degree \(i\) is still in internal
degree \(i\) relative to its tower. All differentials are
linear, hence the Shamash resolution is minimal and
\[
 \beta_i^R(C)=\sum_{q\ge0}\beta^A_{i-2q}(C).
\]
The first values are \(731105,6128529,24419869,61432394,
110434193,154282953,180731695,191080692,193460762,
193705600\), and both parity subsequences thereafter have
rank \(193705600\). The ninth cone syzygy is MCM and
carries the stable linear matrix factorization of the quadratic
hypersurface, with the corresponding module rank \(96852800\).
Over a splitting field, forgetting rotation multiplicities, the
linear square relations identify a graded Clifford module;
its simple parity halves have dimension 32, giving
\(6053300\) spinor matrix factorization copies.

For separate \(E,S\) work one consequence is
\(\operatorname{depth}_A E=2\):
\(H^1_{\mathfrak m}(C)=W/C\ne0\) injects in \(H^2_{\mathfrak m}(E)\),
and reflexivity gives the opposite bound. Thus
\(\operatorname{pd}_A E=9\), while \(\operatorname{pd}_A S\le9\).
The Tor long exact sequence injects the 244,838-dimensional
\(\operatorname{Tor}_{10}^A(C,k)\) in \(\operatorname{Tor}_{9}^A(E,k)\).
This still does not fix the underived kernel, the individual
resolutions, or the literal original-gauge specialization.

Reproduce:
\[
\texttt{rustc --edition=2021 -O betti.rs -o /tmp/p05-origin-betti}
\]
run the executable and compare stdout byte for byte with the JSON.
