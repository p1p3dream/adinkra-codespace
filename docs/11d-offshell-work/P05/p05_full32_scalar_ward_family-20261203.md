# No descended two-copy Ward form fixes the unchanged scalar null lattice

All regular, generically nondegenerate covariant opposite-Ward forms on the fixed whole \(2\times120\) saturated scalar trait leave at least **\(557{,}056\mid557{,}056\)** nonordinary null Euler directions. If a form retains the ordinary active simple in its null kernel, the nonordinary floor rises to **\(4{,}456{,}320\mid4{,}456{,}320\)**. This concerns Euler nullity on the specified lattice, not a count of propagating poles.

## Audit of the full filtration and the common shift

The [whole-trait filtration](p05_full32_scalar_trait_degree_bound-20261203.md) has radical degrees \(0,1,2,3\). The four ranks \(1,16,120,120\) have an independent rational proof. After Clifford-word reduction, the panels are restrictions of products of signs \(z_i=\pm1\) to a pair of negative positions, so \(\sum_i z_i=12\). The even constant and quadratic panel contains every \(z_i\), since
\[
 \sum_{j\ne i}z_i z_j=12z_i-1.
\]
The odd linear and cubic panel contains 1 and every quadratic, since
\[
 \sum_{k\ne i,j}z_i z_j z_k=12z_i z_j-z_i-z_j.
\]
In either full panel the factors \((1-z_i)(1-z_j)/4\) isolate each of the 120 pair columns. The sixteen linear rows alone are independent: evaluation on each negative pair forces all coefficients equal and then zero. These identities verify the rational ranks without trusting the reduction prime. Together with the Clifford and parity separation in the trait certificate, the layer dimensions are \(65{,}536,\ 1{,}048{,}576,\ 7{,}798{,}784,\ 6{,}815{,}744\). Each is equally split in field parity by a unit active odd charge.

Under the common \(\delta^{-5}\) shift, for \(\delta=s^4\), a primitive pair from degrees \(r,r'\) acquires the factor \(s^{12-2(r+r')}\). This verifies regularity and kills all rows of degrees \(0,1,2\) at \(s=0\). Their total dimension is \(8{,}912{,}896\). These results are bound in [the separate common-shift receipt](p05_full32_scalar_scaled_null_floor-20261203.json).

## The distinct Ward family, including its non-symmetric rest form

Keep the same bare Berezin normalization and the pinned chiral degree \(2,14\) labels. The normalized rest \(G_C\) is symmetric as a complex matrix by the opposite transpose rule, and real by \(X\overline{G_C}X=G_C\). Thus the **general** form is
\[
 G_C=aI+bX+i c Z,\qquad
 X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
 Z=\begin{pmatrix}1&0\\0&-1\end{pmatrix},
\]
with \(a,b,c\) real for real \(s\). The \(i c Z\) term is a real skew contribution in the real fixed-copy frame; requiring an additional symmetric same-fibre Gram would set \(c=0\). It is not excluded merely by the actual formal opposite Ward convention.

In the fixed raw trait \(D_{is}=D_s\mathcal T\) with \(\mathcal T\) the active-preserving, radical-negating reflection on PBW words. The Berezin right volume is invariant under \(\mathcal T\). The descended symbol at the same momentum therefore has \(a(is)=a(s)\), \(b(is)=b(s)\), \(c(is)=-c(s)\): the two first coefficient series have powers \(0\bmod4\), while the third has powers \(2\bmod4\). This allows a genuinely new fractional-in-\(\delta\) normalized coefficient on the cover without making the descended raw form multivalued.

## Exact regularity bounds on the fixed trait

The [ordinary primitive block](p05_full32_scalar_ordinary_ward-20261203.md) in degree order \(2,3\) is now
\[
 \begin{pmatrix}
 s^{24}(a+b)&i s^{22}c\\
 i s^{22}c&s^{20}(a-b)
 \end{pmatrix}.
\]
It forces \(\operatorname{ord}_s(a-b)\ge-20\) and \(\operatorname{ord}_s c\ge-22\). To get the same bound on \(a+b\), use right \(84\) with the *negative-volume* left spectator \(128\), a transverse chirality fact checked from the same oriented torus. The \(+X\) branch has only odd radical coefficients because the right degree-14 sign on this spectator is \(-(-1)^r\). It has \(84\cdot128=10{,}752\) reduced dimensions per active simple. Degree one can see at most \(16\cdot256=4{,}096\). The kernel of that coefficient therefore gives at least 6,656 independent reduced degree-three directions in the \(+X\) branch, since the full trait depth is three. Pair any of them with its opposite \(E\)-conjugate. Its unit rest coefficient is \(a+b\), with no \(i c Z\) contribution since that term exchanges the \(X\) eigenbranches. The primitive factor there is \(s^{20}\), forcing \(\operatorname{ord}_s(a+b)\ge-20\).

These three bounds also **suffice** for regularity on the complete trait. Choose the primitive frames by the \(\mathcal T\) eigenspaces; their initial degree parity is the eigenvalue sign. The \(a,b\) terms preserve this parity and can only pair grades of the same parity, with \(r+r'\le6\). The \(c\) term reverses it, with \(r+r'\le5\). The exponent \(32-2(r+r')\) before its coefficient yields minimum row orders \(4,4,0,0\) by grade after the worst allowed coefficients. This is a trait result, not an eleven-momentum regularity assertion.

## Nullity and actual gauge

Grades zero and one therefore always lie in the null Euler kernel. Neither contains the ordinary active simple, which first occurs in grade 2. Their sum gives the unconditional nonordinary floor \(557{,}056\) per parity.

If \(c=s^{-22}\hat c(\delta)\) with \(\hat c(0)\ne0\), the ordinary block at \(s=0\) has two opposite off-diagonal entries in the real fixed convention and is invertible, irrespective of its remaining diagonal. It then has **no** ordinary wave in its null kernel. Keeping an ordinary kernel requires \(\operatorname{ord}_s c\ge-18\) by descent. The minimum row orders then improve to \(8,4,4,0\); all grades below 3 vanish in the Euler kernel, leaving \(4{,}456{,}320\) nonordinary directions per parity after excluding the one ordinary copy in grade 2.

For example, the grade-zero part by itself has \(32{,}768\) nonordinary directions per parity, is killed by every null radical supercharge, and has no first normal pairing even at the worst common-shift normalization, whose grade-zero row order is at least \(s^6\). These are extra solutions of the null Euler equation, not a proof that they propagate.

A regular actual gauge \(G_{\rm gauge}\) on this same lattice would satisfy \(K G_{\rm gauge}=0\) identically. The form is nondegenerate over the fraction field, hence the image of any such gauge is torsion. The scalar lattice sits in a free module and is torsion-free, so that image is zero, including at the null point. Adding auxiliary gauge pairs while keeping the same quotient lattice and pairing does not change this conclusion. A viable alternative must change the actual quotient lattice, the generic kinetic kernel, or the field category.

Replay:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_scalar_ward_family.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_scalar_ward_family-20261203.json

Receipt SHA-256: 0d1fc57193c57eb0a30f8ede2837c7501b6a19f788b14597e7ddfebe19f947bf.
