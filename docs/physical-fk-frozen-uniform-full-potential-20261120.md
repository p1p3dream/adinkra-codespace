# Full strict potential quotient on uniform momentum jets

20 November 2026. Let \(S=k[p_0,\ldots,p_{10}]\) in characteristic zero and \(B_N=S/(p)^N\). Require the ordinary Euler equations, the unchanged curled descendant, both actual uncurled gravity laws, the uncurled three-form law, and the strict three-form-to-gravitino projection. The derivative laws are imposed modulo their corresponding **ordinary** gradients. Potential classes are identified when their differences are ordinary gradients, whether or not an arbitrary such gradient preserves the strict relation on its own.

The [previous curvature theorem](physical-fk-frozen-origin-strict-typed-lift-20261120.md#the-optional-law-excludes-curvature-on-every-uniform-jet) rules out every curvature in this system on \(B_N\). The full potential quotient nevertheless has two parts:

1. The [last-band graph](physical-fk-frozen-uniform-socle-potentials-20261120.md) of independent top metric, three-form and vector-spinor classes, together with the fixed degree-31 partners of the top gravitino.
2. A **single conformal metric module** in the preceding momentum band, with top PBW word and an explicit first-order correction. No independent lower three-form, gravitino, or traceless metric classes survive.

The original frozen frame and independent scale reach the entire quotient, not only its last-band part. This is a result on these nonflat origin quotients and does not give the missing generic polynomial source gauge arrow.

## 1. Reduce to the penultimate metric

Write \(b=N-1\), \(r=N-2\), and assume \(N\ge2\). Ordinary polynomial exactness in each complete homogeneous band shows from zero curvature that \(h_j\) for \(j<r\) and \(A_j,v_j\) for \(j\le r\) are actual ordinary gradients. In degree \(r\), the first gravity law makes the metric modulo gradients a pure degree-32 PBW word \(H\Omega\). The reason is that the charge contractions of lower metric bands and the constant bilinear in the degree-\(r\) spinor are gradients, while the common annihilator of exterior insertions on the metric quotient is top exterior degree.

At degree \(b\), PBW degree 32, the reverse law fixes degree-31 gravitino \(v\) from the connection on \(H\), up to an ordinary spinor gradient. Longitudinal parts of \(H\) affect this only by another gradient. The lower spinor bands cannot contribute at PBW degree 32 via a momentum contraction. The form flux is zero.

## 2. Timelike test excludes the traceless metric

Evaluate the homogeneous identities at the direction \(p=e^0\); this is evaluation of polynomial coefficients, not specialization of the quotient ring at a nonzero point. The uncurled form equation at degree \(b\), PBW degree 31, fixes the transverse part of the degree-30 form in terms of the forced gravitino. This uses exterior insertion on a two-hole word, hence the signed symmetry of its two output rows. The contracted term from \(A_{r,32}\) is a longitudinal form because \(A_{r,32}\) is an ordinary gradient.

In the strict equation, apply the double Clifford contraction to the remaining longitudinal form columns and all spinor gradients. For the diagonal metric samples the gamma signatures put the right side in one 352-row sector. The [exact calculation](../scripts/fk/seal_frozen_uniform_penultimate_metric.py) includes every one of its **704** longitudinal degree-30 form columns and **32** spinor gradient columns. The joint projected span has rank **311** over the rationals. The trace sample lies in that span. The traceless transverse sample \(H_{11}=1,H_{33}=-1\) has two remaining exact entries \(-256,-256\).

The obstruction quotient before restricting to a signature is equivariant under the timelike stabilizer \(\operatorname{Spin}(10)\). The transverse symmetric tensor is \(1+54\), while the possible longitudinal top \(A_{r,32}\) comes from a transverse two-form of dimension 45. The surviving nonzero row on the 54 therefore excludes the entire traceless metric. Neither the scalar metric nor the longitudinal top form can cancel it. In particular the lower form gradients were not discarded from the **strict** relation, which need not be invariant under independent ordinary gradients. They were included as a separate possible stabilizer type. Lorentz transport and homogeneity give the same exclusion in every nonnull direction.

The resulting penultimate metric condition is globally polynomial. Over the fraction field it has a unique expression
\[
H=s\eta+p\odot\xi.
\]
The \(66\)-row matrix of the scalar and the eleven symmetric gradient columns has rank 12 at every nonzero \(p\): \(p\odot\) is injective there, and a nonzero multiple of the full metric cannot be a tensor of rank at most two. At each height-one prime some momentum coordinate is nonzero in the residue field, so a 12-minor is a unit in the local ring and the unique \(s,\xi\) are regular. The polynomial ring is normal. Thus both are polynomial, with \(s\) of degree \(r\) and \(\xi\) of degree \(r-1\). No powers of \(p^2\) need to be inverted to represent the class.

## 3. Exact conformal lift in the unchanged typed source

For \(B_2\) choose \(H=\eta\) at momentum order zero. The [receipt](../results/fk_eq40_20261031/physical-fk-frozen-uniform-full-potential-20261120/sealed.json) and [archived rational coefficients](../results/fk_eq40_20261031/physical-fk-frozen-uniform-full-potential-20261120/polynomial-trace-corrections.json.gz) give a single polynomial solution covering all eleven momentum coefficients. It uses one common ordinary spinor gradient. After that change the full untransported form row has zero diagonal and satisfies the signed symmetry for every two-hole word. Hence the literal strict relation holds with **zero uncurled form defect**. For the metric law the antisymmetric two-hole residual is one common symmetric gradient; the complementary part is solved by exterior insertion. Every axis has 144 metric corrections, 1,920 form corrections and 352 gravitino coefficients. The reverse law also has one common actual spinor gradient.

In the original source, top-volume scale provides \(H=\eta\) at order zero. Its literal form is zero there and any first-order intrinsic form is top volume, which has zero charge insertion at that order and cannot affect the desired degree-31 gravitino. The first-order PBW30 three-form correction can be chosen Lorentz equivariantly since the finite-dimensional target system, including the strict relation, is covariant. The verified literal metric-zero degree-27 frame image has codimension at most one in the full PBW30 form. If this cokernel is present, it is a Lorentz scalar. It cannot obstruct a correction of a scalar donor at one momentum order, because the obstruction would be an invariant in the vector representation tensored with that scalar. Thus the actual degree-27 frame realizes the required form without introducing a degree-28 metric.

The required degree-30 metric is reached independently by the degree-29 frame and scale, whose associated first-order form can only be top volume and is harmless at that order. This produces the actual strict frozen first-jet representative. Multiplication by each degree-\(r\) monomial gives all \(S_r\) penultimate classes on \(B_N\). Subtract one such lift from an arbitrary solution. Every class at or below the penultimate band then vanishes except ordinary gradients, so the remainder modulo gradients is exactly the verified last-band graph.

## 4. Exact dimensions

With \(s_j=\binom{j+10}{10}\) for \(j\ge0\) and zero otherwise, the dimension is
\[
\underbrace{583s_b-98s_{b-1}+11s_{b-2}-s_{b-3}}_{\text{last band}}
+\underbrace{s_{b-1}}_{\text{penultimate conformal class}}.
\]
The first values are **583, 6,316, 37,422, 160,456** at \(N=1,2,3,4\). At \(N=1\) there is no penultimate band. These classes have zero curvature, so they do not add propagating physical modes or contradict the ordinary regular-momentum gauge obstruction. Their classification uses full homogeneous bands and does not apply to arbitrary nonuniform origin modules.

## 5. Exact transitions and the completed origin

Let \(\mathcal Q_N\) be the quotient above, with the maps induced by ordinary reduction of source fields. Under \(B_N\to B_{N-1}\), the last momentum band vanishes and the penultimate conformal representative \(s\eta\Omega\) becomes a last-band pure metric at the receiving level. Its first-order corrections have disappeared. The map from \(s\) to this receiving ordinary potential class is injective: a nonzero multiple of the full metric cannot be a polynomial symmetric gradient, which has rank at most two at a generic point. Thus \(\mathcal Q_N\to\mathcal Q_{N-1}\) has image exactly the last-band conformal metric, of dimension \(s_{N-2}\); its kernel is precisely the last-band part of \(\mathcal Q_N\).

Every composite of two consecutive reductions is zero. A nonzero finite-jet class admits a lift by one order exactly when it is a last-band conformal metric, and then it does not admit a lift by two orders. The inverse limit of the quotients is zero. More concretely, a formal power-series strict solution in the central completion has zero ordinary potential class at every finite order, because it reduces from two orders higher. The ordinary gauge submodule is closed in the finite free completed target: its quotient is finite, so its maximal-ideal powers intersect in zero. Hence the formal solution is ordinary pure gauge, not just separately gauge to each finite order. This is a statement about actual ordinary target gradients, not a lift by a frozen source gauge parameter.
