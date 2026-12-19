# The repaired W65 gauge cannot lift the fixed uniform quotient line

29 November 2026.

The [real moving-gauge repair](physical-fk-full32-w65-real-moving-gauge-and-kinetic-20261129.md) resolves the nonnull field-character issue and gives a nonnull quadratic pairing. There is a stronger obstruction to lifting the **same** W65 timelike line in that gauge: allowing arbitrary momentum-dependent polynomial raw return maps does not help. The gauge images are homogeneous under momentum rescaling, and the quotient return was required to be constant in the fixed line quotient coordinates. Lorentz covariance then makes every positive-degree raw return invisible on the timelike quotient. The boost-rank obstruction applies to the remaining constant representative.

## Ray homogeneity fixes the quotient degree

Use finite fixed Lorentz raw field representations in both parities. On the timelike open let the actual gauge images satisfy
\[
 G_B(\lambda p)=G_B(p),\qquad G_F(\lambda p)=G_F(p)
 \quad(\lambda>0).
\]
These are equalities of raw subspaces, not just ranks. They hold for the ordinary old gauges (linear in \(p\)) and for the newly proposed auxiliary gauges (the homogeneous polynomial projectors). Thus the actual vector-space quotients are the same along each ray, and their identification is independent of \(\lambda\). The known W65 line is specified in this identification, not via an arbitrary \(t\)-dependent frame.

Suppose an odd-to-even raw return \(B_a^{\rm raw}(p)\) is any polynomial of finite degree. Decompose it into homogeneous components \(B_{a,d}(p)\). If the full return maps gauge to gauge, each homogeneous component does so on the timelike open: for fixed \(p\), evaluate \(B_a^{\rm raw}(\lambda p)\) on a vector in the fixed \(G_F(p)\) and pass to the fixed even quotient. Each coefficient of that scalar-parameter polynomial must vanish. Hence each component defines an actual quotient map \(b_{a,d}(p)\).

Suppose the induced charges are Lorentz covariant on the quotient. This is weaker than requiring strict covariance of the raw return. On comparing covariance at \(p\) and \(\lambda p\), with the same actual quotient at each point along the two rays, each induced map \(b_{a,d}\) has the same covariance identity in its own degree. The Lorentz transformation of the charge labels is linear and independent of \(\lambda\), so it does not mix those coefficients.

Now require the **whole literal uniform W65 odd-to-even quotient return**
\[
 b_a(t e_0)=\widehat B_a
\]
for nonzero timelike \(t\) in the fixed quotient frame. At every positive degree \(d\) one has \(b_{a,d}(e_0)=0\) for every charge, by the polynomial comparison in \(t\). Covariance transports this zero to every point on the future unit timelike orbit, and homogeneity transports it to the future timelike open. Thus
\[
 b_a(p)=\left.B_{a,0}\right|_{M_F(p)\to M_B(p)}
\]
on that open. The raw positive-degree terms can still be nonzero; the statement is that they have zero induced return, including its first boost derivative. In a moving projection their projected raw derivative can be nonzero and cancel against the derivative of the projection. The compact receipt explicitly checks that cancellation in an exact small ray-homogeneous gauge control.

## Apply the actual moving-gauge rank bound

The [polarized boost identity](physical-fk-full32-lorentz-boost-gates-20261129.md) now applies using \(B_{a,0}\) as a constant representative of the **entire induced** return, not as an assumption about the input raw ansatz. Its only quotient derivative comes from the moving even gauge image. For a detecting spatial charge pair the identity requires an invertible operator on the even quotient to have image in \(W+T W\), with \(\dim W\le g_B\) for the actual even gauge rank \(g_B\). Thus \(n\le2g_B\), where \(n\) is the even quotient dimension. The archived momentum charge matrices supply a detecting pair on every spatial axis.

For the repaired W65 presentation the exact values are
\[
 n=2{,}129{,}920,\qquad
 g_B=19{,}338,\qquad
 2g_B=38{,}676 .
\]
The maximal rank on that side of the identity falls short by **2,091,244**. Thus there is no Lorentz-covariant polynomial raw charge lift of the fixed uniform W65 quotient line with this homogeneous moving gauge, even permitting arbitrarily high raw return degree. This conclusion uses only the homogeneous gauge, quotient line, and polarized charge algebra; it does not require a kinetic ansatz at complex or null momentum.

The scope matters. One can change the effective timelike quotient line so that positive-degree returns really survive there, change gauge images so they vary even along a ray, use a momentum-dependent quotient identification instead of the fixed line, or substantially change the moving gauge rank. None is tested here. In particular this does not revoke the exact W65 Spin(10) line witness; nor does it establish a new all-momentum action, determine the null spectrum, or broaden the independent finite strict null theorem.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-homogeneous-gauge-line-gate-exact.json) binds the actual repaired ranks and the exact pure-gauge derivative cancellation. The homogeneous coefficient and boost-rank arguments give the general obstruction without testing a large return ansatz.
