# No polynomial charge section whose Euler output is local on one radical spinor ray

This is a fixed-null, ghost-three **field/gauge** obstruction. It additionally assumes holomorphic coefficient locality only along the smooth radical ray used below. It does not assume strict equivariance of representatives or impose any bound on the degree of polynomial corrections. In particular it does not decide the general little-group-equivariant splitting problem.

Let \(s:W\to W_{\rm nm}\) be a linear section of the field/gauge projection, equivariant for the corrected charges on the quotient. For a raw minimal field \(X\) put \(Y(X)=Q_k\,s([X])\), taking any polynomial representative of the lifted class. This is a well-defined Euler output, since \(Q_k^2=0\). Its count-zero component is \(d_k X\). It kills every genuine minimal gauge boundary. The corrected charges anticommute with \(Q_k\), so \(\widehat S_i Y(X)=-Y(S_iX)\) holds as an actual Euler equation, not just modulo gauge.

Call this Euler map local on the holomorphic ray \(\lambda=t c\) if any two raw minimal fields agreeing there have Euler outputs agreeing there for arbitrary barred variables. This is weaker than requiring an operator on cochains linear over all holomorphic coordinates. It is not implied by spacetime locality. The [literal radical-line certificate](p05_full32_nonminimal_null_gauge_section-20261203.md) gives \(c=e_0+e_7\), a nonzero smooth pure-spinor direction in the radical of the pinned momentum slash.

Take \(X=\lambda_0^3\theta^0\) and the genuine ghost-two parameter \(\beta=\lambda_0^2\theta^0\). On the ray the two momentum wedge terms vanish, \(S_c\) is the odd derivative in direction \(c\), and \(d_k=t S_c\) in the minimal variables. Hence on this ray
\[
 S_cX=t^3=d_k\beta,\qquad d_kX=t^4 .
\]
If \(Y\) were ray-local, then \(Y(S_cX)=Y(d_k\beta)=0\) there. It follows that \((S_c+r(c)/2)Y(X)=0\) there. Combining this identity with \(Q_kY(X)=(tS_c+\bar\partial)Y(X)=0\) gives
\[
 \bar\partial Y(X)=\tfrac{t}{2}r(c)Y(X)
 \quad\text{at }\lambda=t c .
\]
All evaluations are polynomial identities on the complexified domain with independent holomorphic and barred coordinates; no contour manipulation is used.

Pull the form-degree-one part of this equation back to a barred radial ray \(\bar\lambda=u b\) through a smooth dual spinor with \(\langle c,b\rangle\ne0\); the dual cone spans the full spinor space. Fix \(t=1\) and take the theta-degree-zero coefficient \(f(u)\) of the form-degree-zero term. Then \(f'(u)=\langle c,b\rangle f(u)/2\). Since \(s([X])\) is polynomial, \(f\) is polynomial. Its constant \(f(0)=1\) follows from the actual projection of the Euler output, whereas the differential equation permits only the zero polynomial. This contradiction applies even with arbitrary gauge corrections and all barred degrees, for this locality hypothesis.

The existing abstract charge-module section must therefore mix holomorphic coefficient data even along this single ray. This is a constraint on how a possible equivariant splitting is realized, not a claim that no unrestricted polynomial splitting exists. In particular the minimal complex here is not a module of fields localized in spacetime by evaluating an auxiliary pure spinor.
