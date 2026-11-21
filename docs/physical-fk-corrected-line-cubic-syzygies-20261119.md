# A scalar obstruction and a folded exact Rarita test for cubic origin bases

19 November 2026. A Rarita survivor on the gradient-compensated corrected 77-column line over a full-catalecticant cubic origin base requires more than null Hessian corank two. It requires **at least seven independent quadratic null-Hessian syzygies**, with linear relations among them, and **no degree-one syzygy**. In particular the graded null-Hessian kernel cannot be free. These are necessary conditions, not a classification of the exceptional cubics.

## The complete quadratic metric obstruction

Write \(S\) for the 32-dimensional spin space, \(A=\mathbb Q(i)[x]/(q)\), \(K=\ker(C:A^{11}\to A^{11}(1))\), and \(C(x)_{ij}=\sum_k c_{ijk}x_k\). In a single PBW coefficient the [literal first uncurled metric equation](physical-fk-corrected-line-cubic-hessian-20261119.md) is \(C(x)Y(x)=\Gamma(x)\psi(x)\) in the free polynomial ring, with both tuples linear. This commutes with the Clifford factor and \(\Gamma(x)^2=q(x)I\). The map
\[
(Y,\psi)\longmapsto Z=\Gamma(x)Y(x)\bmod q
\]
identifies metric-equation pairs modulo literal gradient pairs \((\Gamma(x)\eta,C(x)\eta)\), for a constant spinor tuple \(\eta\), with
\[
\{Z\in K_2\otimes S:\Gamma(x)Z=0\text{ in }K_3\otimes S\}.
\]
Indeed for any homogeneous lift \(\widetilde Z\), the polynomials \(Y=\Gamma(x)\widetilde Z/q\), \(\psi=C(x)\widetilde Z/q\) are linear and satisfy the uncurled equation. Changing the lift by \(q\eta\) adds precisely a literal gradient pair. Conversely \(\Gamma Y\bmod q=0\) gives exactly such a pair by cancellation in the free polynomial ring. A nonzero pair class need not carry curvature: the curl of its \(\psi\) must be computed and the ordinary Euler equation must still hold.

## A linear Hessian syzygy forces generic null corank one

There is no constant syzygy by full catalecticant. For a linear syzygy \(Bx\), write \(C(x)Bx=q(x)w\) with a constant covector \(w\). Polarization in \(x\) and symmetry of the cubic give
\[
c(By,z,t)=g(y,z)w(t)+g(y,t)w(z)-g(z,t)w(y).
\]
For example, the pair sum \(c(By,z,t)+c(Bz,y,t)=2g(y,z)w(t)\) and its two cyclic permutations solve for the displayed term. If \(w=0\), then \(B=0\) by catalecticant injectivity. If \(w\ne0\) and \(By=0\), tracing the displayed identity in \(z,t\) gives \((2-11)w(y)=0\). The remaining symmetric product of \(y^\flat\) and \(w\) vanishes only if \(y=0\). Thus \(B\) is invertible. Raising the output index gives
\[
C(x)B\ \simeq\ w(x)I+w^\sharp\otimes x^\flat-x\otimes w .
\]
At a generic null point \(x\) with \(w(x)\ne0\), contraction with \(x^\flat\) sends the right side to \(2w(x)x^\flat\). A vector in the kernel therefore lies in \(x^\perp\) and the same equation makes it proportional to \(x\). The null kernel is exactly one-dimensional. The [corank-one Euler argument](physical-fk-corrected-line-cubic-corank-one-20261119.md) then excludes Rarita curvature. Hence \(K_1=0\) for any remaining exceptional cubic.

## The incidence bound and the required linear relations

If \(Z\ne0\), take a minimal tensor presentation \(Z=\sum_{j=1}^m v_j\otimes\epsilon_j\) with independent \(v_j\in K_2\) and independent constant spinors \(\epsilon_j\). Let \(L\) be their spin span. Over the algebraic closure, \(Z(x)\ne0\) at a generic null \(x\), and \(\Gamma(x)Z(x)=0\). Thus \(L\) contains a nonzero spinor annihilated by \(\Gamma(x)\) there. For any fixed nonzero spinor \(\epsilon\), \(\{x:\Gamma(x)\epsilon=0\}\) is a totally isotropic subspace: the Clifford anticommutator \(2g(x,y)I\) kills \(\epsilon\) for any two such vectors. Its dimension is at most five. The incidence of these pairs \(([x],[\epsilon])\) consequently has dimension at most \(4+(m-1)\), while its projection dominates the projective null quadric of dimension nine. Therefore \(m\ge6\).

The Clifford relation itself gives nontrivial linear relations in \(A\) among those \(m\) quadratic vectors. In fact there are at least \(m\) independent linear relations: view the relations as the image of \(S^*\) under \(\lambda\mapsto(\lambda\Gamma(x)\epsilon_j)_j\), and evaluate the homogeneous degree-one coefficients at any fixed anisotropic vector. This evaluation is surjective onto an \(m\)-dimensional space because \(\Gamma\) at that vector is invertible; it takes place on linear polynomials, not as evaluation of the quotient ring. Since \(K_0=K_1=0\) in the exceptional case, the independent quadratic vectors are minimal generators. A free graded kernel cannot have these relations among its degree-two generators.

## The six-dimensional spin span cannot give an exception

For \(m=6\), the incidence over \(\mathbb P(L)\) has dimension at least nine and its fibres have dimension at most four. The closed locus of spinors with a maximal five-dimensional null annihilator must therefore be dense in \(\mathbb P(L)\), and hence all of it. Call such spinors pure. A six-dimensional linear space \(L\) of pure spinors whose annihilator incidence dominates the quadric must be \(\Gamma(V)\epsilon_*\) for a fixed pure spinor \(\epsilon_*\). The following direct argument proves just the needed classification.

Choose a nonzero pure spinor of \(L\) as the vacuum \(1\). Its annihilator supplies five annihilation operators; a dual isotropic complement \(U\) supplies five creation operators. Their Clifford relations give the basis of 32 creation monomials applied to the vacuum: the five commuting creation-then-annihilation idempotents distinguish the monomials, and complementary annihilations verify that each is nonzero. The remaining anisotropic unit vector acts as exterior parity, after choosing its sign on the vacuum. Thus in this basis
\[
\Gamma(u,\phi,b)=u\wedge+\iota_\phi+b(-1)^{\deg},\qquad u\in U,\ \phi\in U^*.
\]
A pure spinor normalized to degree-zero coefficient 1 can be written \(1+v+B+\rho_3+\rho_4+\rho_5\). Its annihilator projects isomorphically to the five \(\phi\) coordinates: an annihilator vector with \(\phi=0\) first has \(b=0\) by degree zero, then \(u=0\) by degree one. For each \(\phi\), the first equations give \(b=-\phi(v)\), \(u=-\iota_\phi B+bv\). The degree-two and degree-three equations then give \(\rho_3=B\wedge v\) and \(\rho_4=B\wedge B/2\). Apply these to every line \(1+t s\) in \(L\), with \(s\) having no scalar term. Comparing degree one and degree two in \(t\) shows that all \(\rho_3,\rho_4\) on such a line vanish, and \(B\wedge v=B\wedge B=0\). The degree-four annihilation equation now makes \(\rho_5=0\) too. Consequently \(L=\langle1\rangle\oplus H\), where \(H\subset U\oplus\Lambda^2 U\) has dimension five and each \((v,B)\in H\) has decomposable or zero \(B\), with \(B\wedge v=0\).

Let \(D\) be the projection of \(H\) to bivectors. A linear space of decomposable bivectors either has a common factor line \(\langle a\rangle\), or its planes are all contained in a fixed three-dimensional space. Indeed two distinct planes intersect in a line, since the wedge of the two bivectors is zero. A third plane missing that common line must intersect both in distinct lines and lies in their three-dimensional span. A plane through the common line but outside the span would then miss the third, which is impossible. This also covers a one-dimensional \(D\) by taking any line in its plane.

For a generic null \((u,\phi,b)\), annihilation of a spinor in \(L\) requires \(u\wedge B=0\) in exterior degree three. If \(D\ne0\) and all its planes lie in a proper subspace of \(U\), a generic \(u\) therefore has \(B=0\). Exterior degree two then requires \(v\) proportional to \(u\); since the vector-only part of \(H\) is proper, this gives \(v=0\) for generic \(u\). No nonzero scalar spinor is annihilated there. The projection of null \((u,\phi,b)\) onto \(u\) is dominant, so this would contradict the required incidence. If \(D=0\), \(L=\langle1\rangle\oplus U=\Gamma(V)1\). The only other possibility is \(D=a\wedge U\) of dimension four. The vector-only part of \(H\) is one-dimensional and contained in every plane of \(D\), hence equals \(\langle a\rangle\). The induced linear map \(U/\langle a\rangle\to U/\langle a\rangle\) sends each \(z\bmod a\) to a multiple of itself, by \((a\wedge z)\wedge v=0\); it is a scalar \(\lambda\). Therefore
\[
H=\{(\alpha a+\lambda z,a\wedge z):\alpha\in\mathbb C,\ z\in U\},\qquad L=\Gamma(V)(-\lambda+a).
\]
The last spinor is pure: for any scalar \(\alpha\) the annihilator equations of \(\alpha+a\) have dimension five. For \(\alpha\ne0\) they are \(u=(b/\alpha)a\), \(\phi(a)+b\alpha=0\); for \(\alpha=0\) they are \(b=0,\ u\in\langle a\rangle,\ \phi(a)=0\).

In a Fock basis around \(\epsilon_*\), \(\Gamma(V)\epsilon_*=\langle1\rangle\oplus U\). For generic null \(x\), its intersection with \(\ker\Gamma(x)\) is one-dimensional: the degree-two equation makes the vector part proportional to \(u\), and then degree one fixes the scalar part. This line is generated by the literal linear vector \(\Gamma(x)\epsilon_*\). Its entries have no common nonunit factor, since they span six independent linear forms (the five creation coordinates and the parity coordinate). Work over the algebraic closure; the [same factorial quadric argument](physical-fk-corrected-line-cubic-corank-one-20261119.md) holds there. Every central component of \(Z\) is thus a polynomial multiple of the primitive \(\Gamma(x)\epsilon_*\), and homogeneity makes the multiplier linear. Write \(Z=f(x)\Gamma(x)\epsilon_*\). From \(CZ=0\) follows \(Cf=0\) in \(A\), producing a nonzero degree-one Hessian syzygy. This is incompatible with an exceptional cubic, which has \(K_1=0\).

Thus an exception needs \(m\ge7\) and in particular \(\dim K_2\ge7\). The scalar **\(3025\times715\)** map \(C:A_2^{11}\to A_3^{11}\) now gives a sufficient no-Rarita test even for higher corank: a modular rank at least **709** proves in characteristic zero that \(\dim K_2\le6\).

The remaining cases with minimal spin span \(m=7\) or \(8\) are also constrained: its pure-spinor locus must have projective dimension at least five. In eleven dimensions a spinor annihilated by a three-dimensional isotropic subspace is already pure. Adapt the Fock pairs to that subspace; the spinor lives in the exterior algebra on the two remaining creation slots. Toggles by invertible Clifford sums of a creator and its paired annihilator allow a nonzero scalar term without changing annihilator dimension. In those two slots a normalized spinor \(1+v+B\) is automatically pure: the formulas for \(u,b\) above solve every equation for each residual \(\phi\), since \(B\wedge v=0\) in dimension two. The three original annihilators plus these two prove purity. Thus every nonpure spinor has annihilator dimension at most two. Its incidence over \(\mathbb P(L)\) has dimension at most \(m\), smaller than nine for \(m=7,8\); the pure locus must furnish the dominating component and hence have dimension at least \(9-4=5\). This does not yet classify those cases.

## Exact GPU-ready folded Euler test

A complementary test avoids constructing any syzygy basis. Choose the literal time coordinate \(x_0\) with \(q=-x_0^2+\sum_{a>0}x_a^2\). Subtract the unique gradient pair setting \(Y(e_0)=0\), possible because \(\Gamma_0^2=-I\). The \(x_0^2\) term of the first equation also forces \(\psi(e_0)=0\). Put \(y=(x_a)_{a>0}\), \(C=C_0x_0+C_s(y)\), \(\Gamma=\Gamma_0x_0+\Gamma_s(y)\) and \(B(y)=\Gamma_0Y(y)\). The \(x_0y\) coefficients give \(\psi(y)=-C_0B(y)\). The remaining metric equations are exactly
\[
\big(C_s(y)+C_0\Gamma_0\Gamma_s(y)\big)B(y)=0.
\]
Conversely this equation and the reconstructed \(\psi,Y\) verify the original identity. It leaves **3,520** columns instead of the original **7,744**, with the actual ordinary curl and Euler readouts appended to the same columns. For example, full column rank of the metric-plus-Euler stack at a good prime proves absence of non-gradient pairs over characteristic zero. An equal but deficient pair of modular ranks for the Euler and Euler-plus-curl stacks does **not** prove absence of characteristic-zero curvature. A separate characteristic-zero rank upper bound or exact residual witness is needed there.

The [compiler](../scripts/fk/seal_corrected_line_cubic_syzygies.py) stages the scalar degree-one, scalar degree-two, folded metric, Euler, and curl tests using the literal signed Clifford fixture. Its optional `--cubic` input stages another invariant tensor in sorted-triple coefficient order and adds the full-catalecticant check. The only content of the folded test is ordinary target equations. An actual corrected-line lift would still require the unchanged descendant, the literal source image and every other physical residual.

## Verified controls

The [GPU seal and all 25 replay operands](../results/fk_eq40_20261031/physical-fk-corrected-line-cubic-syzygies-20261119/) reproduce the independent literal metric results on five tensors:

| Cubic | Upper bound on \(\dim K_2\) | Exact folded metric kernel | Exact folded metric-plus-Euler kernel |
|---|---:|---:|---:|
| Dense control | 0 | 0 | 0 |
| Corank-one control | 11 | 32 | 0 |
| Seven-plus-four split | 6 | 0 | 0 |
| Six-plus-three with peripheral terms | 6 | 0 | 0 |
| Six-plus-five split | 1 | 0 | 0 |

Kernel dimensions in the last two columns are modulo actual simultaneous gradient pairs. In the corank-one control, 32 independently constructed integer directions give the metric upper bound and are killed by the Euler rows. All Euler stacks have a full-column minor over \(\mathbb F_{257}\), so their characteristic-zero kernels are zero. The first column of bounds is used only as an upper bound; the seven-direction criterion now suffices to exclude the two six-direction cases independently of the folded Euler rank. The explicit-cubic mode reproduces all five signed operands for the seven-plus-four tensor and adds its catalecticant test.

## Scope

The result narrows the exceptional cubic-origin part of the physical survivor problem. It does not exclude nonfree higher-corank kernels, arbitrary nonuniform coefficient modules, or the already verified top four-form fields. It provides neither the missing source gauge arrow nor the outstanding cubic columns of the decisive calculation.
