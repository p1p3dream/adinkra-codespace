# The fixed 77-column physical operator on every graded cubic jet

20 November 2026. Let \(B\) be **any standard graded quotient of the eleven-momentum polynomial ring with \(\mathfrak m^4=0\)**, over characteristic zero. The fixed 77 frame family with arbitrary independent scale, ordinary Euler, the unchanged matter descendant, and both actual uncurled gravity laws has **zero parity-preserving curvature**. There is no hypothesis on the Hilbert function, number of linear momentum relations, or number of socle generators.

Even allowing both parities, the only rings with curvature are the previously classified **exceptional full-catalecticant cubic quotients themselves**, up to scalar extension and orthogonal transport. On them the image has dimension exactly **3,840**, all four-form and all at top PBW exterior degree. A larger ring with an exceptional cubic quotient need not lift the exception: in fact it cannot unless it is that quotient. This is a statement about operators on all inputs, not fields obtained after restricting those inputs.

## Detect a coefficient through a perfect graded quotient

For each nonzero \(\lambda\in B_t^*\), \(0\le t\le3\), extend it by zero on the other grades. Define
\[
 I_\lambda=\{b\in B:\lambda(bc)=0\text{ for all }c\in B\}.
\]
This is a homogeneous ideal. The quotient \(C_\lambda=B/I_\lambda\) has socle degree \(t\), one-dimensional top grade, and perfect pairings \((C_\lambda)_i\otimes(C_\lambda)_{t-i}\to (C_\lambda)_t\). Reduction preserves every operator identity and every actual gauge-image membership by reducing its gauge parameter. This does not require exactness of the gauge complex after quotienting. PBW is free over the central momentum ring, so \(\lambda\) detects each degree-\(t\) coefficient separately, even when the full ring has lower socle terms.

## Socle degrees zero, one and two

All curls vanish when \(t=0\). For \(t=1,2\), put \(b=t-1\). The frame starts at momentum order two and does not enter the curvature. When \(t=2\), Einstein forces the degree-zero scale to vanish: the frame Einstein term has order four, and the conformal Einstein equation gives \(p_i p_j s=0\) after taking its trace. Some quadratic product in \(C_\lambda\) is nonzero. Thus all potentials start at degree \(b\), and the metric curl already vanishes by degree.

In the degree-\(b\) reverse uncurled equation the connection and flux have higher momentum order. Therefore the exterior insertions of \(\psi_b\) vanish modulo the actual spinor gradient image. The wedge and contraction identity gives \(\psi_{b,d}\in\operatorname{im}(p\epsilon)\) for \(d<32\). In exterior degrees 30 and 31 the degree-\(b\) first uncurled law then reduces to the conformal metric derivative modulo actual metric gradients. The only conformal gradient in that momentum grade is zero:

- At \(b=0\) no gradient has a constant-momentum coefficient.
- At \(b=1\), apply any linear functional \(\mu\) on the momentum-degree-one coefficient space. A metric gradient becomes \(a\odot \xi\), with \(a_i=\mu(p_i)\), of rank at most two. A nonzero conformal metric has rank eleven. Thus the scale profile has zero \(\mu\)-value for every \(\mu\).

It follows that \(s_{b,29}=s_{b,30}=0\). A top exterior gravitino in the critical band would have to come from the former, and a top exterior four-form curl from the latter. The lower gravitino symbols are gradients, so Rarita curvature is zero. The descendant makes any four-form curl top exterior, since it lies in the momentum socle. This proves zero curvature for both parities on every such quotient.

## Cubic quotients with fewer than eleven momentum generators

For \(t=3\), the critical band is momentum degree two. The [mixed cubic proof](physical-fk-corrected-77-mixed-cubic-origin-20261120.md) through the isolation of \(s_{2,29}\) and \(s_{2,30}\) uses the perfect pairing, but not the dimension of the degree-one space. Both symbols must belong to actual quadratic conformal gradient profiles. Factor the cubic pairing through the eleven-dimensional original momentum generator space \(V\), writing
\[
 c(x,y,z)=\lambda(p(x)p(y)p(z)).
\]
This tensor can have a first-slot radical because \(p:V\to(C_\lambda)_1\) need not be injective.

If a nonzero quadratic conformal profile exists in \(C_\lambda\), its effective covector \(\ell\) is nonzero by perfectness. Lift the linear momentum gauge parameter to a matrix \(X\) on \(V\). Symmetrizing its metric-gradient equation in the three slots gives
\[
 2 c(Xy,z,w)=g(y,z)\ell(w)+g(y,w)\ell(z)-g(z,w)\ell(y).
\]
The right hand side is injective as a linear function of \(y\): its trace is \(-9\ell(y)\), after which \(g(y,-)\odot\ell=0\) forces \(y=0\). Consequently \(X\) is invertible and \(c\) has trivial first-slot radical. Thus the conformal profile can occur only if all eleven momenta are independent in the quotient, precisely the full-catalecticant case already classified. All reductions have zero Riemann and Rarita and can have four-form curvature only in top exterior degree on exceptional cubic quotients. This proves the parity-preserving conclusion for \(B\), and eliminates all curvature in momentum degrees less than three without assuming parity.

## A multidimensional cubic cap cannot support the unrestricted exception

Identify a cubic with its homogeneous polynomial \(F(x)=c(x,x,x)\), let \(Q(x)=g(x,x)\), and let \(\Delta\) be the metric Laplacian. In orthogonal coordinates, the exceptional polynomial from the conformal profile theorem is, up to a nonzero scalar,
\[
 T(\ell^3),\qquad T(F)=4F-\tfrac12 Q\,\Delta F,\qquad g^{-1}(\ell,\ell)\ne0.
\]
In fact \(T(\ell^3)=4\ell(x)^3-3g^{-1}(\ell,\ell)Q(x)\ell(x)\). On cubics \(A=Q\Delta\) satisfies \(A^2=26A\), hence \((8I-A)(18I-A)=144I\) and \(T\) is invertible.

The cone of pure cubes is closed over an algebraic closure and contains no two-dimensional linear subspace. The sum of cubes of two independent linear forms is not a cube, as is seen by comparing the mixed monomials on their two coordinates. The cone remains closed and contains no such subspace after applying \(T\).

The map \(B_3^*\to\operatorname{Sym}^3 V^*\) sending \(\lambda\) to its cubic is injective since triple products span \(B_3\). If \(\dim B_3>1\), a dense open set of its functionals therefore lies outside the transformed cone, so those reductions have zero four-form. The projection of any fixed degree-three four-form coefficient is linear in \(\lambda\); vanishing on that dense open set proves it is zero for all \(\lambda\). This eliminates a curvature supported only on exceptional reductions.

## A hidden quadratic socle cannot lift the exception

It remains to consider \(\dim B_3=1\) with an exceptional cubic. Its full catalecticant forces \(B_1\) to have dimension eleven, and its perfect quotient detects every nonzero degree-one coefficient. In \(B\) itself the conformal Einstein equation therefore makes the scale start in degree two: products \(B_1B_1\) detect degree one after pairing with \(\lambda\). The reverse and first uncurled arguments in degree two work in \(B\), regardless of any extra quadratic socle. Any nonzero four-form operator would require a degree-two conformal profile with nonzero effective covector.

The associated matrix \(X\) of that profile is unique, because the pulled-back cubic has trivial first-slot radical. Its normal form is \(x\,\operatorname{diag}(1,-1,\ldots,-1)\) with \(x\ne0\) in an orthogonal basis adapted to \(\ell\), just as in the perfect quotient. But now the gradient equation holds already in \(B_2\). It forces all distinct transverse products \(p_i p_j\) to vanish, and all squares \(p_i^2\) to be multiples of the conformal profile. Only the ten products \(p_0p_i\) are unrestricted. Therefore \(\dim B_2\le11\), and the perfect quotient already has degree-two dimension eleven. There is no extra quadratic socle, and \(B\) is the exceptional quotient itself. The prior pure-scale witness supplies the full 3,840-dimensional image there.

The [exact replay](../scripts/fk/seal_corrected_77_all_graded_cubic_jets.py) reuses the literal PBW controls, verifies the invertible cubic transformation, and checks actual conformal gradient systems on the exceptional ring, a ring with the same cubic but all 66 quadratic products retained, and the degenerate one-momentum quotient. This closes the graded \(\mathfrak m^4=0\) operator test. It does not assume that the argument passes to filtered non-graded quotients or higher jets, and does not construct the independent frozen \(K\).

The [filtered continuation](physical-fk-corrected-77-filtered-cubic-jets-20261120.md) removes the grading hypothesis.

[Exact coefficient-control receipt](../results/fk_eq40_20261031/physical-fk-corrected-77-all-graded-cubic-jets-20261120/sealed.json).
