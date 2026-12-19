# Four-form bottom: an ordinary generator and a test before selected-copy membership

The bare Cartan-ideal covariant F0 from the feasibility review fails equation closure. This note instead starts with a closed ordinary equation. It uses the ordinary Maxwell component complex; no conclusion about membership in the 117 copy is made.

## Ordinary polynomial calculation

Work over the momentum polynomial ring R in eleven variables in characteristic zero, with nondegenerate metric used to move indices. Write i for contraction by momentum, e for exterior multiplication by the metric dual of momentum, and q=p^2. Then i^2=e^2=0, ie+ei=q. In degree four the ordinary three-form equation module, up to the archived nonzero normalization of the Euler arrow, is

    M = ker(i : R tensor Lambda^3 -> R tensor Lambda^2) / (ie)(R tensor Lambda^3).

The momentum coordinates form a regular sequence, so the contraction Koszul complex is exact in positive exterior degree. Thus i maps R tensor Lambda^4 onto the numerator. Its inverse image of the Euler boundaries is exactly i(R tensor Lambda^5) + e(R tensor Lambda^3): if i v=ie a, v-e a is in ker i and hence in im i. This gives an explicit presentation of M. Both relation maps are linear in momentum. Consequently M/mM = Lambda^4(11), dimension 330, at m=(p). Also q i v= ie(i v), so M is a module on the cone. In contrast the separately specialized ordinary degree-four *three-form* cohomology at p=0 is Lambda^3(11), dimension 165; both specialized differential arrows vanish. The natural map from the 330-dimensional fibre to the 165-dimensional specialized cohomology is zero, since its generator representative is i_p v. This is an explicit base-change failure in the ordinary three-form block, not a computation of the 117 complex.

In particular a canonical ordinary cycle on input v in Lambda^4 is z(p,v)=i_p v. Its Noether identity i_p z=0 is exact on all momenta. At null k, take v=ell wedge u with <k,ell>=1 and u transverse. Then z(k,v)=u, nonzero even modulo the null Euler image: ie=-ei at k, so that image has a k-flat exterior factor, whereas the transverse projection of u is nonzero.

For a non-null p the stabilizer sees Lambda^4 as 210+120 and Lambda^3 as 120+45, with the 120 common once. The metric equation sector Sym^2(11) has neither 210 nor 120; the gravitino sector has opposite central parity. On the generic norm fibre the only ordinary equivariant four-form equation map is therefore proportional to i_p. The proportionality is an invariant rational scalar in q. If the map is regular near the entire null cone, that scalar is regular at q=0, since i_k(ell wedge u) is nonzero. These assertions concern the ordinary component equation module and do not, without an equivariant comparison, prove uniqueness of a prescribed Cartan lift.

## The next cochain test

Let Phi be the archived finite polynomial comparison to the gravitational pure-spinor complex A, and pi:A->B its Cartan quotient with ideal I. The literal family Z(p,v)=Phi(p)(i_p v) is closed by the chain identity. Its ordinary null cohomology is nonzero on the above input. A necessary and sufficient condition for this class to admit an I-valued closed representative over the chosen regular base is that pi Z admit a regular primitive w in B. Indeed lift w coefficientwise and subtract Q(w-lift) from Z. This implication only gives an ambient ideal lift, NOT membership in the generic equation copy; obtaining an equivariant representative also requires the comparison/linearization to be bound.

There is a first-order obstruction at the momentum origin that uses no generic annihilator. In B write Q(p)=Q0-t(p), where t(p) is the linear momentum term in the archived sign convention. Modulo m^2 the required primitive has constant and linear parts w0,w1 satisfying

    Q0 w0=0,  Q0 w1 - t(p) w0 = pi Phi(0)(i_p v).

It is essential to allow w0 to be any closed cochain of degree three, not merely a chosen primitive or a coboundary. In cohomology, the obstruction is the class of the linear right-hand side modulo the image of [w0] -> [-t(p) w0], simultaneously in all eleven momentum components for each source input. Vanishing only passes the first-order test; it does not prove higher-order regularity or that the ideal lift lies in D_eta U_eta. If equivariance of the comparison on cohomology has not been established, a failure is reported for this normalized candidate only. No primitive solve is claimed here.
