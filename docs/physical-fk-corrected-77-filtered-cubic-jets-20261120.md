# The fixed 77-column operator on arbitrary cubic origin jets

20 November 2026. Let \(B\) be **any local coefficient ring quotient of the eleven-momentum polynomial ring with \(\mathfrak m^4=0\)** over characteristic zero. No grading of \(B\) or homogeneity of its defining relations is assumed. With ordinary Euler, the unchanged matter descendant, and both actual uncurled gravity laws, the fixed 77 frame family plus arbitrary independent scale has **zero parity-preserving curvature**. With both parities allowed, the only exception is when the associated graded ring, with its marked momentum generators, is the original exceptional cubic up to scalar extension and orthogonal transport. Every filtered realization of that case has exactly **3,840** four-form operator directions, all in the cubic momentum socle and in top PBW exterior degree. There is no Riemann or Rarita curvature.

## Reduction to local rings with a one-dimensional socle

Given any nonzero linear functional \(\lambda\) on \(B\), take \(C=B/I_\lambda\) with
\[
 I_\lambda=\{b:\lambda(bc)=0\ \text{for all }c\in B\}.
\]
This ideal need not be homogeneous. The product pairing induced by \(\lambda\) is nondegenerate on \(C\). Its socle has dimension one: if a socle element is killed by \(\lambda\) it pairs to zero with every element of \(C\), as \(\mathfrak m\) already kills it. The one-dimensional socle is the last nonzero power of \(\mathfrak m\). Actual gauge memberships descend to \(C\), simply by reducing each parameter. If every such reduction kills a particular curvature coefficient then every \(\lambda\) evaluates the coefficient to zero, so it is zero in \(B\).

We use the same literal momentum and PBW degrees as in the [mixed cubic proof](physical-fk-corrected-77-mixed-cubic-origin-20261120.md). In particular the frame starts at momentum order two, while the scale metric is exactly conformal and the leading scale operators for \(\psi\) and \(A_3\) add three and two PBW labels, respectively. Normal ordering or an explicit momentum in either readout uses an extra momentum and adds fewer PBW labels.

## Strictness of the two gradients in the band needed here

For a nonzero degree-one momentum space, a gradient \(p\,\epsilon\) of momentum order at least two cannot have a nonzero constant parameter: its leading band would include a nonzero \(p_i\) times that parameter. The metric gradient \(p\odot\xi\) has the same property. Apply a functional to its degree-one band which sends the momentum vector to a nonzero covector \(a\). Then \(a\odot\xi_0=0\) requires \(\xi_0=0\). These statements apply PBW coefficient by coefficient. Thus at momentum orders one and two the leading bands of actual gradients are the literal gradients on the associated graded ring. No strictness assumption at higher orders or for the whole gauge complex is used.

If the last nonzero momentum order of \(C\) is zero, all curls vanish. For last order one or two the argument for the [graded low jets](physical-fk-corrected-77-all-graded-cubic-jets-20261120.md#socle-degrees-zero-one-and-two) works in the filtration. Its critical bands have orders zero and one, respectively. In the latter case \(\mathfrak m^2s=0\) forces every scale coefficient to have zero constant term. Connection and flux lie strictly above the critical band, and there is no nonzero conformal gradient at order zero or one. All curvatures vanish without parity in these cases.

## The filtered Gorenstein cubic

Now let the last order be three. Einstein still implies \(\mathfrak m^2s=0\), since the frame Einstein term starts at order four. Each coefficient of \(s\) is in \(\mathfrak m\), and each coefficient of \(p_i s\) is in the socle \(\mathfrak m^3\). This is stronger than a statement about the associated graded: every explicit momentum or PBW contraction in a scale potential lands in \(\mathfrak m^3\). Those terms make no contribution to a curvature. Also \(p h\) and both matter curls lie in \(\mathfrak m^3\), while Riemann is zero.

If the scale has a first-order band, first use the two uncurled laws at that band. The reverse law puts all \(\psi_{1,d}\) for \(d<32\) in the actual leading spinor-gradient image. The first law in exterior degrees 30 and 31 then forces \(s_{1,29}=s_{1,30}=0\), because there is no linear conformal gradient. The only possible top-exterior term \(\psi_{1,32}\) would use \(s_{1,29}\); hence it is zero as well. Subtract an actual spinor gradient lifting the first-order \(\psi\), supported in PBW degrees below 32. The resulting \(\psi'\) starts at order two. This adjustment does not change either uncurled equation modulo gradients, or any curvature.

The reverse law now has only exterior insertion on \(\psi'_2\) at order two. By gradient strictness, \(\psi'_{2,d}\) for \(d<32\) is a literal spinor gradient in the associated graded and can be lifted to an actual gradient up to a socle term. Its curl vanishes. In exterior degrees 30 and 31 of the first law the order-one metric derivative was already eliminated, and metric contractions of scale land in order three. We can thus use gradient strictness again to infer
\[
 s_{2,29},s_{2,30}\in L_2,
\]
coefficientwise, where \(L_2\) denotes the actual quadratic conformal profiles on \(\operatorname{gr}C\).

The pulled-back cubic tensor on the original eleven momenta is \(c(y,z,w)=\lambda(p(y)p(z)p(w))\). Its first-slot radical could be nonzero even though \(C\) itself has a nondegenerate ungraded product pairing. For \(b\in L_2\), put \(p(y)b=\ell(y)u\) in degree three, using a generator \(u\) of \(\mathfrak m^3\). If \(\ell=0\), its contributions to the two matter curls are zero. For \(\ell\ne0\), the three-slot gradient equation in the [graded analysis](physical-fk-corrected-77-all-graded-cubic-jets-20261120.md#cubic-quotients-with-fewer-than-eleven-momentum-generators) forces \(c\) to have full first catalecticant and to be exceptional. The nonzero effective \(\ell\)'s are confined to its unique nonnull line.

The remaining top \(\psi_{2,32}\) comes only from \(s_{2,29}\). Ordinary Rarita Euler at that effective nonnull direction kills its curl. The descendant now makes every \(G_4\) top exterior. Only \(s_{2,30}\) can supply it, with the same nonnull line, so parity-preserving \(G_4\) is zero.

## Classify the unrestricted filtered exception

For any \(B\), vanishing on the reductions with \(\lambda|_{\mathfrak m^3}=0\) puts every potentially nonzero four-form coefficient in \(\mathfrak m^3\). The cubic of a general reduction depends only on \(\lambda|_{\mathfrak m^3}\). If \(\dim\mathfrak m^3>1\), the [invertible cubic transform and pure-cube cone argument](physical-fk-corrected-77-all-graded-cubic-jets-20261120.md#a-multidimensional-cubic-cap-cannot-support-the-unrestricted-exception) again gives a dense open set of reductions with zero curvature. Since the evaluation of a socle coefficient is linear in the restricted functional, the coefficient is zero.

If \(\dim\mathfrak m^3=1\), a nonzero curl requires exceptional full catalecticant. In \(B\) itself this forces all eleven momentum generators to be independent at order one and forces \(s\in\mathfrak m^2\): a nonzero order-one coefficient of \(s\) has a nonzero triple pairing, contradicting \(\mathfrak m^2s=0\). The uncurled band-two reasoning now applies directly in \(B\). A quadratic profile with nonzero effective covector forces the same adapted diagonal gradient matrix as before. Its grade-two equations give \(\dim(\mathfrak m^2/\mathfrak m^3)\le11\), while full catalecticant gives the reverse inequality. Thus \(\operatorname{gr}B\) is exactly the exceptional cubic.

Conversely, take any \(B\) with that associated graded. The pairing of order one with order two into order three is perfect. In particular, every socle metric, spinor one-form and exterior three-form is an actual gradient, using parameters in \(\mathfrak m^2\). Lift the exceptional quadratic scale profile to \(b\in\mathfrak m^2\). Its conformal metric is gradient modulo \(\mathfrak m^3\), so the socle-gradient fact makes it an actual gradient. Apply the same degree-29 PBW multipliers composed with the scalar map as in the [exact exceptional witness](physical-fk-corrected-77-origin-scale-boundaries-20261120.md). The scale row starts at exterior degree 30 modulo the socle. Its gravitino is then entirely in the socle and is an actual gradient. Its three-form is top exterior modulo the socle. The reverse connection of the metric gradient is a spinor gradient, and the flux and the remaining three-form law terms are socle gradients. The descendant and ordinary Euler hold as in the graded witness. The four-form readout depends only on \(p_i b=\ell_i u\), which did not change. It attains all \(120\cdot32=3,840\) coefficient directions, matching the upper bound.

The [exact filtered replay](../scripts/fk/seal_corrected_77_filtered_cubic_jets.py) binds the base cubics and checks the pairing and explicit metric-gradient repair on a deformed momentum algebra with nonhomogeneous quadratic relations. This theorem does not cover higher-order jets or arbitrary noncyclic coefficient modules, or furnish a frozen \(K\).

[Exact coefficient-control receipt](../results/fk_eq40_20261031/physical-fk-corrected-77-filtered-cubic-jets-20261120/sealed.json).

The [arbitrary exact-shell continuation](physical-fk-corrected-77-arbitrary-exact-shell-20261120.md) has no jet-order bound once the whole coefficient module is annihilated by the momentum quadric. It also confines any arbitrary-base curvature to the first momentum socle.
