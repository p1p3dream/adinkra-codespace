# The global selected null target equals the ordinary Euler curvature module

19 November 2026. On the full exact polynomial mass shell, the coefficient of the **top PBW exterior word** in the three ordinary curvatures identifies the selected physical superfield target with the ordinary polynomial Einstein, Maxwell and Rarita curvature module. The identification is central-linear and Lorentz-equivariant. It does not lift the independent target gauges to the frozen source. The remaining source-image defect is an ordinary polynomial curvature quotient killed by \(\mathfrak m^8\).

## Exact top-volume readout on the nonzero null orbit

The selected target uses ordinary Euler, the unchanged matter descendant and the extra metric selector, without a hook-zero constraint. At a nonzero null momentum all selected curvatures are in the radical exterior socle. On the regular active matrix algebra their values are the tensor of the independent normalized left component vectors with a common right-state covector. Extracting the coefficient of the active volume word uses the trace pairing with that word. It is invertible on active Fock space and acts by a constant phase on each chirality. Combining it with the radical volume gives the genuine degree-32 PBW coefficient, not a chart-dependent projection to a gauge representative.

The [direct-action GPU seal](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-top-volume-readout-20261119/sealed.json) uses the actual exact normalized Fock vectors in the three ordinary curvature sectors. It obtains ranks **44, 84 and 128** separately and **256** jointly. Removing the Einstein, four-form or Rarita readout drops the joint rank to **212, 172 or 128**, respectively. The joint modular full rank proves the same rank in characteristic zero. The exact independent ordinary Euler module has rank 256 at the reference fibre, so the map is a fibre isomorphism. Lorentz covariance transports it to every nonzero null momentum: the exterior volume of the 32-dimensional spin representation is invariant.

## Extend the isomorphism through the vertex

Let \(R=k[p_0,\ldots,p_{10}]/(p^2)\), let \(\mathcal T\) be the selected superfield curvature module, and let \(\mathcal U\) be the independent ordinary polynomial Euler curvature module with algebraic and differential Bianchi identities. The coefficient map \(J:\mathcal T\to\mathcal U\) is polynomial. It takes values in \(\mathcal U\) because the ordinary Euler and Bianchi maps involve only the central momenta and fixed coefficient tensors, so they commute with extraction of the top exterior coefficient in the ordered Weyl PBW basis.

Both modules are kernels of polynomial maps between finite free modules over the normal null quadric. Such a kernel is reflexive: it is torsion-free, and at primes of height at least two the depth lemma gives depth at least two since its ambient module is free and its image quotient is torsion-free. The same equations have constant rank on the nonzero null orbit by covariance, so their kernel sheaves there are the fibre kernels already compared. The prototype fibre isomorphism therefore gives an isomorphism on the punctured cone. Its inverse extends uniquely across the codimension-ten vertex by reflexivity:
\[
                     J:\mathcal T\xrightarrow{\ \simeq\ }\mathcal U.
\]
This is an isomorphism of polynomial **modules over the exact shell**, not a claim that every nonflat base change, including the numerical zero-momentum fibre, preserves these equation kernels. It is not a right-PBW section into the original frozen source.

## A smaller exact vertex problem

By this identification the only remaining global source-image question on the exact shell is
\[
                   \mathcal U/JF_{\rm ord}(C).
\]
It is supported at the vertex and is annihilated by the [eighth-power bound](physical-fk-frozen-null-high-active-lift-bound-20261119.md). To compare two sections that already solve the selected equations it is enough to compare 2,882 scalar coefficient slots: 1,144 Einstein Weyl slots, 330 four-form slots, and 1,408 gamma-traceless spinor two-form slots. For the last count, the ordinary Rarita Euler row is equivalent to vanishing of the Clifford trace \(T\) on the curl. In the convention where the row is \(WT^2-2T\), applying \(T\) gives \(9T^2=0\), then \(T=0\). The trace onto spinor one-forms is surjective because \(TW\) is invertible there. None of these reductions asserts that matching top coefficients alone proves an arbitrary source solves the full superfield equations.

The three-sector readout gives another route to the same eighth-power pole bound. The top spin exterior word has no inverse chart pole. Reference curvature coordinates of the form \(p_*\wedge A^\perp\), \(p_*\wedge\psi^\perp\) and the double \(p_*\) metric curl have inverse pole bounds \(t^{-2},t^{-3},t^{-4}\), respectively. For the metric each antisymmetric pair can use the single \(a^{-1}=t^{-2}\) vector row at most once. Combining the worst input pole \(t^{-4}\) with the verified forward bound \(t^{-12}\) again gives \(a^{-8}\).

This establishes the global **on-shell target** and reduces the residual vertex image computation. It neither proves the vertex defect vanishes nor constructs the missing ordinary off-shell \(K\).

The [ordinary generator theorem](physical-fk-frozen-null-ordinary-generators-20261119.md) determines the smallest homogeneous target generators explicitly: dimensions 330, 1,408 and 1,144 in degrees 2, 3 and 4. Global equality of the frozen image with the selected target is equivalent to lifting one nonzero pure generator from each representation.
