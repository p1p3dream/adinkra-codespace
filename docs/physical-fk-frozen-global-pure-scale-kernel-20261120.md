# Global polynomial joint kernel on all mass-shell thickenings

20 November 2026. The fixed corrected 77-column comparison with arbitrary independent scale now has an exact global polynomial kernel on every \(p^2\)-power thickening, including its vertex. The trace coefficients give zero frame operators. The remaining scale is a last-normal-layer multiplier in an explicit radical-annihilator module. Its matter curvature is zero, and Einstein eliminates its conformal metric contribution. No nonzero physical operator survives this fixed comparison.

## Extend scalar factorization across the vertex

Write \(S=k[p_0,\ldots,p_{10}]\), \(q=p^2\), \(R=S/(q)\), \(R_n=S/(q^n)\), and use regular Weyl PBW coefficients. The [exact normal-line result](physical-fk-frozen-pure-scale-descendant-normal-20261120.md) applies at each nonzero null momentum. In the fixed frame basis used there, its four trace coefficients are annihilated by \(q\), every other coefficient is zero, and the trace columns themselves carry \(q\). These statements extend as polynomial identities over \(R_n\). To see this, test first on the reduced smooth orbit and divide the identified factors by \(q\) in \(S\); iterating at the same normal lines proves divisibility by the requisite power. The reduced quadric is irreducible, so testing the smooth orbit is sufficient at each step. In particular the entire frame is zero over \(R_n\).

Let the scale row be \(B\) and the scalar source map be \(L(\Phi)=\sum_a D_a\Phi_a\). On the punctured \(R_n\) base, \(B\) vanishes on the ordinary scalar-preserving gauge image: its conformal response on that image would otherwise have a nonzero transverse diagonal. This image is the kernel of \(L\) there. The [literal source resolution](physical-fk-scalar-source-origin-20261119.md) provides \(L G_1(u_j)=p_j\), so \(G_1(u_j)/p_j\) splits \(L\) on the \(j\)-th momentum chart. Thus there is a unique factorization \(B=T L\) on each chart. Uniqueness glues these same \(T\) coefficients on overlaps. The hypersurface \(R_n\) has momentum depth ten. Consequently its free PBW coefficients have the same regular sections across the full and punctured base, so \(T\) is polynomial over \(R_n\). There is no inverse momentum in the resulting operator.

This argument does not assume that the specialized free form gauges exhaust \(\ker L\) at the vertex. Indeed, those source gauges have their known vertex defect. The factorization \(B=T L\) shows that the full joint solution kills that defect as well. Conversely a row of that form vanishes on every declared scalar-preserving source gauge.

## Explicit reduced multiplier and exact global kernel

Use the constant Cartesian spinor conventions with \(P(p)=\sum_i p_i\Gamma^i\). In those conventions the pinned raw bracket, with its common imaginary factor removed, is \(-\Gamma^0 P(p)\). The integer replay checks all 11,264 cells of this identity. Thus the radical of the charge bracket off the vertex is \(\operatorname{im}P=\ker P\) on \(R\). In the Weyl PBW basis the reduced multiplier module is explicitly
\[
\mathcal I=\left\{f\in R\otimes\Lambda^\bullet k^{32}:
        (P(p)x)\wedge f=0\text{ for all }x\in k^{32}\right\}.
\]
This uses only 32 fixed wedge tests. A radical charge has no contraction term in Weyl multiplication, so this is exactly the annihilator of all radical charges on the punctured cone. There it is the top radical sector. At the vertex the same description is polynomial: both the scale descendant and wedge tests are maps between free coefficient modules over the domain \(R\), so an identity holding off the vertex holds everywhere.

On \(R_n\) the local pure-scale theorem gives \(qT=0\). The same polynomial normal-line argument gives this globally. In the free ambient PBW module, multiplication by \(q^{n-1}\) identifies \(R\)-coefficients with \(\operatorname{Ann}_{R_n}(q)\). On this submodule the actual descendant reduces to the exact-shell one. Therefore the global scale is precisely
\[
                     B=q^{n-1}\mathcal I\,L,
\]
where the multiplication denotes that canonical last-layer embedding. Together with the four trace coefficient directions \(q^{n-1}R\), this is the entire joint kernel of ordinary scalar-preserving descent and unchanged descendant. The four directions are zero as operators. Every displayed scale has zero matter curvature, and the local unit conformal Einstein test, followed by polynomial extension, makes its metric contribution zero whenever Einstein is appended.

## Exact exterior ranks and lowest-order multiplier slots

Let \(\mathcal R\) be the rank-16 radical bundle off the vertex. In PBW degree \(d\ge16\), wedging with a radical volume identifies the annihilator with \(\det\mathcal R\otimes\Lambda^{d-16}(k^{32}/\mathcal R)\) on that open set. Its rank is \(\binom{16}{d-16}\), and it is zero below degree 16. These ranks sum to 65,536.

- **PBW degree 32:** The full exterior volume generates a copy of \(R\), starting in momentum degree zero.
- **PBW degree 31:** Pairing with exterior volume turns the condition into \(P^{\mathsf T}\ell=0\). Matrix factorization gives \(\ker_R P^{\mathsf T}=\operatorname{im}_R P^{\mathsf T}\): lift a kernel column to \(S\), write \(P^{\mathsf T}\ell=qv\), apply \(P^{\mathsf T}\), then cancel in \(S\). Its 32 homogeneous degree-one columns generate this sector. The exact degree-one recurrence gives momentum Hilbert series \(32t/(1-t)^{10}\).
- **PBW degree 16:** There is a single polynomial radical volume generator \(\omega(p)\) of momentum degree eight, and this sector is \(R\omega\). Fix a nonzero volume at the reference null covector. The stabilizer of this covector has transverse spin group and unipotent radical, both acting with determinant one on the radical spinor block. Thus the volume transports uniquely to a regular equivariant section on the nonzero orbit. Equivalently, on each null chart use the regular spin transport after adjoining a unit square root of its momentum chart form; the transported volume is independent of the square-root sign and of the stabilizer correction. These local volumes glue. Under the boost sending \(p_*\) to \(a^2p_*\), each radical spinor column scales by \(a\), so \(\omega\) scales by \(a^{16}\), giving degree eight. Regular extension across the vertex follows from the depth of \(R\) in the ambient spin exterior bundle. Any other polynomial section is a multiple of this basis volume off the vertex, and its scalar multiplier likewise extends across the vertex. The degree is therefore minimal and the momentum Hilbert series is \(t^8(1-t^2)/(1-t)^{11}\).

The [replay](../scripts/fk/seal_frozen_global_pure_scale_kernel.py) checks the bracket identity, \(P^2=q\), the complementary radical projectors and the boost normalization; it authenticates the exact smooth-normal source and scale results used in the global proof. [Receipt](../results/fk_eq40_20261031/physical-fk-frozen-global-pure-scale-kernel-20261120/sealed.json).

This is a classification for polynomial powers of the mass-shell equation. It does not extend the no-survivor conclusion to arbitrary nonuniform origin quotients, construct the missing independent frozen \(K\), or turn the canonical axis-retaining cubic diagnostic into a physical exclusion.
