# A global polynomial graviton lift into a proper scalar constraint kernel

## Statement and normalization

Work over C in the bound 11D scalar-superfield and spinor-derivative
conventions. Let W be the certified 65-dimensional irreducible traceless
symmetric-tensor summand at theta degree16. Write iota:Sym^2_0(V)->W for
the Lorentz intertwiner normalized by iota(v_1 v_1)=h0, the saved highest
vector. This specifies an abstract tensor normalization, not an unverified
identification with the separately stored component metric field.

Use a weight basis v_i,v_-i,z of V, i=1,...,5, with invariant form
G(v_i,v_-j)=delta_ij, G(z,z)=2, and all other pairings zero. Identify the
quadratic invariant s with G(p,p), in the already bound convention s=t^2
on the chosen ray. Its zero-weight unit vector is e=z/sqrt(2). The choice
of its sign does not matter below. A tensor v w is evaluated at (p,p) as
G(v,p)G(w,p), extended linearly.

Put A=Omega(D)/256 and B=product_(m=1,3,5,7)(q(D)^2-m^2 s). Define

 M_plus/minus=q(q^2-4s)(q^2-16s)(q^2-36s)[4095 A +/-8B].

For every T in Sym^2_0(V), the following polynomial superfield obeys the
corresponding constraint identically at every momentum:

 U_plus/minus(T,p)=iota(T) +/-4730880 s^3 T(p,p) Theta32,
 M_plus/minus U_plus/minus=0.

In particular U(T,0)=iota(T): there is no momentum dressing of the leading
graviton datum, no inverse momentum, and no pole at the null cone.

This is a graviton-data embedding into a SUSY-invariant constraint kernel.
It is not a SUSY-equivariant map from a standalone graviton multiplet,
not a field-content selection, and not an irreducibility theorem.

## 1. Normalize the three already tested descendants

Choose the standard rational vector Chevalley action compatible with the
saved simple roots. For k<5,

 f_k v_k=v_(k+1), f_k v_-(k+1)=-v_-k.

For the short root,

 f_5 v_5=z, f_5 z=-2v_-5,
 e_5 z=2v_5, e_5 v_-5=-z.

The remaining long-root raising maps reverse the displayed lowering
arrows with the same respective signs. These preserve G and have the
B5 Cartan commutators. Their tensor-product action gives

 T0=v_1^2,
 T5=2 v_1 z,
 T10=2 z^2-4 v_5 v_-5,

after applying f1,f2,f3,f4,f5 twice, in that order. All three tensors are
traceless. Since iota intertwines the same Chevalley generators, they map
exactly to the saved h0,h5,h10, with no new fitted scale. Their evaluations
at e are respectively 0,0,4. Thus the observed ray correction 18923520
for h10 fixes the covariant coefficient to 18923520/4=4730880.

The normalization gate checks all 3025 vector matrix relations, metric
invariance, independent scatter/gather tensor lowering, symmetry and trace.
It exports the actual three tensor matrices and evaluates them on device.
A changed correction coefficient fails the normalization equality. This
small gate checks normalization, not billions of global operator entries.

## 2. Why three descendants suffice for all 65 data on this ray

The stabilizer of the non-null e is Spin(10). Write V=e-perp direct-sum Ce.
Under this stabilizer,

 Sym^2_0(V)=Sym^2_0(e-perp) + (e-perp)e + C,
 dimensions 54+10+1.

This follows directly by separating transverse, mixed and longitudinal
components of a symmetric tensor and imposing the single trace relation.
The three summands are irreducible complex Spin(10) representations.

T0 lies in the 54 and is nonzero; T5 lies in the 10 and is nonzero.
The functional T->T(e,e) vanishes on both those summands but equals 4
on T10. Consequently T10 has nonzero projection on the remaining scalar.
The Spin(10) span of the three tested tensors therefore is all 65.

At fixed e, M, iota and Theta32 are Spin(10)-equivariant, and T(e,e) is
invariant. The residual T->M U(T,e) is a linear intertwiner. The complete
ray receipt proves it vanishes on these three vectors in both branches.
Its kernel is Spin(10)-stable, so it vanishes on their entire span, all 65.
This is why this extension is stronger than checking three arbitrary
momentum evaluations without a representation-theoretic coverage proof.

## 3. Polynomial extension to all momenta

Theta32 is Lorentz invariant: the spin representation has determinant one
on the connected semisimple Spin group. The maps iota, q, Omega and the
quadratic form defining s have their bound Lorentz covariance. Therefore
U(T,p) and its residual M U are Lorentz-equivariant polynomial maps.

On p=t e, the proposed correction is t^8 times its value at e. The same
combined-degree argument as in the ray receipt proves the identity for
all t, not only t=1. Every complex non-null p is Lorentz-conjugate to some
t e. Equivariance and the all-65 ray identity give zero residual on the
entire non-null locus. Polynomial entries vanishing on this dense open
set vanish identically, including the null cone and origin. This proves
the global assertion without an inverse s or a patchwise gluing ansatz.

## 4. Nontriviality and limitations

At a non-null momentum, the prefactor kills all even q except +/-8;
A and B vanish on all odd q. In the two extreme states A has cross
entries 3960 and no diagonal. Each remaining branch therefore has rank
one, not zero, on the 65536-dimensional minimal Clifford module. M is a
proper nonzero constraint, not the universal zero scalar polynomial.

Its minimal-module nullity is 65535. The full scalar superfield is the
regular Clifford module, not that minimal module. The kernel is enormous.
Nothing here establishes that it retains only 44+84|128 physical modes,
provides the required gauge complex, or splits irreducibly. In particular,
an embedding of freely specifiable graviton data is not an off-shell
supergravity formulation. The next useful test is the size of the SUSY
module generated by this lift and whether additional compatible constraints
can select the intended fields, not a declaration of irreducibility.

## Evidence

The exact ray receipt has payload
cc4a95ea434d70d3d83778ce86b4a1f0041273620273305c1d4dd51e332beb0b.
The normalization receipt has payload
80f3bea8a050a195659e92f438162b4d37437687a01d0f4efed100b3b55dfe82.
All four modes agree in each family. The global conclusion combines these
finite exact witnesses with the covariance and polynomial argument above;
it is not a separately replayed full global coefficient matrix.
