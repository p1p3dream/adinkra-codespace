# Independent bounded audit of the physical/Fock256 join

Read-only review of cuda/constrained_construction_fock256_join_v1.cu and
its frozen contract, before its final validation seal. No GPU run was
launched by this review. The sealed scalar14 documents are unchanged.

## 1. Vacuum and inverse construction is sound with its final checks

The product of the eight independent annihilators has one-dimensional
image in the irreducible Cl16 module. A nonzero column gives a vacuum.
Repeated global nonzero content removal does not change that image.
The creation-word construction with a common12^8 clearing factor and one
final global content removal preserves relative column normalization.

The selected nonzero row of the annihilator product is a top functional.
Complementary creation words produce dual rows, with their signs and
scales fixed by the explicit Gaussian diagonal of L J. Dividing those
nonzero diagonal entries and collecting a common denominator is legal.
No positive-definite or supersymmetric physical Gram is needed to form
this ALGEBRAIC inverse.

The decisive controls are already present in the producer: all16 generator
intertwining equations, all eight vacuum annihilator checks, and both
inverse products. Invertibility and those full equations are stronger than
just a vacuum/eigenvalue fit. They certify the Clifford join even if an
intermediate informal rank-one description were insufficient on its own.
Explicit coefficient/divisibility guards must remain enabled through the
final inverse and generator multiplications.

## 2. Rays, charge forms and Spin9 frame

The constant factor Gamma_z(Gamma_v1-Gamma_w1) swaps v1 and w1 AND flips z.
It is not merely a relabeling of momentum. This transverse orientation
change can change the sign of an epsilon9 formula such as AAA. The full
transported frame must be used in all three factors of a scalar tensor.

The full slash, C and B congruences are appropriate controls. Together
with invertibility of the pinned old frame and of the Spin word, the B
congruence identifies both the active and radical subspaces. It should
be stated explicitly that canonical lower16 charges transport into the
physical radical; their physical supercharge matrices vanish. The upper16
are the joined active-D generators. A numerical lower-block zero check
is a useful cheap control, but the full congruence plus pinned physical
radical theorem can also establish the claim exactly.

Pi_phys multiplying the transported Q is essential. It reverses the
Clifford form because it anticommutes with each odd Q. It is not evidence
that these matrices are the original left Q action or that the full D and
Q regular actions can be exchanged. Retain Q6's factor6 and the old saved
fermion-from-boson numerator convention. The final D12 J=12 Jg equations
must determine their normalization, not a plausible form comparison.

The all16 Clifford join alone does not name an external Spin9 frame.
Either check all36 Lie joins explicitly, or bind the following complete
factorized proof:

- the old frame intertwines all canonical/physical gamma and Lorentz data;
- the new factor is the displayed invertible Spin word;
- the saved physical charge laws have full36 transverse covariance;
- the canonical and transported physical Spin9 actions induce the SAME
  action on every joined Clifford generator.

Then their difference commutes with the irreducible Cl16 module, hence is
scalar. Semisimplicity excludes a nonzero scalar Lie character, proving
Spin9 equivariance. This proof is valid but must bind the charge-covariance
receipt and the full frame proof, not only the null slash identity.

## 3. The scalar14 input is covariant, not already mixed-variance

The exported scalar14 arrays evaluate ordinary trilinear functionals
C(e_a,e_b,e_c). The needed operator circuit instead uses

    T in S_D tensor S_r tensor S_r*.

These are not the same array types. First specify the ordinary invariant
forms G on each physical factor. The redundant scalar14 calculation used
ordinary orthogonal Spin9-invariant forms. Its odd128 form is symmetric
as an ordinary bilinear, NOT a supersymmetric bilinear. No graded-adjoint
or supertranspose convention follows from that Gram calculation.

For the saved independent physical representatives, a convenient exact
ordinary invariant Gram has:

- h: diagonal8 block I+11^T and off-diagonal36 block2I;
- A: sorted-three-form block I84;
- psi: G_(a,b)=delta_ab I16+gamma_a gamma_b, a,b=0,...,7.

The psi inverse is delta_ab I16-(gamma_a gamma_b)/9. These follow by
embedding the independent representatives into the ordinary symmetric,
three-form and vector-spinor tensor spaces. Fixed nonzero relative block
scales are permissible for Spin9 invariance but must be declared. They do
not imply a physical Q-adjoint relation.

Under STANDARD super tensor evaluation, a covariant tensor with coefficients
c_abc acts with the sign

    (e^a tensor e^b tensor e^c)(x tensor y tensor z)
      =(-1)^[|a||b|+|a||c|+|b||c|] e^a(x)e^b(y)e^c(z)

on matching homogeneous basis vectors. Consequently the functional values
C_abc correspond to dual-tensor components

    c_abc=(-1)^[|a||b|+|a||c|+|b||c|] C_abc.

Thus BBB receives+, and every BFF pattern receives-. An alternative array
convention can absorb these signs, but must state that choice and use it
consistently in all subsequent operator contractions. The ordinary
invariant identifications G^-1 are even maps, adding no further signs.
Set

    Tphys^{ab}{}_c = G^{aa'} G^{bb'} c_(a'b'c).

If J:Fock->physical is EVEN after all declared parity shifts, coefficient
transport is

    T_Fock=(J^-1 tensor J^-1 tensor J^T) Tphys.

Equivalently evaluate the covariant functional on the three J columns,
convert its super tensor evaluation convention, and raise its FIRST TWO
indices with G_Fock^-1, where G_Fock=J^T Gphys J. A raw
C(J_i,J_j,J_k) has three covariant indices, not the required two vectors
and one dual.

J^-T is the dual BASIS embedding Fock*->physical*. It is not the same as
the J^T factor appearing when mixed-variance COEFFICIENTS are transported
back from physical to Fock coordinates. This distinction must be visible
in the later scalar operator code.

## 4. Redundant projector scales and vacuum parity

The six exported arrays are evaluations on18 P_h and9 P_psi inputs.
If they are contracted with physical embeddings, recovering the original
functional requires division by18 for each h input and9 for each psi
input. The factors are18^3,18,1,18*9^2,9^2,9^2 in the producer's six-pattern
order. Alternatively evaluate the original contraction formulas directly
on actual physical representatives. Applying the projected arrays without
these factors changes relative tensor normalizations.

The join producer exports and checks its vacuum parity sign. If it is-1,
J is odd relative to the naive physical and Fock gradings. The simple
transpose formulas above cannot then be silently interpreted as graded
dual maps, nor can three copies of J be tensored without Koszul signs.
Prefer explicitly shifting the necessary graded factors so the actual
transport maps are even, and prove that this gives the correct Morita
carrier parity. Otherwise implement the homogeneous odd dual and tensor
map signs explicitly. An odd join is not itself a failed algebraic join,
but its parity must propagate to the scalar14 circuit.

## Assessment

No mathematical defect found in the bounded vacuum/creation inverse method
with its complete generator/inverse controls. Its Spin9 interpretation is
clean with the explicit frame/covariance premises above. The significant
remaining danger is a later variance, projector-scale or graded-parity
shortcut when importing scalar14, not the algebraic matrix inversion.
The join alone does not certify q14/N14/Fhat14, image-lattice membership,
outgoing radical or null-rotation zero, physical equations, or irreducibility.

## Expanded-producer findings communicated before execution

The expanded producer adds the requested all36 Lie joins, radical-charge
zero checks and an explicit physical Gram/inverse export. Reviewing that
expansion found the following concrete issues before any run:

1. After adding REPS as the fourth input, the JSON output still opened
   argv[4], which was the sealed representative payload. The construction
   owner fixed it to argv[5] before execution and reported the original
   input hash unchanged. Output/input alias rejection was then added.
2. The new psi Gram branch initially summed the representative products
   once while naming the result G2=2G. Its required scaling must agree with
   the pinned null-spinor Gram. For the current orthonormal n convention,
   multiply the psi sum by2; only then does20I-G2 equal18G^-1. The two-sided
   Gram check must pass. Do not normalize away a failed check.
3. The cached transported charge matrix has an extra explicit factor2:
   Sraw R2=2I, so LC=S Gamma_ij R=2 L2. This is consistent with the Fock
   assembly producing K8=8K2 and the8J2 physical intertwining equation.
   The payload must label LC as2L2, not L2.
4. Bound the new all36 Lie matrix accumulations before they run. A bound
   for the old16 D matrices or only the first65536 entries of LF does not
   by itself bound every newly assembled Lie block.

These are fixes/controls for the newly expanded gate, not alterations to
any previously sealed result. Its final seal must bind the corrected
source and actual four-mode results.
