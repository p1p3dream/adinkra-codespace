# P06 admissibility audit

Date: 2026-10-31. Status: pre-family gate only. No complete P06 candidate family or full-32 closure claim is made here.

## Current exact inputs

The original field-level generic gauge quotient is `175|320`, from `P03/category-audit.md`. For a finite strict action of all 32 charges at generic non-null momentum, each parity dimension must be a multiple of 32,768. If that original quotient survives as independent generic classes, a first-block extension needs at least **32,593 new bosonic and 32,448 new fermionic effective classes**. The published four-charge `376|376` construction, if similarly retained and promoted to full 32-charge strict closure, still needs at least **32,392 new effective classes per parity**. These are conditional generic quotient dimensions, not raw field counts.

The frozen degree-one fermion endomorphism obstruction has a complete internal complexified gauge-preserving quotient of dimensions `5+7+8=20` in charge-form grades 1, 2 and 5. Its class is nonzero in all three. See `P04/charge-channels-20261030/final-degree1-quotient.json`. The selected `(alpha,beta,p)=(0,0,e0)` transverse block has exact rank **145**. If the old-old laws and gauge map are frozen and the correction factors through an auxiliary bosonic fiber at that momentum, that fiber has dimension at least 145. Neither number alone supplies an auxiliary representation or full 32-charge closure.

## Why no present proposal is a complete P06 family

The available four-charge construction has explicit field content and positive controls, but only four manifest charges and reduced `SL(2,C) x G2` symmetry. Its `376|376` quotient fails the full-32 generic size gate if promoted unchanged. Adding unnamed fields to reach 32,768 per parity would not define their Lorentz representations, gauge relations, constraints or charge laws.

The unrestricted 11D scalar-superfield route has a specified ambient module, but the existing local-projector theorem excludes a direct polynomial-local splitting of that ambient scalar into the desired piece. It does not exclude constrained subquotients. No complete constraint map `T`, gauge map `G`, and reconstruction of the original component quotient has been supplied for such a subquotient. Therefore it is not yet a bounded auxiliary family for the handoff.

More generally, no current P06 artifact declares a finite list of added `Spin(10,1)` representations with multiplicities, engineering weights, gauge modules, constraints, derivative bounds and frozen versus variable transformation blocks. Without those data, there is no finite Hom space to call complete and no defensible GPU kernel to launch. This is an audit of present contracts, not a nonexistence theorem over possible contracts.

## Smallest decisive screen once one family is specified

For an auxiliary module `A` and frozen old-old laws, construct complete, gauge-descending intertwiner bases for `X_alpha: F_old -> A` and `Y_alpha: A -> F_old` at polynomial degrees whose sum is one. Project every symmetrized composition

```text
Y_alpha X_beta + Y_beta X_alpha
```

into the already certified 20-coordinate quotient. Form the **linear span** of all such projected composition columns. If the frozen class is outside that span, an exact nonzero minor or left-null witness excludes the family before solving any bilinear equations. If the class lies in the span, that is only a necessary test: the columns must still admit one consistent bilinear factorization, preserve all gauge/constraint relations, satisfy bosonic and mixed closure, and pass action and spectrum gates. If old-old laws are variable, their complete allowed correction basis must be included in the same span before an exclusion is claimed.

Run the generic quotient-rank and Clifford-size checks before this span test. Stop a candidate immediately on a failed size gate, incomplete intertwiner basis, or unproven relation preservation. A source inventory without coefficient maps is not a P06 pass.

## Recommendation

Do not begin a large auxiliary GPU solve yet. First obtain a **single explicit family contract** with a certified generic quotient and allowed operator bounds. Only then compute the 20-coordinate composition span. The GPU is useful for that complete coefficient screen; it cannot supply missing representations or a stopping bound by brute force.
