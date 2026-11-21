# Generic-momentum kernel theorem for one spinor derivative of a scalar superfield

Date: 2026-10-31. This note concerns one scalar source and an arbitrary finite, fixed `Spin(11)` target. It is a generic-momentum statement, not a full off-shell 11D no-go theorem.

## Statement

Let `k` be a characteristic-zero coefficient field supporting the 32-dimensional 11D spinor `S`, such as `Q(i)` or `C`. Let `V` be the 11-dimensional vector representation with nondegenerate quadratic form `q(p)=p^2`, and put `K=k(p_0,...,p_10)`. Let `W` be any finite-dimensional `Spin(11)` representation. For a polynomial or `K`-rational equivariant map

```text
Phi(p): S_K -> W_K,
Phi(gp) rho_S(g) = rho_W(g) Phi(p),
```

the generic kernel is either `0` or all of `S_K`. Consequently every **nonzero polynomial** such map has generic rank 32, regardless of the dimension or irreducible decomposition of `W`. A polynomial map with generic rank zero is the zero polynomial map.

The same conclusion holds for a target that is a finite equivariant polynomial module, provided its generic fiber is a `K`-vector representation of the generic momentum stabilizer and `Phi` is a `K`-linear equivariant map. It does not assert constant rank on exceptional momentum loci.

## Proof

1. The nondegenerate quadratic polynomial `q` in eleven independent variables is irreducible over an algebraic closure of `k`. It is not a square in `K`: if `q=(f/g)^2` with coprime polynomials `f,g`, the valuation along the irreducible divisor `q=0` would be odd on the left and even on the right. Set `s=sqrt(q)` and extend to `L=K(s)`. The nontrivial automorphism of `L/K` sends `s` to `-s`.
2. At the generic non-null momentum, its stabilizer is a form of `Spin(10)`. After extension to an algebraic closure of `L`, the 11D spinor restricts as `S_+ direct_sum S_-`, the two inequivalent 16-dimensional half-spin representations. Clifford multiplication `Gamma(p)` commutes with the stabilizer and obeys `Gamma(p)^2=q I`. Its eigenspaces are precisely `S_+` and `S_-`, with eigenvalues `+s` and `-s`. They each have dimension 16 because `tr Gamma(p)=0`.
3. The two halves are nonisomorphic stabilizer modules. Equivalently, the central chirality element of the even-dimensional perpendicular Clifford algebra acts with opposite eigenvalues on them. Since they occur once each, the only stabilizer-invariant subspaces after algebraic closure are `0`, `S_+`, `S_-`, and `S_+ direct_sum S_-`.
4. A subspace defined over `K` must be Galois-stable. The automorphism `s -> -s` exchanges the two eigenspaces of `Gamma(p)`, so neither `S_+` nor `S_-` descends individually. Thus `S_K` is irreducible under the generic stabilizer over `K`.
5. Equivariance makes `ker Phi(p)` a `K`-defined stabilizer submodule. It is therefore `0` or `S_K`. If a polynomial `Phi` is not identically zero, it is nonzero over `K`, so its generic kernel is zero and its generic rank is 32.

The target never entered the submodule classification. This is why enlarging `W` or adding finitely many target irreducibles cannot create a generic 16-dimensional kernel for a single scalar-source spinor jet.

## Coefficient and locus boundaries

- **Rational coefficients in `p` do not evade the theorem.** They lie in `K` and cannot supply `sqrt(q)`.
- **Algebraic coefficient functions do evade it.** Over `K(s)`, the equivariant projectors `Pi_±(p)=(I ± Gamma(p)/s)/2` have rank 16. They are not polynomial or rational over `K`; they live on the double cover that chooses a square root of `p^2`.
- **A fixed mass shell is a counterexample to an everywhere claim.** On `q=1`, the polynomial map `Gamma(p)-I:S -> S` has a 16-dimensional kernel at every point of that shell. It has generic rank 32 on the full eleven-variable momentum space. For a general nonzero shell `q=m^2`, use `Gamma(p)-m I`. A scalar mass parameter does not choose a vector background; the shell relation is what supplies the square root.
- **The nonzero null cone is another exceptional locus.** On `q=0`, `Gamma(p)^2=0` and, for nonzero null `p`, `Gamma(p)` has rank 16 and kernel 16. The generic non-null theorem says nothing about this physical light-cone fiber.
- **A fixed vector or spinor background changes the category.** It can define a projector but breaks full `Spin(11)` equivariance. Multiple scalar source copies can also split in the copy space; this theorem is for one scalar source.
- The conclusion concerns **kernels of one source-spinor map**. Coupled equations involving other source grades, gauge quotients, derivative mixing, nonlocal operators, or equations imposed only on a special momentum variety are outside it.

## Superspace consequence

For an unconstrained scalar superfield `U`, its first spinor derivative `D_alpha U` is a copy of `S` at the first fermionic component level. If a **full superfield equation** `Phi(p) D U=0` is imposed with nonzero equivariant polynomial `Phi`, then at generic non-null momentum `Phi` has a left inverse over `K`, so `D_alpha U=0` for every spinor index. The flat algebra, in the repository's convention,

```text
{D_alpha,D_beta} U = i (C Gamma^a)_(alpha beta) p_a U,
```

then forces `U=0` over `K`, since `Gamma(p)` is invertible when `q != 0`. Thus such a single one-derivative superfield equation cannot leave a nontrivial partially constrained scalar superfield at generic momentum.

If `Phi(p) D U=0` is imposed **only at theta zero**, the conclusion `D U|=0` concerns that component alone. It does not by itself imply `U=0` or supersymmetry closure; propagation to higher components must be proved separately. On the null cone or a fixed mass shell, the generic left-inverse argument fails exactly as the counterexamples show.

## Relation to the current program

The theorem sharpens a direct-splitting obstruction for one scalar-source, one-spinor-derivative arrow into any finite target. It does not address the separate 320-component semi-prepotential `Hhat`, the physical three-form bridge, the complete `F/K` complex, or irreducibility of the full 11D superfield. The proof depends on the stated coefficient field and full generic momentum domain.
