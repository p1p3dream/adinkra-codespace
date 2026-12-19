# One-superderivative full-spinor source constraints: an all-momentum exclusion

Date: 2026-10-31. This is an analytic low-type screen, not a new irreducibility theorem or a GPU result. The bound is one superderivative and one full-spinor target; polynomial momentum degree is unrestricted.

## Candidate and bound

Let `R=k[p_0,...,p_10]`, `s=p^2`, and let `U` be the free `R`-module of the ordinary scalar superfield. Its flat right superderivatives satisfy

```
{D_alpha,D_beta}=i (C Gamma^a)_{alpha beta} p_a,
{D_alpha,Q_beta}=0.
```

Consider a full spinor equation with exactly one right `D`, no extra background tensors, and an arbitrary polynomial momentum coefficient. After identifying dual spinors by the fixed charge form, its general `Spin(1,10)`-equivariant matrix ansatz is

```
T'_{a,b} U = (a(s) I_32 + b(s) slash(p)) D U,   a,b in k[s],
slash(p)=p_a Gamma^a,                        slash(p)^2=s I_32.
```

Here is the completeness argument. Complexifying the 32-dimensional irreducible eleven-dimensional spinor, the Clifford/Fierz decomposition is

```
End(S) = Lambda^0 V + Lambda^1 V + ... + Lambda^5 V,
dim End(S)=1+11+55+165+330+462=1024.
```

An equivariant polynomial `V -> Lambda^k V` built from the single vector `p`, the metric and the invariant volume form is zero for `2 <= k <= 5`: antisymmetrizing two or more copies of the same `p` vanishes, and the volume form has too many open slots to supply these degrees from one vector. The `k=0` invariant polynomials are exactly `k[s]`; the `k=1` covariants are exactly `k[s]p`. The volume element acts as a scalar on the chosen irreducible spinor, so it adds no channel. This proves the displayed two-generator classification at **every polynomial momentum degree**, not only degree one. It also holds on a real form by complexification and descent.

The category excludes higher `D` order, a second parent superfield, a target smaller or larger than one full spinor, external tensors or fixed null directions, nonpolynomial projectors, and constraints imposed only after `s=0`.

The descent witness is explicit: each `Q_beta` acts componentwise on the spinor target, and

```
T'_{a,b} Q_beta = -Q_beta T'_{a,b}.
```

Thus `ker T'` is supersymmetry-stable. The sign is the odd-map convention for the required `T'Q=H T'`, with `H=-Q`.

## Exact generic and integral screen

For every pair of polynomials `(a,b) != (0,0)`, multiply the spinor matrix by its conjugate:

```
(a(s) I-b(s) slash(p))(a(s) I+b(s) slash(p))=(a(s)^2-s b(s)^2) I.
```

The polynomial `a(s)^2-s b(s)^2` cannot vanish identically unless `a=b=0`. If both are nonzero, `deg_s a^2` is even while `deg_s(s b^2)` is odd; if one is zero, the other term is nonzero. It is therefore invertible in the fraction field `K=Frac(R)`, so `a I+b slash(p)` is invertible over `K`. If `u` lies in `ker T'`, all 32 components of `D u` vanish over `K`. Their anticommutator then gives `(C Gamma^a)p_a u=0`. At least one entry of that matrix is a nonzero element of `K`, so `u=0` over `K`. Since `U` is `R`-free and hence torsion-free, `u=0` already over `R`:

```
ker_R T'_{a,b}=0     for every nonzero (a,b) in k[s]^2.
```

Consequently the proposed carrier `C'=ker T'` has no nonnull generic fiber, no intrinsic generic-null scalar, and no incoming odd-16 block to alter. The zero operator `(a,b)=(0,0)` leaves the source unchanged and likewise does not remove an incoming channel. This exhausts **all polynomial momentum degrees** in the declared one-`D`, full-spinor-target category.

The tempting member `T'=slash(p)D` illustrates the base-change trap. At a fixed nonzero null `p`, `slash(p)` has a 16-dimensional pointwise kernel; that does **not** produce a nonzero polynomial `ker_R T'`. Forming the pointwise kernel after `s=0` is a different, on-shell carrier. It cannot be used as an off-shell source restriction with nonnull generic support.

## Scope and next admissible candidate

This exclusion concerns full-spinor constraints with exactly one `D`, arbitrary polynomial momentum coefficients, and no external tensors. It does not prove that every covariant differential constraint kills the source. A viable next attempt needs either an auxiliary parent and a coupled constraint matrix whose generic kernel is nonzero, or a higher-`D` operator with an explicit nontrivial generic kernel. Before a large computation, that candidate must exhibit a polynomial descent witness, positive nonnull generic rank, retained intrinsic scalar, and a changed complete incoming odd-16 block. Pointwise null rank loss alone is insufficient.

Inputs: `src/eleven_dimensional_superderivative_normal_form.rs` for the frozen `D` algebra; `docs/constrained-construction-source-survival-contract-20260913.md` for `{D,Q}=0`; `docs/constrained-construction-next-carrier-quotient-no-go-20261031.md` for the required low-type change.
