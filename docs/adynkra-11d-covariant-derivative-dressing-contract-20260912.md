Current bound, after the sealed theta-26 obstruction: **2 <= d_min <= 16**.
See `adynkra-11d-theta26-dressed-obstruction-20260912.md`.
The earlier degree-one experiment below is retained as historical context.

# A bounded change of target: covariant derivatives of physical curvatures

Update: the first-derivative theta-28 four-form extension is now constructed
and audited. See `adynkra-11d-theta28-dressed-fourform-20260912.md`.
The initial experiment specification below is retained for context.

September 12, 2026. This changes the fixed ambient-extension problem;
it does not reopen a class already excluded.

## Contract

Keep the constrained scalar source C, its gauge kernel, the mass-shell
ring R, and the established comparison F_C. Replace its target by the
symmetric traceless d-th momentum derivative of the physical curvature:

```
i_d(v)=p^(tensor d) tensor v,
F_d|_C=i_d F_C,
F_d:U -> Sym^d_0(V) tensor R^5115 polynomial and Lorentz-covariant.
```

On the null cone p^(tensor d) is traceless. It is nonzero at every nonzero
momentum. Thus this target change adds constrained derivative coordinates,
not auxiliary physical degrees of freedom. It preserves the kernel on C
and identifies the same physical bundle on X. Recovering undifferentiated
curvatures requires chart division and is not asserted to be polynomial.
Supersymmetry intertwining is required on C only. This is still on shell.

## A finite constructive upper bound, not an unbounded scan

The existing homotopy gives an ambient polynomial numerator T_n with

```
T_n|_C=(p dot n)^16 F_C
```

for every null chart vector n. Its expression is homogeneous of degree
sixteen in n: each complementary creation operator contributes n/ell,
each H contributes n/ell, and unused denominator powers are cleared by
ell=p dot n. The polynomial inverse cyclic map and the curvature action
do not introduce n denominators.

Regard n as a formal vector, not a chosen direction. Apply harmonic
projection in n to T_n. For homogeneous degree d in D=11 variables use

```
H_d f=sum_(j=0)^floor(d/2) c_j (n squared)^j Delta_n^j f,
c_0=1,
c_j=-c_(j-1)/[2j(2d+D-2j-2)].
```

The recurrence follows by applying Delta to each term and canceling
adjacent powers. All denominators are nonzero constants. This projects
to symmetric traceless tensors and preserves restriction to n squared=0.
The standard harmonic decomposition also proves uniqueness. See
[The harmonic transvector algebra in two vector variables](https://doi.org/10.1016/j.jalgebra.2016.10.039).

Since p squared=0, the polynomial `(p dot n)^16 F_C(u)` is harmonic in n.
The two harmonic polynomials agree on the null n cone, so they agree
identically. Coefficients of H_16(T_n) therefore define F_16 on U with

```
F_16|_C=p^(tensor 16) tensor F_C.
```

This is a finite factored construction for all theta levels at once.
It does not materialize the enormous component matrix. Together with
the theta-28 obstruction at d=0, it gives

```
1 <= minimal admissible dressing degree <= 16.
```

No claim that degree sixteen is optimal is made. This bound belongs to
this specified source and derivative target, not arbitrary parents.

## First cheaper test

At theta 28 and d=1, the four-form target is V tensor Lambda^4 V and the
ambient coefficient degree is two in p. The null-cone relation removes
p squared times degree-zero operators. An exploratory exact GPU character
calculation gives

```
Hom(Sym^2 V tensor Lambda^4 S, V tensor Lambda^4 V): 6 channels,
p squared relations: 1 channel,
remaining channels over R: 5.
```

The five channels use source irreps 165 twice, 5005 once, 4290 once, and
17160 once. This is an exploratory inventory, not a sealed existence or
nonexistence result. Build a complete five-dimensional candidate span,
then test the whole span against p tensor F_C. Do not test individual
basis vectors and overlook cancellation between them.

A failure excludes d=1 already at this block. Success only extends this
block; it does not establish degree-one dressing for the entire scalar
map. The known degree-sixteen construction is the explicit stopping
bound for any later attempt to minimize the derivative cost.

## Why this is worth a bounded test

It can turn the existing constrained comparison into a smaller polynomial
ambient operator while retaining the same physical quotient. It cannot
supply an off-shell auxiliary completion, remove the scalar constraints,
or contradict the undifferentiated theta-28 no-go. The irreducibility
statement remains the physical/saturated quotient statement, not an
irreducible decomposition of U.
