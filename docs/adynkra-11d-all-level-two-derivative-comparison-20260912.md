# Optimal two-derivative extension of the constrained scalar comparison

September 12, 2026.

## Theorem and exact scope

Use the fixed characteristic-zero mass-shell construction from the scalar
curvature-descent proof:

```
R = k[p_0,...,p_10]/(p squared),
X = Spec(R) minus the origin,
U = the scalar cyclic regular module,
C = Ann_U(J^15),
F_C : C -> R^5115.
```

The pinned comparison F_C has physical curvature image of rank
(44+84 | 128) on X. Its constrained supersymmetry action is fixed.
There exists an even, Lorentz-covariant polynomial R-linear map

```
F2 : U -> Sym^2_0(V) tensor R^5115
```

such that

```
F2|C = p tensor p tensor F_C.
```

All ambient coefficients have only constant rational denominators.
There are no inverse momentum components and no chosen chart vector in
F2. In the derivative-dressing contract, the minimum dressing degree is

```
d_min = 2.
```

This is an optimal ambient extension of a fixed ON-SHELL CONSTRAINED
comparison. It is not an off-shell supergravity formulation, a splitting
of the raw scalar superfield, or a nonexistence theorem for arbitrary
other parents. Supersymmetry intertwining is required on C only.

## 1. Finite block construction

Use the equivariant exterior coordinates of the scalar cyclic module:
exterior degree k corresponds to theta level 32-k. The following
certified block maps H_s have s extra derivative indices and satisfy

```
H_s|C = p^(tensor s) tensor F_C
```

in their indicated curvature sector. A dash denotes a certified zero
block, not an omitted nonzero equation.

| Theta | Weyl s | Four-form s | Fermion s | Proof |
|---:|---:|---:|---:|---|
| 30 | zero | 0 | n/a | Polynomial null seed and scalar curvature descent |
| 29 | n/a | n/a | 0 | theta29-curvature-extension |
| 28 | 0 | 1 | n/a | theta28-weyl-extension; theta28-dressed-fourform |
| 27 | n/a | n/a | 1 | theta27-dressed-fermion |
| 26 | 1 | 2 | n/a | theta26-dressed-weyl; theta26-two-derivative-fourform |
| 25 | n/a | n/a | 2 | theta25-two-derivative-fermion |
| 24 | 2 | 2 | n/a | theta24-two-derivative-weyl; theta24-two-derivative-fourform |
| 23 | n/a | n/a | 2 | theta23-two-derivative-fermion |
| 22 | 1 | 2 | n/a | theta22-weyl; theta22-fourform |
| 21 | n/a | n/a | 2 | theta21-two-derivative-fermion |
| 20 | 2 | 2 | n/a | theta20-weyl; theta20-fourform |
| 19 | n/a | n/a | 2 | theta19-two-derivative-fermion |
| 18 | 2 | 2 | n/a | theta18-weyl; theta18-fourform |
| 17 | n/a | n/a | 2 | theta17-two-derivative-fermion |
| 16 | 2 | 2 | n/a | theta16-weyl; theta16-fourform |
| 15 | n/a | n/a | 2 | theta15-two-derivative-fermion |
| 14 | zero | 2 | n/a | theta14-zero-weyl; theta14-fourform |

The abbreviated proof names refer to `adynkra-11d-<name>-20260912.md`.
The theta-30 seed is the ambient constant bilinear C Gamma_(4); its
restriction to Lambda^2 E is the defining four-form comparison. The
other curvature components at that seed level are zero by definition.
The theta-14 Weyl zero has its own exact coefficient certificate.

There are 24 nonzero curvature blocks and two zero Weyl blocks across
17 theta levels. Each nonzero formula, including its primitive seed
normalizations and tensor projections, is specified in the listed proof.
No new Clebsch coefficient is inferred from a representation inventory.

For each nonzero block define

```
F2_block = SymTr0( p^(tensor (2-s)) tensor H_s ).
```

For a two-index tensor, SymTr0 symmetrizes the derivative indices and
subtracts one eleventh of its metric trace. Its denominator is constant.
Since p squared vanishes in R, this operation fixes p tensor p tensor v.
Therefore every block has the desired restriction. Take the finite sum
of these block operators, setting the certified zero blocks to zero.
This is an explicit factored polynomial operator; no giant dense matrix
is needed to define it.

## 2. Why no theta level is missing

At a nonzero null momentum, the constrained fibre is J squared and its
J cubed part is killed by F_C. In exterior degree k its potentially
nonzero quotient has source

```
Lambda^2 E tensor Lambda^(k-2) A,
rank = choose(16,2) choose(16,k-2).
```

It is zero for k<2 and k>18. Thus theta 31,32 and theta 0 through 13
have zero constrained comparison. Choose the zero ambient block there.
This accounts for all 33 theta levels, including sixteen zero levels.

For the nonzero levels, the polynomial degrees and boost-weight argument
in the null-boost support proof show that every proposed map also kills
r>=3. On r=2 its output has maximal boost weight, so all derivative
indices point along p. The certified transverse determining coordinates
exhaust that output. Earlier certificates instead checked the entire
constrained fibre directly. Both routes provide complete fibre
identities, not favorable momentum or source evaluations.

Every formula is Lorentz-covariant. The nonzero complex null cone is one
Spin orbit, so the fibre identities hold on X. Descent to the pinned
characteristic-zero coefficient field is faithful.

## 3. One physical normalization throughout the chain

The stored physical targets are independently descended from the seed,
not defined by the fitted ambient formulas. Their scale t_k relative
to F_C is:

| Theta | k | t_k | Primitive divisor applied at this step |
|---:|---:|---:|---:|
| 30 | 2 | 1 | 1 |
| 29 | 3 | 6 | 1 |
| 28 | 4 | 12 | 1 |
| 27 | 5 | 216 | 1 |
| 26 | 6 | 864 | 1 |
| 25 | 7 | 3/4 | 34560 |
| 24 | 8 | 9/2 | 1 |
| 23 | 9 | 3/8 | 504 |
| 22 | 10 | 3 | 1 |
| 21 | 11 | 3/16 | 864 |
| 20 | 12 | 15/8 | 1 |
| 19 | 13 | 3/32 | 1320 |
| 18 | 14 | 9/8 | 1 |
| 17 | 15 | 3/64 | 1872 |
| 16 | 16 | 21/32 | 1 |
| 15 | 17 | 3/128 | 2520 |
| 14 | 18 | 3/8 | 1 |

The recurrence is

```
t_k = (k-2) t_(k-1) / divisor_k,          k even,
t_k = 6 (k-2) t_(k-1) / divisor_k,        k odd.
```

The factor k-2 counts active omissions; six is the fixed cleared
fermionic supersymmetry denominator. Individual formula proofs divide
by the corresponding t_k, as well as their frozen identity coefficient
and projector factors. Primitive ambient-seed divisors are separate
from these physical-target divisors. In particular, full-tensor and
top-coordinate seed normalizations are never silently interchanged.

The assembly GPU check independently verifies all sixteen rational
recurrences by exact cross multiplication, their mutations, the block
and level coverage, and the extra-derivative degree accounting. It
binds the preceding certificate index. It does not replace any of the
full identity certificates or the mathematical covariance argument.

## 4. Global polynomial equality and gauge kernel

Both F2|C and p tensor p tensor F_C are globally defined R-linear maps
into a free R-module. Their difference vanishes on the dense open X.
The null-cone ring R is an integral domain; a free R-module has no
nonzero submodule supported only at the origin. Therefore their
difference is zero as a polynomial module map on C, not merely after
choosing a null chart.

This does NOT claim constant rank at p=0, flatness, or preservation of
exact sequences after tensoring with the origin residue field.

The map i2(v)=p tensor p tensor v is injective over R: its (0,0)
component is multiplication by the nonzero element p_0 squared of the
domain R. Consequently

```
ker(F2|C) = ker(F_C).
```

On X, i2 identifies the same physical bundle and adds no physical
states. Recovering undifferentiated curvature from arbitrary ambient
derivative coordinates uses chart division and is not claimed to be a
polynomial inverse. No new unconstrained free gauge-parameter complex
is supplied by this construction.

## 5. Supersymmetry and locality

The already established C is supersymmetry-invariant, and F_C
intertwines its source action with the physical curvature action.
Momentum is central for that action, hence for u in C,

```
F2(Q u) = i2 F_C(Q u) = i2 Q F_C(u) = Q F2(u).
```

This proves the required intertwining on C. It makes no assertion
about Q closure on the entire unconstrained curvature target or about
F2 intertwining on arbitrary input in U.

All source operations, alternations, gamma contractions, algebraic
curvature projectors, and derivative symmetrizations in the block
formulas are polynomial. Their rational denominators are constants.
Thus the assembled ambient operator is local in the stated polynomial
sense. No harmonic chart denominator clearing is needed for this d=2
construction; it improves the former factored d=16 upper bound.

## 6. Optimality

The sealed theta-26 one-derivative obstruction proves that the
3,003-dimensional sector of V tensor Lambda^4 V has exactly six
ambient homogeneous null-cone operator channels. The complete character
upper bound is matched by six explicit independent operators. Adjoining
the required differentiated physical target gives rank at least seven:
a certified seven-by-seven minor is nonzero modulo 1000000007.
This contradicts existence of a one-derivative extension in that sector.
See `adynkra-11d-theta26-dressed-obstruction-20260912.md`.

Any all-level d=1 extension would restrict to this source component and
project to this target sector, producing the excluded extension.
Momentum homogeneity isolates the required degree-three component, so
additional polynomial degrees or other theta columns cannot repair
that obstruction on a pure source component. No unproved extrapolation
from a string of empty kernels is involved.

An undressed all-level extension would yield a one-derivative extension
by multiplication by p. Thus d=0 is also impossible. The constructed
F2 proves d<=2, and the obstruction proves d>=2. Hence d_min=2 in this
fixed contract.

## 7. What is and is not finished

Finished: a finite, explicit, optimal-derivative ambient extension of the
fixed constrained scalar physical comparison, preserving its gauge
kernel and physical bundle.

Not finished by this theorem: an unconstrained off-shell formulation,
auxiliary-field completion, a free prepotential/gauge resolution, or
literal irreducibility of the raw scalar module. The separate physical
quotient theorem remains an irreducibility statement in its specified
saturated category; raw indecomposability is not literal simplicity.
The original strict gauge condition is not weakened.
