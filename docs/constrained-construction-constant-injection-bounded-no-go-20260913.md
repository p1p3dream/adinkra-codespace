# Fixed-boson-law constant-injection obstruction

September 13, 2026. A complete bounded classification, not an unrestricted
nonexistence or ordinary-scalar irreducibility theorem.

## Essential freeness scope

The no-go application below assumes auxiliary coordinates are independent
and free over R=k[p], and closure is an R-linear identity on every
auxiliary input. It does not apply automatically to derivative-image or
otherwise constrained/nonfree auxiliary modules. For X=pY, for example,
a constant residual on an abstract X fiber may acquire a momentum factor
on admissible inputs and become an allowed old gauge variation. The
constant-fiber compatibility classification remains exact, but its
necessity for a particular constrained scalar-U source must be proved
separately.

## Result

For the pinned original lower bosonic transformation laws, the space of
constant Lorentz-equivariant auxiliary injections compatible with strict
bosonic closure is exactly the scalar line

```
(l_alpha x)_a = Gamma_a e_alpha x.
```

Every non-scalar form combination and every traceless hook injection
fails compatibility. Even arbitrarily many copies of this scalar line
cannot factor the old fermionic closure defect: at a suitable timelike
momentum and charge that defect has rank 145, whereas their common
injection image has dimension at most one.

This closes the particular constant-injection auxiliary architecture.
It does not close derivative-dependent constructions or constructions
with modified lower laws, new lower-height fermions, or enlarged gauge
structure.

## 1. Exact construction class

Work in characteristic zero with finite-dimensional Lorentz tensor
modules and the original linearized h_ab, A_abc, psi_a potentials.
Assume:

1. The old lower boson laws b and their old gauge transformations remain
   fixed. No new lower-height fermions contribute to those laws.
2. Any auxiliary boson contributes to Q psi through a constant,
   Lorentz-equivariant map l, with the charge slot transforming as S.
   In the usual engineering convention these bosons have dimension one.
3. Closure uses only the original polynomial gauge transformations on
   the old potentials. Inverse momentum and extra algebraic gauge shifts
   of those potentials are not allowed.
4. Auxiliary coordinates are independent/free over R=k[p]. Closure is
   an R-linear identity on all their inputs, not only on a derivative
   image or another constrained submodule.
5. No Euler equation is imposed on the old fields. We are trying to
   repair their off-shell, linearized closure defect.

The reverse auxiliary maps may be arbitrary linear maps consistent with
these assumptions. The exclusion below does not assume they factor
through a particular Euler-operator ansatz.

Since b and l are constant, the B <- X closure contribution S(b,l) is
constant. An original polynomial gauge variation of h or A has a factor
of momentum. Therefore this constant contribution must vanish strictly
on all 231 full potential coordinates. A timelike gauge quotient would
not be a valid substitute for this necessity argument.

## 2. Why the tested injections exhaust this class

Any constant l from an auxiliary Lorentz module X is equivalently an
intertwiner from X into

```
X_can = S* tensor (V* tensor S), dimension 11264.
```

The invariant spinor and vector pairings identify its decomposition with
V tensor (S tensor S). Eleven-dimensional Clifford decomposition gives
S tensor S = direct sum of Lambda^p V, p=0,...,5. For each p, tensoring
with V splits into wedge, contraction and traceless hook. Dualize the
six-form to a five-form. This gives

```
X_can = 1 + 2*(11 + 55 + 165 + 330 + 462)
          + 65 + 429 + 1430 + 3003 + 4290.
```

The dimensions sum to 11264. This is the same decomposition already
used in the complete 26-dimensional Euler-factor endomorphism library:
1 + five multiplicity-two endomorphism blocks + five hook scalars.

The single scalar is L1. Each form of degree 1,...,5 has multiplicity
two, spanned by L1,L2. To verify independence, choose a free vector index
outside the input form tuple: L2 is zero and L1 is not. Then choose one
inside the tuple: L2 is nonzero. Each hook appears once. Its unique
injection is Gamma^I e_alpha H_(a;I).

Let A be the equivariant compatibility map on X_can which sends an
injection to S(b,l). Lorentz semisimplicity implies its kernel splits
into irreducible isotypic pieces. Thus an exhaustive coefficient test on
each repeated form block and a nonzero witness for each multiplicity-one
hook determine this kernel completely. Irreps absent from X_can cannot
contribute a nonzero constant injection in the first place.

## 3. Exhaustive form-block certificates

The CUDA producer uses full 231 bosons and the full 352 vector-spinor,
with the correct lower free gamma and all timelike metric signs. Every
ordered charge pair and form input is covered. At p=0 every entry is
zero. At each p=1,...,5 the two coefficient columns have rank two.

The following exported rows give particularly small exact certificates.
Each ordered pair is the residual row's (L1,L2) coefficients.

| p | First row | Second row | Coefficient rows |
| --- | ---: | ---: | --- |
| 1 | 0 | 1 | (-4,-4), (-4,0) |
| 2 | 9 | 18 | (-4,-4), (-4,0) |
| 3 | 10906 | 12509 | (-6,-4), (-6,0) |
| 4 | 21844 | 24750 | (6,2), (6,6) |
| 5 | 84 | 210 | (4,4), (4,0) |

Each 2x2 minor is nonzero. These rows use the sealed producer's exact
lexicographic indexing. The full-entry proportionality test independently
checks that these are the reported rank-two cases. Scalar vanishing is
exhaustive, not inferred from a sample.

## 4. Legal hook witnesses

For each p=1,...,5, put J=(0,1,...,p) and choose

```
H_(0;1...p)=p,
H_(a;J without a)=-(-1)^a for a=1,...,p,
```

with other components zero. Its full wedge vanishes as p-p=0. Its trace
vanishes because the free index never occurs in the form tuple. Hence
this is a genuine nonzero traceless Young-hook input, not an ambient
vector-form tensor mistaken for an irreducible hook. The component
membership identities are checked on device.

The following full-potential compatibility entries are nonzero, all at
ordered charge pair (0,0) in the pinned spinor basis:

| Hook dimension | p | Boson output | Residual |
| --- | --- | --- | ---: |
| 65 | 1 | h_(0,10) | -2 |
| 429 | 2 | h_(0,2) | -6 |
| 1430 | 3 | A_(0,2,3) | 2 |
| 3003 | 4 | h_(0,5) | -8 |
| 4290 | 5 | h_(0,10) | 10 |

A nonzero witness excludes each unique hook injection. This is not an
inference from the sampled rank of a giant hook matrix. Together with
the form tests and the complete decomposition, it proves ker A is exactly
the one-dimensional scalar isotypic component.

## 5. Why the surviving scalar cannot repair fermionic closure

Use the saved old-law closure identities at p=(1,0,...,0) on canonical
ordinary gauge quotients B0 of dimension 175 and F0 of dimension 320.
Choose a charge q with beta=B(q,q) nonzero. Such a q exists because the
timelike charge pairing is nonsingular. The old bosonic closure gives

```
b_q f_q = beta I_175.
```

Therefore f_q is injective, b_q is surjective, and

```
F0 = im f_q direct sum ker b_q,
dim ker b_q = 145.
```

The missing fermionic term beta I_320-f_q b_q vanishes on im f_q and
is beta times the identity on ker b_q. Its rank is exactly 145.
Any collection of compatible constant auxiliary injections, however,
factors through the same scalar line in X_can. At fixed q its image is
contained in the span of Gamma_a q, of dimension at most one on F0.
No reverse auxiliary map can make l_q m_q have rank 145.

Thus the required equation

```
f_q b_q + l_q m_q = beta I_320
```

is impossible in the stated class. Extra scalar copies cannot help,
because they enlarge the domain, not this common injection image.

## 6. What remains open

The result excludes the fixed-old-boson-law, constant-injection repair,
including all finite Lorentz auxiliary types, not merely the original
793 seed or 1255 form seed. It gives a precise reason to stop that branch.

It leaves open constrained/nonfree derivative-image auxiliary modules,
derivative-dressed injections, additional lower-height
fermions changing b, modified old bosonic laws, different gauge or
prepotential architectures, and constrained ordinary-scalar subquotients
whose induced component laws do not satisfy the frozen premises. It does
not establish nonexistence of off-shell 11D supergravity or irreducibility
of ordinary scalar U.

## 7. Receipts and validation limits

Form gate:
`results/constrained_construction_boson_form_compat_v1/sealed_report.json`

SHA256:
`2496235f6903bcb459fa67ca0ea8a109415a2c12b1d49623ac565efba4b8197e`

Modes: normal 0.326s, memcheck 3.551s, synccheck 0.374s, replay 0.285s.
Independent dense int64 products: 4096 per column, 45056 total.

Hook gate:
`results/constrained_construction_boson_hook_compat_v1/sealed_report.json`

SHA256:
`86f4864ce25dcab714c679f73587248e7cff5e9715a6b034d8d63a5018abe71b`

Modes: normal 0.231s, memcheck 0.397s, synccheck 0.313s, replay 0.207s.
Independent dense int64 products: 4096 per hook, 20480 total.

All four modes in each family have identical reports and payloads.
All 24 input/artifact bindings per family were verified after retrieval.
The rank-145 argument uses the previously certified old bosonic closure,
not a new numerical replay. Completeness and the rank contradiction are
analytic arguments separated explicitly from the device certificates.
