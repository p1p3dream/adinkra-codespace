# Frozen full-potential hook compatibility witnesses

September 13, 2026. Complete the constant-injection classification.

Keep exactly the full b maps and strict compatibility convention of the
preceding form gate. For p=1,...,5 use the traceless Young-hook module
H_p in V tensor Lambda^p V, dimensions 65,429,1430,3003,4290.
There is one injection up to scale into S* tensor (V tensor S):

```
(l_alpha H)_a = sum_I Gamma^I e_alpha H_(a;I).
```

This gate seeks a nonzero compatibility witness on each hook. It does
not claim to compute the rank of the entire hook residual matrix.

## Explicit legal input

For each p let J=(0,1,...,p). Set the only nonzero components to

```
H_(0;1...p) = p,
H_(a;J without a) = -(-1)^a, a=1,...,p.
```

This is (p+1) times the projection of e0 tensor (e1 wedge ... wedge ep)
to the kernel of total antisymmetrization. Its total wedge is p-p=0.
Its metric trace is zero because the free vector index never occurs in
the form tuple. Hence it is a nonzero element of H_p, including at p=1
where it is symmetric traceless. These conditions are also checked on
device against the component coefficients used by the producer.

Every bosonic output and ordered charge pair is checked on this input.
A nonzero value proves the unique hook injection is incompatible. The
explicit row and coefficient are exported. Zero on this one input would
be inconclusive, and must trigger a larger hook test rather than a claim
that the full hook passes. Independent dense 352-term int64 samples and
four execution modes are retained from the form gate.

## Exhaustiveness premise to audit with the result

By the invariant spinor pairing,

```
X_can = S* tensor (V tensor S),
S* tensor S = direct sum_(p=0)^5 Lambda^p V.
```

Tensor with V, decompose wedge, contraction and traceless hook, and use
Lambda^6 V = Lambda^5 V by eleven-dimensional duality. The result is

```
1 + 2*(11+55+165+330+462) + 65+429+1430+3003+4290 = 11264.
```

The repeated form channels have multiplicity two and are independently
spanned by L1,L2: take a free vector index outside I to separate L1 from
L2, then one inside I to see L2 nonzero. Each hook has multiplicity one.
The scalar has multiplicity one. Thus the preceding exhaustive form
coefficient test plus one failed witness for each unique hook classifies
the kernel of constant bosonic compatibility on X_can in characteristic
zero. This uses finite-dimensional Lorentz semisimplicity; it does not
extend to derivative-dependent injections or changed lower laws.

Any promotion to a no-go must keep explicit the fixed original b maps,
absence of new lower-height fermions, no extra gauge equivalences beyond
the old polynomial ones, and constant auxiliary injections. No general
nonexistence or ordinary-scalar irreducibility theorem is asserted here.
