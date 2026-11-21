# Sharpen the saturation bounds using the quadric relation

September 12, 2026.

The eleven-chart bounds 166 and 716 are valid but unnecessarily treat
all eleven momentum coordinates as independent. The mass-shell relation
lets us use ten charts and improve both bounds without another rank run.

Use only `n_0=e_0+e_1`, `n_1=e_0-e_1`, and `n_i=e_0+e_i` for i=2,...,9.
Their ten linear forms span p_0,...,p_9. Write x=p_10. The coordinate ring
then has the explicit presentation

```
R = k[ell_0,...,ell_9,x]/(x^2-q(ell)),
q(ell)=p_0(ell)^2-sum_(i=1)^9 p_i(ell)^2.
```

This is monic in x, so it is a free rank-two module over the polynomial
ring in the ten ell forms, with basis 1,x. For any positive integer b,

```
R/(ell_0^b,...,ell_9^b)
```

has the exact basis

```
ell_0^a0 ... ell_9^a9 x^epsilon,
0<=a_i<b, epsilon=0 or 1.
```

The largest possible degree is `10(b-1)+1`. Consequently

```
m^[10(b-1)+2] subset (ell_0^b,...,ell_9^b).
```

This is an explicit monic-polynomial normal-form argument, not a
representation-character count used as a completeness assumption. The
top basis monomial survives, so this nilpotence degree is exact for the
chosen chart ideal. That does not assert optimality for our source or
gauge modules, which may admit smaller exponents.

Apply the established chart homotopies:

1. `ell_n^16 C subset J^2` gives
   `C=(J^2 :_U m^152)`.
2. `ell_n^66 ker F_C subset H_n` gives, with `H_10=sum_(n=0)^9 H_n`,
   `ker F_C=(H_10 :_U m^652)`.

H_10 has the explicit A-module generator family

```
10*496 pair corrections + 4960 common radical triples = 9920.
```

The constrained gauge-parameter presentation can likewise use just these
ten chart equations, each with exponent 66. Their common zero set on the
cone is only the origin; the normal-form argument also controls the
nilpotent thickness there rather than ignoring it.

All ten charts are included in the already checked eleven-chart GPU
identities. No certificate is being inferred for an untested chart.
Earlier bounds remain correct conservative statements. The sharper
current bounds are 152 for the source and 652 for the explicit gauge image.
Neither is a universal off-shell regularity theorem.
