# Polynomial null seed and the next locality obligation

Status: CUDA validation completed successfully at 08:29:09 UTC on September
12, with retrieved receipts passing the nineteen-suite local audit. All
10,802,880 quadratic coefficients have zero residual. The wrong-sign control
has 168,960 nonzero residuals. All four null points have radical rank 16 and
seed rank 84 at three primes; differential, chart, and overlap residuals are
zero. Full memcheck and rank-kernel-only racecheck pass. Two ordinary runs
took 0.393 seconds total, excluding compilation and sanitizer runs.

## 1. Replace a normalized radical basis with polynomial generators

Let T=k[p_0,...,p_10], let s=p^2 with metric (-,+,...,+), and let
R=T/(s). Write N=slash(p). The pinned Clifford identities imply the polynomial
matrix identity `N^2=s I_32` over T.

Over R there is an exact, two-periodic sequence of free modules with both
successive maps equal to N. This needs no rank sampling: if a polynomial lift
v obeys Nv=0 modulo s, write Nv=s w over T. Multiplying by N gives
`s v=s Nw`. Since s is a nonzero divisor in T, v=Nw. Reducing modulo s proves
`ker N subset im N`; the reverse inclusion follows from N^2=0 over R.

Thus the radical module has a finite presentation

```
R^32 --N--> R^32 --> E=im N --> 0,
E=ker N.
```

This is a module statement. Tensoring with the residue field at p=0 need not
preserve exactness. In particular it does not identify the zero image matrix
N(0) with the 32-dimensional kernel of N(0). The nonzero null cone is the
constant-rank sixteen locus.

## 2. A genuinely polynomial four-form seed

For the fixed coordinate spinors e_alpha define r_alpha=N e_alpha and

```
G_(abcd;alpha,beta) = r_alpha^T C Gamma_(abcd) r_beta.
```

This is polynomial of degree two in p, with 496 antisymmetric input pairs.
It is redundant but does not require a chosen normalized sixteen-column
radical frame or division by a momentum coordinate. On the nonzero null cone
its image agrees with the intrinsic map from Lambda^2 E.

The charge-conjugation identity and N^2=0 give both Nr=0 and r^T C N=0.
Insert gamma words of lengths three and five between radical spinors and use
the left and right Clifford multiplication identities. Taking the sum and
difference isolates the contraction and exterior product terms. It follows
that

```
i_(p sharp) G = 0,
p wedge G = 0.
```

These are algebraic identities modulo s. Evaluations at finitely many
momenta test the implementation and conventions; they are not the proof of
globality. Gamma-four antisymmetry makes the input pairing exterior.

## 3. A polynomial potential for the redundant seed generators

Let `H_(abcd;alpha,beta)=(C Gamma_(abcd))_(alpha,beta)`, independent of p.
Using `N^T C=-C N`, the Clifford sandwich identity gives

```
N^T H_(4) N = -s H_(4) + 2 p wedge i_(p sharp) H_(4).
```

Here the left-hand side is the matrix sandwich separately for every
four-form component, and the right-hand side acts on the form indices.
Consequently, modulo s the redundant 496-generator seed has the explicit
polynomial potential

```
A_poly = 2 i_(p sharp) H_(4),
G = p wedge A_poly.
```

This improves on chart reconstruction for this particular seed: a potential
exists with polynomial coefficients of degree one in p. It depends on the
chosen redundant generator labels alpha,beta. Descent through all source
relations is still required; a relation with zero G may have a nonzero
potential that must be identified as gauge.

The prepared GPU test checks the sandwich identity coefficient by
coefficient in all 66 quadratic monomials, all 330 four-form components,
and all 496 antisymmetric spinor pairs. These are 10,802,880 exact scalar
coefficient checks, not a sampled globality claim. A wrong wedge sign is
the negative control. This test has passed and its receipts have been retrieved and audited.

## 4. Explicit potential charts and their gauge overlap

For a vector n with ell_n=p(n) nonzero, define

```
A_n = i_n G / ell_n.
```

The contraction identity and p wedge G=0 imply p wedge A_n=G. For two charts
n and m,

```
ell_m i_n G - ell_n i_m G = p wedge (i_m i_n G),
A_n - A_m = p wedge [i_m i_n G / (ell_n ell_m)].
```

Hence these chart representatives glue modulo the ordinary two-form gauge
parameter. They have denominators, but the preceding polynomial A_poly
shows that denominators are avoidable for the redundant seed itself.
Neither observation settles locality of the full source comparison.

## 5. Bounded implementation check

Prepared files:

- `cuda/scalar_null_covariant_seed.cu`
- `scripts/run_scalar_null_covariant_seed.py`
- `scripts/run_scalar_null_covariant_seed.sh`

The test uses covectors (1,1), (2,2), (5,3,4), and (13,3,4,12), padding the
remaining coordinates with zero. Both chart denominators p_0 and p_1 are
nonzero. Before these fibre tests it checks every coefficient of the global
quadratic sandwich identity. The fibre tests check:

1. N^2=0, N^T C N=0, and radical rank sixteen at three primes.
2. The complete antisymmetric gamma-four bilinear and its polynomial seed.
3. All 462 five-form closure rows and 165 three-form equation rows for all
   496 input pairs.
4. Both potential-chart reconstruction identities and their two-form gauge
   overlap, with denominators cleared.
5. Rank 84 of the selected 0ijk seed rows at three primes.
6. Detection of a deliberately changed seed coefficient.

The rank upper bound is 84: in a null covector basis, closure requires a
factor p, and co-closure removes the complementary null direction. Only the
third exterior power of the nine-dimensional screen remains. A rank-84 minor
therefore determines the full image dimension exactly at the tested points.

Signed-permutation gamma words avoid dense gamma multiplication. All
coefficient construction, contractions, Gram products, and modular ranks run
on the device. The host loads fixed inputs, orchestrates calls, hashes, and
serializes. The conservative seed bound is 32,768; the largest Gram bound is
`496*32768^2`, safely within int64. Bounds are gated before Gram arithmetic.
This bounded workload is not expected to sustain full GPU utilization after
completion, and no CPU coefficient fallback is supplied.

The runner requires two identical ordinary replays, a full memcheck replay,
and rank-kernel-only racecheck. It checks sanitizer payload equality as well
as report equality. The launch script shares the existing scalar-queue lock
and refuses to start while that queue holds it.

## 6. What must still be constructed

The source supersymmetry algebra over R has a polynomial radical ideal J
generated by the 32 elements Q(N e_alpha). Its square has the finite set of
496 pair generators, with left multiplication by the source algebra allowed.
This supplies polynomial source generators, not yet a complete source gauge
resolution. Relations among the redundant generators must be respected.

The next useful map is a polynomial supercharge action on the physical
curvature module containing Riemann, G_4, and the gravitino curl. Starting
from the covariant seed, that action should define the candidate comparison
on all source descendants. The required checks are:

- derive the curvature supercharge maps from the pinned component laws;
- verify the chain relation with the component curvature map;
- show preservation of Bianchi and Euler relations and on-shell closure;
- show that source-generator relations map to zero;
- identify the source kernel and give a local gauge presentation.

Only then can the fixed-fibre comparison be promoted to a claimed local
spacetime construction. The periodic radical presentation and polynomial
four-form seed are components of that proof, not substitutes for it.

## 7. A bounded gauge presentation for the four-form seed alone

There is a smaller gauge calculation worth separating from the full scalar
source resolution. On ordinary four-forms, put d=p wedge and delta=i_(p sharp).
The seed operator, apart from its factor two, is L=d delta. On the null cone,

```
d^2=delta^2=0,  d delta + delta d=0,
L d=0,  L delta=0.
```

At a nonzero null fibre, choose a complementary null covector n normalized
by i_(p sharp)n=1 and a nine-dimensional transverse screen W. A four-form
splits into

```
Lambda^4 W                       (126),
p wedge Lambda^3 W               (84),
n wedge Lambda^3 W               (84),
p wedge n wedge Lambda^2 W       (36).
```

L maps the third summand isomorphically onto the second and kills the rest.
The kernel therefore has dimension 246 and is exactly

```
ker L = im(d:Lambda^3 -> Lambda^4)
      + im(delta:Lambda^5 -> Lambda^4).
```

Indeed the first image consists of the second and fourth summands, while
the second image consists of the first and second. This is an explicit
polynomial gauge-generator map `(d,delta)` for the ordinary four-form seed
on the punctured null cone. It explains the rank 84 without a rank guess.

This paragraph does not assert exactness at the singular origin, a complete
resolution over the full affine coordinate ring, or a gauge presentation
for all scalar-source supercharge descendants. It also does not prove that
every ordinary four-form parameter comes from the constant gamma-four
spinor-pair map; that channel surjectivity requires its own Gram identity
if it is used as a completeness step.
