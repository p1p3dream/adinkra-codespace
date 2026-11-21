# Global superspin origin, Tor, and free-resolution interface gate

September 13, 2026. This is a premise audit and the smallest exact next gate.
No computation was launched and no existing result or seal was changed.

## 1. What is known, and what is not

Let

    A=Q[p_0,...,p_10]/(p^2),   m=(p_0,...,p_10),

and let `N` be one actual two-constraint source-image module used by the
sealed global superspin selector. Combine the 32 slash rows and 165
three-form rows into the polynomial module map

    Sigma:N -> N^197.

The sealed theorem proves that `ker Sigma` restricts on
`Spec(A)\{m}` to the canonical rank-256 physical bundle. It does not decide
any of the following at `m`:

1. whether the raw polynomial kernel is the saturation of that bundle;
2. whether origin-supported torsion of `N` is killed by `Sigma`;
3. whether the closure is locally free of rank 256;
4. whether taking the kernel commutes with the origin fiber.

There is a canonical finite answer after a closure convention is chosen.
Put

    T=H^0_m(N),                 N_tf=N/T,
    K=ker(Sigma:N->N^197),
    K_sat=(K :_N m^infinity),
    K_tf=(image(K) :_(N_tf) m^infinity).

`K_sat` and `K_tf` have the same restriction to the punctured cone, but

    0 -> T -> K_sat -> K_tf -> 0.

The raw selector gives the desired saturated closure inside `N` exactly when

    D=K_sat/K=0.

Equivalently, `D` is the image of `Sigma|K_sat` in the origin-supported
module `T^197`. Passing to `N_tf` first makes `K_tf` saturated because its
quotient embeds in the torsionfree module `N_tf^197`.

Thus the selected bundle does extend as a finite saturated coherent module,
a fact already implicit in the closure theorem. It is not presently proved
to extend as a rank-256 vector bundle, and the raw polynomial selector is not
presently proved to equal that closure. Specializing `Sigma` at `p=0` cannot
settle either question.

## 2. Exact presentation required before arithmetic

Export a finite graded presentation

    F_1 --R--> F_0 -> N -> 0

for each sign branch. For every selector component export a homogeneous lift
`D_a:F_0->F_0` and a relation homotopy `H_a` satisfying

    D_a R=R H_a.

These identities are mandatory. A matrix acting only on ambient scalar
coordinates, a factored generator list without its relations, or fixed-null
fiber matrices do not define `Sigma` on the presented module.

With `D=(D_1,...,D_197)`, form the block map

    B=[D,-diag(R,...,R)]:F_0 plus F_1^197 -> F_0^197.

The projection to `F_0` of `ker B`, modulo `im R`, presents `K`. Standard
Schreyer or mapping-cone syzygies give its relation matrix without treating
the 197 targets as independent physical fields.

The current repository does not contain these prerequisites. In particular:

- the global selector seal has an analytic receipt and no presentation
  matrix;
- the physical-socle actual-source seal explicitly leaves whole specialized
  injectivity and whole image-lattice equality unproved;
- the physical-bundle closure seal leaves its origin fiber unidentified;
- the known Betti tables are for the separate physical curvature section
  module, and their higher differential matrices were not exported;
- the scalar source saturation and gauge bounds do not supply the relation
  matrix of this actual selected source-image module.

Consequently an implementation now would have to invent missing relations.
No executable or GPU launch is justified yet.

## 3. Smallest exact decision calculation

Once the presentation and selector homotopies exist, compute in this order.

### A. Origin torsion and saturation defect

Iterate exact graded module colons

    L_(j+1)=(L_j : m)=intersection_i (L_j : p_i)

until a proved regularity bound forces stability. Apply this first to zero in
`N` to obtain `T`, then to `K` to obtain `K_sat`. Export the complete Hilbert
series of `T` and `D=K_sat/K`, not only their total dimensions.

`D=0` proves that the raw selector already gives the saturated closure.
`D!=0` identifies the exact origin-only correction. If `T!=0`, `K_sat`
cannot be a locally free extension, so local freeness must be tested on
`K_tf`.

### B. Local freeness at the vertex

For a presentation of `K_tf`, use either equivalent certificate:

    Fitt_256(K_tf)_m=A_m and Fitt_255(K_tf)_m=0,

or the beginning of its minimal local resolution

    beta_0^A(K_tf)=256,         beta_1^A(K_tf)=0.

The generic rank 256 is already sealed. Over the local ring `A_m`, these
conditions prove that `K_tf,m` is free of rank 256. A positive
`beta_1`, or `beta_0>256`, proves that the closure is singular at the origin.
The previously sealed curvature-module Betti sequences are a comparison
control only, not expected values for this source embedding.

### C. Kernel base change

Put `Sigma_0=Sigma tensor_A k`. Use the free presentations to compute the
natural map

    K tensor_A k -> ker(Sigma_0:N tensor_A k -> N^197 tensor_A k),
    k=A/m.

Export both defects

    delta_inj=dim ker(K tensor k -> N tensor k),
    delta_surj=dim ker(Sigma at m)/image(K tensor k).

They are the relevant Tor boundary spaces from the presentation and mapping
cone. Both must vanish before the pointwise origin kernel may be identified
with the fiber of the global kernel. Merely reporting the rank of the
specialized equation matrix omits these Tor terms.

### D. Free-resolution interface

If local freeness fails or a gauge resolution is required, compute a minimal
`Q[p]`-free resolution of the chosen closure first. It is finite by Hilbert
syzygy. Record its actual differential matrices and Betti degrees. Then use a
certified null-homotopy for multiplication by `p^2` to construct the
hypersurface `A`-resolution and its eventual two-periodic tail. The existing
physical-curvature regularity receipt is a positive control for this
Shamash interface, not a substitute for the new differentials.

## 4. Bounded GPU-first implementation plan

1. **CPU preflight only.** Validate every incoming seal, grading, branch,
   relation identity `D_aR=RH_a`, and source/target dimension. Derive a
   rigorous terminal degree from the exported presentation or a proved
   regularity bound. Do not infer it from several stable degrees.
2. **Block construction.** Generate sparse homogeneous blocks by momentum
   degree, parity, and Spin(11) type. The degree-`d` scalar monomial count is
   `binomial(d+10,10)-binomial(d+8,10)`, so preflight can give exact entry and
   memory bounds before allocation.
3. **GPU discovery.** Run sparse modular echelon, kernel, intersection, and
   colon blocks at three fixed good primes. Reuse representation blocks and
   the factorized Q/Lorentz circuits. Never materialize the full `2^32`
   exterior module or dense `197`-copy target.
4. **Exact certification.** Export pivots, nullspace generators, relation
   coefficients, Hilbert coefficients, and mutation witnesses. Reconstruct
   over `Q` and verify every original relation and every kernel equation.
   Modular rank agreement alone is not a characteristic-zero certificate.
5. **Stopping receipt.** Require zero unprocessed graded blocks through the
   proved regularity bound, stable colon modules, `D`, Fitting or Betti data,
   and both base-change defects. Report plus and minus branches separately.
6. **Execution discipline.** After independent review and successful remote
   compilation, check for a live duplicate and acquire the shared GPU lock.
   Only then run memcheck, synccheck, normal, and byte-identical replay. Keep
   peak allocation below the reviewed RTX 4090 budget.

## 5. Decision boundary

The next work item is not another fixed-null rank computation. It is the
finite graded presentation of `N` plus the 197 relation-preserving selector
lifts. Until that exists, the exact answer is:

- the physical rank-256 bundle has canonical finite saturated closures;
- equality with the raw selector kernel at the origin is open;
- local freeness and kernel base change at `p=0` are open;
- no existing receipt supplies the missing Tor or Fitting computation.
