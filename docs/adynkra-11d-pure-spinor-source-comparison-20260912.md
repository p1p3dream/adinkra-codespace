# Pure-spinor source comparison after the component baseline

Status: a concrete source and a falsification pilot, not a new formulation.

## Source, not another on-shell target

Use the known scalar fermionic pure-spinor superfield Psi of ghost number3,
with pure-spinor coordinate ring

    R/I = Q[lambda_1,...,lambda_32] / (lambda C Gamma^a lambda).

The linear source differential is q=lambda D. Its equations are q Psi=0,
with gauge equivalence Psi~Psi+q Lambda. This is an equation-bearing source
before its equations are imposed. It is not the unconstrained Gates scalar
U, and its BV construction is not a traditional finite auxiliary-field
completion. The interacting theory in this language is already known.
[Cederwall section2](https://arxiv.org/abs/1001.0112).

## Reuse opportunity

The minimal free resolution over the unrestricted lambda polynomial ring
has the representation shape

    1 <- 11 <- 66 <- (231+32) <- 352 <- 352
      <- (231+32) <- 66 <- 11 <- 1.

The linear and quadratic entries can be related to component supersymmetry
and closure terms. Explicit d1,...,d5 formulas are printed in equation3.9;
the central tensor M is not expanded there. This offers a specific reuse
route for our already computed component Q, gauge homotopies and Euler
homotopy J, rather than a new general-purpose algebra platform.
[Eager-Hahner section3.2](https://link.springer.com/article/10.1007/s00220-022-04516-5).

The primary source diagrams are preserved in
results/pure_spinor_source_preflight_v1/{resolution,differentials}.png.
The source uses Euclidean conventions; our real Majorana basis and ordinary
coefficient-transpose model still need a convention and BV-pairing join.
The paper is not a certificate that arbitrary chosen component homotopies
already satisfy the higher coherence conditions.

## Pilot first, full coefficient check second

Regroup the existing constant component maps into the indicated slots:

    d1 ~ H3,
    d2 ~ H2,
    d3 ~ [Qg, HB],
    d4 ~ [HF; Qbf],
    d5 ~ J,

with ordinary-transpose candidates on the other side. Relative signs and
nonzero scales are not assumed to match the printed convention.

The necessary products tested in the pilot are

    H3 H2, H2 Qg, H2 HB,
    HB Qbf - Qg HF, HB Qbf + Qg HF,
    Qbf J, HF J.

The pilot evaluates32 basis spinors and8 deterministic dense spinors.
These are unrestricted commuting lambda values, not points constrained
to the pure-spinor variety: a free-resolution differential must compose
to zero over the full polynomial ring. All arithmetic is exact integer
GPU arithmetic. A nonzero residual is a valid counterexample to that
specific proposed identity. Zero samples are not a global identity proof.

Only if the pilot supports the regrouping should the next calculation
check every cubic and quartic lambda coefficient. Exactness of the full
resolution, its ring ideal and the actual component comparison are still
separate gates. Mere matching representation dimensions is insufficient.

## Initial guard correction

The first pilot stopped before composition testing because the J input
bound was incorrectly set to16. The verified fermionic receipt states
max_J_numerator=96, not6. Version2 permits128 for this input and preserves
the original failed source and logs. This does not loosen the global
signed64 dot bound: every evaluated entry is independently checked against
2^26, so sums of at most352 products stay below2^61 in absolute value.
The two-path comparison stays below2^62. No sanitizer error occurred.

## Pilot v2 result and exhaustive gate

All four modes passed: memcheck, synccheck, device and replay. The six
intended products vanish at all40 samples. The deliberately opposite sign
HB Qbf + Qg HF has160416 nonzero sampled entries. The payload digest is

    d49a449017b7ae85d1fc731a887f3b83a3676baaa97291feae9230fc384cb910

The exhaustive checker is now prepared. It expands all5984 cubic and52360
quartic commuting-spinor monomials, counting distinct factor partitions
with diagonal weight1 and off-diagonal weight2. An entrywise input-support
scan certifies the XOR grading used to omit structural zeros. Independent
monomial ranks and expected output-support counts check enumeration.
Successful products would establish a polynomial complex only. They would
not establish exactness, the comparison with the known minimal resolution,
the physical BV pairing, or Gates's scalar-superfield reduction.

## Global polynomial complex passed

All six adjacent products are now verified identically over the unrestricted
commuting-spinor polynomial ring. The exhaustive producer scanned82477296
input coefficients and evaluated42313272 structurally possible output
coefficients. The wrong-sign control has1093440 nonzero coefficients.
Both sanitizers, normal execution and replay passed with identical output.
All bindings were independently recovered and verified locally.

    payload: 0bddf850afab2b9d68ce8471f72ac204d56e99f8c5e1757dfd742e628965b86f
    validation: b15badf3630ad5575edf38210e22dd52b9a984e8ccc7246f76c20478f2aa81f0

The maps can be ordered as d1=H3, d2=H2, d3=[HB,Qg],
d4=[Qbf;-HF], d5=J. Ordinary transposes complete the polynomial complex,
using the already verified symmetry of J. This is not yet the physical
BV-adjoint convention. Minimal-generator independence is the next gate.
