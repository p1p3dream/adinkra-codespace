# Generic fixed-target parent obstruction

The GPU calculation, two exact replays, full memory checks, and rank-kernel
race checks passed. The first 16 diagonal defects already give rank 320 at all
three primes. No fermionic common-kernel direction remains.

## Construction class

Fix the unextended linearized 11D component target `(h,A,psi)`, with the pinned
transformation laws and their usual gauge quotient. Before imposing Euler
equations that quotient has dimensions 175 bosonic and 320 fermionic at
nonzero momentum.

Allow arbitrary linear, constant-coefficient polynomial-local parent operators, arbitrary derivative
orders, and arbitrary parent Lorentz representations. Require an off-shell
source SUSY action, an even parent map, and strict intertwining of all 32
supercharges modulo the target gauge transformations. The source may have
its own gauge equivalences, provided the map respects them and the source
SUSY algebra closes on that quotient.

This is deliberately NOT every conceivable common-parent construction. It
keeps the target unchanged, excludes on-shell-only source identities, and
requires operator intertwining rather than closure only after Euler equations.

## Compact computational route

At `p=(1,0,...,0)`, let

```
D_a = 2 six_FB_a BF_a - 12 (C Gamma^0)_aa I.
```

For a strict parent map P, source closure implies `D_a P_fermion=0` for every a.
The stacked D_a have rank 320, so their common kernel is zero. Then the parent
has zero fermionic quotient image. Intertwining now gives
`FB_a P_boson=0`. For a charge with nonzero diagonal translation form,
`BF_a six_FB_a=6(C Gamma^0)_aa I` makes FB_a injective, so the bosonic quotient
image is also zero.

The executable computes prefix Gram ranks for 1,2,3,4,8,16,32 diagonal charges
and verifies that single-charge left-inverse identity. A full-rank integer Gram
at one prime already proves full column rank in characteristic zero. The
three-prime replay is an additional consistency check.

## Why this covers all local operator degrees

Gauge-fixed target maps are rational functions of momentum on the chart
`p_0 != 0`. A nonzero rank minor at the timelike point remains nonzero on a
Zariski-open set. Thus the parent quotient image vanishes throughout that
open set. Polynomial locality forces all gauge-invariant parent outputs to
vanish identically, not merely at the sampled momentum. No derivative-degree
cutoff, guessed regularity bound, or particular parent inventory enters this
argument.

This conclusion is physical triviality in the fixed target. It does not, by
itself, provide a polynomial source-gauge resolution or classify every gauge
representative of a zero-curvature operator.

## Independent structural check

At generic non-null momentum, the 32-supercharge translation form is
nondegenerate. A nonzero invariant image carrying the strict algebra is a
module for complex Cl32. The creation/annihilation construction with 16 pairs
identifies Cl32 with Mat(65536). Such an image has dimension at least 65536,
which cannot fit in the 495-dimensional component quotient. This supplies an
independent explanation of why an unchanged on-shell target cannot receive a
nontrivial strict off-shell parent image.

This is not a claim that 11D supergravity is impossible off shell. Auxiliary
fields change the target and its transformation laws. On-shell-constrained
sources and mass-shell-supported constructions also evade the generic-fiber
premise. Decomposition and physical irreducibility remain separate questions.

## Artifacts

- Source: `cuda/timelike_common_parent_obstruction.cu`.
- Runner: `scripts/run_timelike_common_parent_obstruction.py`.
- Queue: `scripts/run_fixed_target_certificates.sh`.
- Output directory: `results/timelike_common_parent_obstruction_v1/`.
- Payload `TIMEPAR1`: seven int64 Gram matrices[320,320], in prefix order
  `1,2,3,4,8,16,32`, row-major and little-endian.

## Exact prefix certificate

| First diagonal charges | Stack rank at each of three primes |
|---|---:|
| 1 | 145 |
| 2 | 180 |
| 3 | 215 |
| 4 | 224 |
| 8 | 256 |
| 16 | 320 |
| 32 | 320 |

Only the full-column-rank conclusion at 16 and 32 is needed for the theorem.
The smaller listed modular ranks are lower bounds unless separately supplied
with a matching characteristic-zero kernel certificate.

## Binding curvature-intertwining conditions to the quotient statement

The component F map in the saved report consists of the ambient Riemann
curvature, the full four-form curl, and the full gravitino curl, not an Euler
projection. In canonical time gauge at p=(1,0,...,0), the rows
`R_(0i|0j)`, `G_(0ijk)`, and `C_(0i)` recover respectively every `h_ij`,
`A_ijk`, and `psi_i`, up to the declared nonzero normalization signs.
Thus F is injective on the 55+120+320 field quotient at that point and on the
open chart p_0!=0 after rational gauge reconstruction.

Consequently a full operator system `F(D P-Q P)=0`, with these complete
curvatures and the matching source SUSY algebra, induces precisely the strict
quotient intertwining used above. This does not turn a partial h/psi row test
into a full system, and it does not apply if F was replaced by an Euler map or
a projected curvature that has a larger kernel. The actual operator contract
must be checked against these hypotheses before transferring the theorem.

The saved component formula reference is
`adinkra-codespace-gpu-f-descent/results/adynkra_11d_physical_component_k.json`.
Its field-level gauge map is not the still-unconstructed source prepotential
gauge map. No source gauge-for-gauge tower is inferred from this argument.

## Research stopping rule

Do not increase q, derivative order, or parent representation size merely to
look for a physically nonzero solution of this unchanged strict-target system.
The obstruction is target-side and independent of that inventory. A useful
next construction must explicitly change a hypothesis: add auxiliary target
fields and transformations, impose genuine source equations, or adopt a
different notion of morphism, such as SUSY compatibility with explicitly
tracked Euler homotopies. Such homotopies do not weaken strict gauge-curvature
invariance F K=0. Such a change needs its own mathematical
contract and must not be described as an exception to a stronger universal
claim that was never proved.
