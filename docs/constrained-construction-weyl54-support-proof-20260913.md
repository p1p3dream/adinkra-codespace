# The fixed Weyl-observation quotient is not generically simple

## New result, not a direct-embedding rank replay

Let C_plus/minus be the existing two-constraint ordinary scalar sources and
let E be full linearized Weyl curvature of the normalized primitive theta16
graviton extraction. The row-generated quotient C/G_E observes at least TWO
inequivalent generic super-little-group multiplicity types. Consequently
this specific quotient is NOT generically simple.

This conclusion comes from actual extraction on constrained-source matrix
units, not the previous nine-minor obstruction to direct source embeddings.
It requires neither enumerating Q words nor computing a full quotient rank.

## Certified row convention

The primitive graviton norm is independently recomputed as N=1432569600.
The bound invariant extraction has row r54=h0^T/N. The inverse-dual Clifford
matrix is exactly

    F_r = Phi(h0)^T /(4096 N),
    r54(u) = trace(F_r Phi(u)).

All256 local inverse-dual trace checks,512 actual Q parity checks and353120
homogeneous-weight checks pass. The power4096 follows from the first doubled
weight4 and the65536-dimensional Clifford representation, not an assumed raw
transpose equality. The saved H0 SOURCE matrix is used without renormalization.
The gate independently verifies its relevant dual cells by quantizing RAW
h0 as PBW(D), including packed and sequential assembly.

In the saved input-major convention H[ui,vi]=Phi(h0)_(vi,ui), the matrix unit
X_(vi,ui)=1 has observation H[ui,vi]/(4096N). D constraints act on the OUTPUT
index vi. Both selected output sectors below lie entirely in the exact
kernels of M_plus, M_minus and N_constraint. Thus both units are in C_plus
AND C_minus. This is the essential restriction that an ambient H0 matrix
support claim alone would omit.

## Two exact witnesses

| Output shell | Input Fock state | Output Fock state | Input q | Output q | H0 value |
|---|---:|---:|---:|---:|---:|
| abs(q)=6 | 26758 | 40681 | 6 | -6 | -84480 |
| abs(q)=4 | 59522 | 48872 | 4 | -4 | -42240 |

Their normalized observations are respectively -84480/(4096N) and
-42240/(4096N), both nonzero. The independently computed raw dual PBW sums
are -1351680 and -675840, exactly16 times the corresponding H0 values.
The first has4 nonzero fixture contributions; removing coordinate187380
changes its sum to-1013760. The second has40 contributions; removing
coordinate125615 changes its sum to-647680. Independent recomputation
verifies both controls.

The complete1330520-cell saved H0 scan has56 nonzero cells with output
abs(q)=6 and6176 with output abs(q)=4. All odd input/output support is zero.
These counts are support counts, NOT multiplicity ranks.

The complete prior Fock character proves that no irreducible Spin(10) type
is shared between different absolute-charge shells. It includes the repeated
opposite-charge copies. Therefore nonzero support on these two whole shells
cannot be one diagonal mixture of equivalent copies. The Q/Lorentz row span
necessarily contains two inequivalent multiplicity types. The nonnull Weyl
symbol's nonzero54 image contains this normalized row, so the same conclusion
holds for the complete Weyl observation, not only the isolated highest row.

## Validation

All error counters vanish in all four modes, with identical report/payload:

| Mode | Wall seconds |
|---|---:|
| memcheck | 0.373422 |
| synccheck | 0.370952 |
| normal | 0.195416 |
| replay | 0.194213 |

Both sanitizer summaries report zero errors. GPU locking was used in every
stage. All scientific arithmetic is exact signed integer arithmetic on the
GPU; no finite-field extrapolation is involved.
Payload SHA256:
`5a75cb8d2f8661ccfb4e0dd0e52fd3bbd462d6fd23268dfb421b0276fbee236f`.

## Stop boundary

Do not run a larger row closure to prove generic simplicity for this E: the
bounded witnesses already exclude it. The full quotient rank is uncomputed.
Generic nonsimplicity does not decide local polynomial indecomposability.
A modified observation might select fewer types, but changing E changes the
problem and requires a new physical comparison.

Most importantly, G_E has NOT been established to contain the desired metric
gauge submodule. E killing a longitudinal lift at word length zero does not
prove every E Q_word kills it. The scalar gauge lift's particular combination
of the equivalent120 copies remains separate from this shell-support test.
No physical gauge quotient, action, off-shell completion, or irreducibility
result is claimed. Null and origin fibers are outside this generic diagnostic.
