# Minimal pure-spinor top-trace coordinate gate

Scope: construct a coordinate functional on the minimal zero-mode complex,
normalized on the existing top cohomology generator. This is NOT a regulated
non-minimal integral, an interacting coupling normalization, or irreducibility.

Primary source: https://arxiv.org/html/0912.1814v2, section 2.3, equations
2.9 through 2.12. The earlier checkpoint's section 2.2 reference is corrected.
The lambda-degree n coordinate-ring irreps are (0,p,0,0,n-2p),
0 <= p <= floor(n/2), as in equation 2.5. This inventory is source input,
not established by merely counting exterior weights.

First bounded gate: build all compatible highest-weight kernels of exterior
theta powers at (lambda,theta)=(6,10),(7,9),(8,8). Doubled orthogonal highest
weights are (n,n,n-2p,n-2p,n-2p). Use the canonical GPU weight-basis generator
and all five B5 simple raising maps. Independent assembly, modular rank lower
bounds, and exact integer kernel residuals should certify multiplicities over
Q. Export small highest-weight vectors, not an expanded invariant tensor.

Expected singlet inventory from the paper: 1,3,1. The middle multiplicities
are one (02003) and two (03001). Counts alone do not give differential ranks,
identify a trace functional, or prove that it kills exact states. Follow-on
work must build and verify the dual functional, its action on the differential,
and its normalization on the already constructed top source generator.

Implementation preflight v1 only reports weight dimensions. No trace claim.
All scientific basis and linear arithmetic runs on GPU. Compilation, launch,
file I/O, hashing, and documentation run on CPU. Tiny gates are not expected
to saturate the GPU, and artificial utilization is not an objective.
