# Literal common second-jet graph slice at exterior mask 65160

The exact graph slice w2-L-mask-65160.json stores all 112 degree-three
coefficient rows of the saved common w2_base and L=w2_base-A2. The
particular 330 and 1430 highest data were used together, on the same
p=-e0 and transverse a. The cached A2 was subtracted without rerun.
No homogeneous direction was changed. The 55 summand has zero
input contraction and was not assigned a cochain.

The graph exterior mask pulls back to 5,832 signed raw exterior
masks. The coefficient rows use the frozen 4,224-column PBW bank.
Of those original word scalars, 3,696 vanish by weight, 242 were
contracted by the direct transpose, and the remaining 286 by signed
Weyl-folded transpose, with no repeated committed word. For the fold,
the source input, exterior covector and lambda functional are
transformed by the same exact Weyl representative before reducing
the transformed functional in the same PBW bank. This reduces the
maximum word height on that suffix to 15. The old run was allowed
to finish its current pass before the fold used its checkpoint.

All transpose arithmetic was integral through the shared denominator
250822656000, with checked integer accumulator bounds or arbitrary
precision. The signed control checked the [4,4] word by direct forward
expansion into the two nonzero terms and a zero term. Flipping the
mixed sign changes the result. The two words [4,4,3] and [4,3,4]
were checked separately against their forward expansions, with
distinct values; reversing the first to [3,4,4] gives zero. A
nontrivial folded overlap reproduced the previously committed word
1066 exactly. The sparse accumulator change also passed a separate
500,000-update signed integer reference comparison.

The nonzero support is 14 graph coordinates in both w2_base and L.
On x(16)^3 the residues modulo 65521 are w2_base=3812, A2=16282
and L=53051. Exact rational coordinates, including all zeros,
are in the JSON. This is one literal exterior slice, not either
trace. It does not impose the cubic equation or establish a
quartic scalar or cohomology class; the same Y3 normalization must
be used for c and k before the common cubic elimination.

## Artifact SHA-256

```
e23207698114f352cbc7c68047f1dde85728c51a67a40b1550789c373e6a7f06  common-second-jet.md
c16074d0639d2c9c92085ab8b080f217a9216adbe74fa7542405035970992c58  A2-mask-65160.json
6529081e8b1a06c78e5bf06a28b1dd6bd7ff55db317bf821bf1ce5fbec98829e  slice_plan.py
ae76dabbfd3f6415787770bda9a068a43943a4f9ed95f9715197c966b24a3ced  slice-plan.txt
f512bc1062b84d9604e66f04cbbb2274ad10d3c8a9e531f2fce44b14ae842423  slice_transpose.cc
75c84934e76a5f1cab6cabd291ad7853c0f48cd9861784844097572bde1b65f7  slice_transpose_fast.cc
1344c096ade76e9ac4a701e821b546587f72e6646e37a6478386fb4d3384913f  slice_transpose_flat.cc
0e6adff35355a55491cf5929512fdec16a95c1e36cae99c4e3bb4a0b5956b5ec  flat_control.cc
e70b4629075af8a371c3a6877f9214993c1e7f853251dc39634c9fc9c0cbde1e  flat-control.txt
6f924c742343dd1f6c3e46f34d978b7a1948db051cab257d82b0464bdff539cd  slice_sign_control.py
b85662964a98865509ee199d9673d3f9b1d72f2d85f1c2a225f7e192793aedda  slice-sign-control.json
baf503c664c02c0b3bd0b75d7d758a374d1486eba40e901a2bbe33a42abd6e0d  slice_fold_plan.py
eca6fb28e405072f6a5d5f2e9c692489d6324e8c2663da279295165ed3995c31  slice-fold-plan.txt
22bf6e010992a6a2855dc5ecd28a4e929c953ccce1a891e1f63b6f9865dacc09  slice_transpose_fold.cc
9e7538c8c04d318c9510aba3d5b9b327378bdc0cab8d9941049f295cb5c8655f  slice-fold.log
ea62c55dc5a4d8a1ed4178f52292635bd5fa9fb78ea99ba71cf0345a15415074  slice-PBW-values.txt
7f895a958995ab846785d0b750c3bacd19c6f06b5bc2b1db1710c7fe02e92bbb  slice_finish.py
57b2f05196942ea1fa69be68f0b7393fa8793611e3d9969a49fae65684ebbe86  w2-L-mask-65160.json
```
