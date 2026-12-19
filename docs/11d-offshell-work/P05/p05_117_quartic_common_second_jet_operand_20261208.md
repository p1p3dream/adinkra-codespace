# One common ordinary 165 first jet and joint 330/1430 second jet

Fix the literal w0=0 and w1=g(i_p v) of first-jet-operand.md. This receipt
constructs one common Spin-equivariant w2_base for that same g and
retains the homogeneous directions at both second-order slots.
No new ranks, enlargement, release action, dual replay, or A2 read.

The input is p tensor a with a=i_p v. Its 55 contraction vanishes
identically. For the 330 use the normalized embedding of x1234 as
one quarter of the alternating four deconcatenations. For the
traceless 1430 use x1 tensor x123; wedge and contraction both
vanish. These are actual highest labels, not ray-specific fits.

The literal pi Phi_eq,1 used the archived 1386-component blocks and
the bound spin frame. The six ordered words in each term contain
four backward homotopies, three BF maps, and one FB map with one
momentum. Both transposed blocks at C4 are ordinary transposes at the
same formal p. The separate vector, spinor, triple and momentum factors,
the super tensor convention, and the Euler denominators are bound by
the block/word receipts. For each highest target the free-frame
coefficient rows and a separate dependent literal row were read
exactly. The dependent values agreed after reconstructing the target
frames. Both B1 and the exterior product t*g are saved separately.

For Q0 w2_base = B1 + t*g, the exact result is:

| Channel | Nonzero B1 | Nonzero t*g | Nonzero RHS | Particular coefficients | Full frame equations | Homogeneous cochains |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 330 | 2034 | 2012 | 2011 | 25649 | 51715 | 9 |
| 1430 | 1359 | 934 | 1339 | 15568 | 28642 | 23 |

Every RHS deletion coefficient and every folded highest equation was
checked over Q. The 330 and 1430 rational frames are genuine by the
previously certified characteristic-zero multiplicities and frame bounds.
The highest-coefficient restriction is injective and the exterior
Koszul arrow is equivariant, so this verifies the identity on the full
two source modules. It is not merely a check on one momentum. The
homogeneous counts are kernel cochains, not counts of nonboundary
classes. Changes to w1 are a separate freedom and were not frozen in
any obstruction claim.

## Transport to the frozen unit graph

The source-side transport was checked literally in unit-input-pbw.json.
It decomposes z tensor x123 into the four displayed descendants in the
330 and 1430 and reconstructs all eight signed terms of z tensor a by
the three reflection pairs, with p=z=-raw e0 and the same a as the
dual receipt. No state from another unit ray is used.

The coefficient-side transpose graph-cubic-lambda-transport.json
binds every one of the 112 degree-three graph normal-form rows to
the corresponding signed PBW functional in the full Cartan degree-three
space. It uses 4224 exact independent descendants of the functional
ell0 which reads lambda_31^3, and 53495 nonzero transport coefficients.
Every graph row was obtained by literal substitution and rational
normal-form reduction of the raw cubic monomials, then back-substituted
with zero residual in all coefficient weights. This is an explicit
coordinate transport, not a rank of a primitive space. The underlying
graph basis is the frozen unit graph of the A2 and dual receipts.

To apply the bank, write F_ell(x)=(ell tensor 1) f(x), where f is any
of the saved intertwiners. For each symbol i in a PBW word use
F_(E_i ell)(x)=E_i^theta F_ell(x)-F_ell(E_i x). The seed F_ell0 on
a lowered highest source vector is just the corresponding exterior
lowering of the saved seed, since F_i ell0=0. Apply theta_raw=M xi
with the same signed polynomial-coordinate frame and sum the exact
bank coefficients. This fixes the transported graph cochain as a
circuit. The graph is a chain map because lambda and theta use
identical substitutions, so the symbolic graph identity follows.

The large exterior coproduct in this circuit has not been contracted
numerically. In particular no literal graph w2 slice, L evaluation,
Y3 normalization change, cubic response, or quartic scalar is reported.

## SHA-256

```
3e06c94ba5e26d6943bd609753d5ef363fb1f411c59952fae0a6398023ce19b0  first-jet-operand.md
8b4b760af69d4b2833d193ad9cb5113b89f15ddb89ac33cd208e234bbca0d3a1  g-165-highest.json
103172a685a1a12f3a43bf25c3519f35c6cb5143eb71d1a1c7820f48bfcc8f07  quad_frames.py
acec894eb7fdf102fd2d98800c72afe44b4575d7d4e60a4e08b3c76e26fb7a95  quad_blocks.py
40f88e6b1a5a4325d707164233d23c0ec3aebd15c85a2a747152a941fea81039  quad_coeff.cc
36d8563814f3ca30d511cc480b9777317f32feb7d6f58f4e83eedcc21560eb8a  quad_solve.py
f81e793052db19a969f0e14b29ba7682c6eca545dcd79d0606490e33cb7e8f6f  quad-blocks-bind.json
285022ee57bcf8c247f32c9d918714cbbadcc683bce4936798f108cb859977de  quad-330-frame.json
a779a77fbf0b717f3aae71399446fe54fa39620f2f3610a460468e39f04cf04a  quad-1430-frame.json
6c6af701d58030202e51c6e934cc7d53e4f978cd8bea440e67e402b03b6e8296  quad-raw-0.txt
57554ef1f1eba29fb1a0eb76292835d8b9987d7229f30f8ea6224f14e3d790e7  quad-raw-1.txt
80e8df89a06cc35937977c6bfdd173dc56b181987e4994e0cf1ca286a86a2ed6  quad-raw-2.txt
821e94557dae25ffb2bf6e76840d69890f5d13f119c32bb09b4e5914893ae1dc  quad-raw-3.txt
0aa0330e360fddd36d84ad3d16a9a8b1f4544b3bed6821f11eda59910a863f05  quad-raw-4.txt
c44eb834f4a1542afb356a69dab4b1ba5319142ae4b28a6f445378b702b7c6a0  w2-330-highest.json
3d5be24fd3ad0930bd9fa8890d041623f013c759879f44a20937de745da853ce  w2-1430-highest.json
5f2fbacdb47e1e8863d4d587c6e143abcce7bced08e94332154772689c75b09e  unit_input_pbw.py
ff014f6000b27452e34eb25c9680f26fad2af981772c15d34e7e3ada1c15adf7  unit-input-pbw.json
48ec7bcf3870ff13cc94a5625275b3c8d7703df8df72a82d79678e1e9745dc8b  graph_transport_bank.py
b33ecffbae5993b4f191e7cac68c37078a8310377e46110720779c73bf280c0f  graph-cubic-lambda-transport.json
```
