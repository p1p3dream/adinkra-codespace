# First excited 128: sheet, middle grade, and ordinary normalization

Scope: source and proof audit only. No selected 10240 column, new
physical row, or previous physical panel is evaluated.

## Actual deck and its middle-grade split

Keep the normal parameter square root t separate from the Clifford
splitting scalar c, with c²=−1. The trait deck fixes c and sends t
to −t. It acts on reference intertwiners as J(F)=S F A, where the
actual raw S multiplies count d by (−1)^d. In the 10240 input,
A has eigenvalue (−1)^(mu−5/2). Equivalently, choosing the
complex spin lift whose inverse has eigenvalue exp(pi i mu),
A is −i times that inverse. The scalar phase is essential:
the spin lift has square −1 and A has square +1. Reversing
the temporary spin lift changes its compensating scalar too;
using the uncompensated lift as J would be incorrect.

Raw S negates radical letters and fixes active letters, so it
takes the c-creators and their normalized duals to their
negatives at −c. Relative to the *same* original creator
chart this reverses j to 16−j. The normalizer also reflects
the p-perpendicular normal n, so it exchanges geometry 560
halves and changes the last source D5 weight sign. The exact
[character roster](../p05_117_excited128_source_preflight_20261209/roster.log)
satisfies this fixed-chart reciprocity in every branch and
degree. The separate check with switched abstract Fock chart
and geometry/source labels held fixed also reverses degree;
it is not the fixed-chart J. In literal native transport use
the qualified odd charge chart, not an even-half pair-only
converter.

In degree 8 there is no additional Hodge eigenspace solve.
The center acts on each chosen creator by −c (reverse choice
uses c); the exterior phase in degree 8 is 1 either way.
Thus the actual total center on degree 8 equals geometric
center there. On this spinorial sector Z²=−1; the normal
reflection gives S Z S=Z^(-1)=−Z. Therefore

    P_epsilon = (1+epsilon*c*Z)/2,
    J P_epsilon = P_(-epsilon) J.

This proves that either geometric half is a complement to its
mate, even though degree 8 itself is unchanged. On the marked
Fock1/geom0 convention the exact 17 middle multiplicities are
144−:2, 560+:3, 720+:4, 3696−:8. There are 76 directions in
degrees 0,2,4,6 and 17 in the chosen degree-8 geometry, so the
half-trace has a 93-dimensional domain. In other degrees
center projection on the geometry must take place before the
creator word; do not read its sign from total created center.

The checked algebra and character are new source controls.
The implementation of S and the normalizer on the **actual**
selected Morita factor are inherited from the [anchored
transport](../p05_full32_standalone_117_generic_transport-20261205.md)
and its [raw center calibration](../p05_117_spinor1408_scaling_20261209/vacuum-center.md).
A future 93-column proof must still bind the real frame,
including the correct native epsilon, actual compact geometry
transport and faithful good-prime reduction. No such frame is
constructed here.

## Ordinary mark and sign

The added vector leg on the extreme probe is ell, so contraction
by p_delta is 1 identically. Contracting with k and applying the
previous gamma detector gives the same unit ordinary transverse
spinor as the marked bottom probe, rather than a new spinor or
an uncalibrated charge-derived representative. On the matched
trait p=k−2delta ell and in the authenticated 352-slot
vector-major frame, write

    u = (e64+e97+i(-e65+e96))/2.
    z = 2(e64+e97+i(-e65+e96)).
    rho = (e64*+e97*+i e65*−i e96*)/8.

Here z is E'(0)u for E=KF and the actual matched trait, not
the smaller normal parameter used in the earlier spinor
comparison. The Rust check reads the literal archive, verifies
the field cycle, rho against all 352 Euler boundaries, z in
the Noether kernel, and rho(z)=1. The conjugate coefficients
written in rho define a complex-linear functional of the
argument; they do not mean complex conjugation of the argument.
Transport to the matched quotient uses the inherited specialized
chain comparison on cohomology. No ambient raw covector is
constructed here.

## Which rows represent the half-trace?

Momentum multiplication adds one power t to the bottom-spinor
reference, so the exponent is d+mu−5/2+2n on the deck-even
reference. At the marked boost mu=−5/2, A v*=−v*. For a raw
homogeneous-count coordinate its value on (F+JF)/2 is therefore
(1−(−1)^d)/2 times its value on F. At d=1,3 the low or
marked-middle representative may be read directly with no
extra 2, conjugation, or high mate evaluation. Their powers
are −4 and −2 at the constant order. At d=5 the sole visible
term is that same constant deck-even coefficient. The complete
necessary count grid under the selected comparison is in the
[receipt](receipt.json). The count-five support relies on the
actual count-preserving ordinary Clifford orbit, not the
character table or this ordinary comparator alone.

## Replay

From repository root:

    p=docs/11d-offshell-work/P05
    d="$p/p05_117_excited128_sheet_audit_20261209"
    r="$p/p05_117_excited128_source_preflight_20261209/roster.log"
    t="$p/p05_117_excited84_deck_audit_20261209.md"
    x=$(mktemp -d)
    CARGO_TARGET_DIR="$x/target" cargo run --release --locked --offline --manifest-path "$d/Cargo.toml" -- results/component_susy_euler_polynomial_v1/device.json.bin "$p/p05_117_spinor1408_ordinary_read_20261209/witt-ordinary-join.json" "$r" "$(shasum -a 256 "$r" | cut -d' ' -f1)" "$(shasum -a 256 "$t" | cut -d' ' -f1)" > "$x/receipt.json"
    cmp "$x/receipt.json" "$d/receipt.json"
