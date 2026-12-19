# Marked ordinary TT detector for the bottom 1144

The [geometric preflight](../p05_117_bottom1144_preflight_20261209.md)
marks V* = (ell wedge x)^2. The authenticated
[Witt join](../p05_117_spinor1408_ordinary_read_20261209/witt-ordinary-join.json)
gives k=(e0−e1)/2, ell=−(e0+e1), and x=(e2+i e3)/2. The
ordinary bosonic equation coordinates have length 231, with 66
lexicographic upper symmetric metric coordinates followed by 165
form coordinates (wire size 232). The 352-dimensional face belongs
to the separate fermion sector, not the TT detector.

Double contraction of V* with k yields the TT field h=x². In
zero-based native independent coordinates it is
(e21+i e22−e30)/4. On the matched trait p=k−2δell, the
[normalized central arrow](../p05_full32_pure_spinor_full_first_normal_transport-20261203.md)
is E_h=−KB_h/4. Thus the literal first-normal equation comparator
is z=(e21+2i e22−e30)/4. The factor of 2 at 22 belongs to the
equation covector on independent off-diagonal metric coordinates.
With e^j now denoting the dual of coefficient slot j, use

    rho = e^21 − i e^22 − e^30.

The pairing rho(z)=1 is exact. Equivalently rho pairs the TT
equation tensor against y² for y=e2−i e3, after accounting for
the independent-coordinate dual basis. The unramified ordinary
trait with p²=−δ would give z/4, not z.

[Receipt](receipt.json) checks all 44 TT basis vectors against
the complete null bosonic Euler matrix on both sides, confirms
their independence modulo actual gauge at k, and checks the
matched-trait normal response against 66 nominal Noether gauge
columns (56 effective). The gauge test is specialized at k.
This is an archive arithmetic test, not a physical pole or a
claim that a regular 1144 intertwiner exists.

Under the [matched puncture comparison](../p05_full32_standalone_117_punctured_null_review-20261208.md),
let j identify the actual selected matched equation quotient
with ordinary H4, using the inverse of the specialized
finite polynomial comparison on cohomology. Use rho∘j on the
actual quotient. The ambient comparator is the literal finite
circuit Phi(k) z. The archived chain identity implies boundary
annihilation of this pulled-back functional on cohomology;
it does not make rho itself an ambient raw coordinate row.
No expanded ambient 117 pullback or new physical read is required
for this definition.

    p=docs/11d-offshell-work/P05
    d="$p/p05_117_bottom1144_ordinary_read_20261209"
    scratch=$(mktemp -d)
    CARGO_TARGET_DIR="$scratch/target" cargo run --release --locked --offline --manifest-path "$d/Cargo.toml" -- results/component_susy_euler_polynomial_v1/device.json.bin "$p/p05_full32_ordinary_unramified_smith-20261203.json" "$p/p05_117_spinor1408_ordinary_read_20261209/witt-ordinary-join.json" > "$scratch/receipt.json"
    cmp "$d/receipt.json" "$scratch/receipt.json"
