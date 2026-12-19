#!/usr/bin/env bash
# Direct characteristic-zero verification, independent of reconstruction fields.
set -euo pipefail
base=$(realpath "$1")
bank=$(realpath "$2")
candidate=$(realpath "$3")
out=$(realpath -m "$4")
cd "$base"
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=4
fit=mod257/fit
pivot=normalized257/common-pivots.json
test -s "$candidate"
python3 -u kit/verify_frozen_flat30_donor_rows.py "$fit" anchor "$out/donor-rows.json"
python3 -u kit/verify_frozen_flat30_rational_roots.py "$candidate" anchor signed signed "$pivot" \
    "$fit/source-keys.u32" "$out/signed-root-verifier.json"
python3 -u kit/verify_frozen_flat30_rational_factored.py kit "$bank" "$fit" anchor/layout.json \
    "$candidate" "$out/signed-root-verifier.json" "$out" --operator-cache normalized257/full-exact-operator
jq -e '.all_signed_roots_verified and
       (.signed_root_checks.H24.rows + .signed_root_checks.scale25.rows == 1028130)' \
   "$out/signed-root-verifier.json" >/dev/null
jq -e '.characteristic_zero_lift_verified and .typed_total_rows==509964 and
       .weighted_literal_A3_rows==207784 and .weighted_literal_metric_rows==71759 and
       .literal_nonzero_residual_rows==0 and .nonzero_normalization_rows>0' \
   "$out/literal-factored-exact.json" >/dev/null
sha256sum "$candidate" "$out"/{signed-root-verifier,donor-rows,literal-factored-exact}.json \
    > "$out/checks.sha256"
