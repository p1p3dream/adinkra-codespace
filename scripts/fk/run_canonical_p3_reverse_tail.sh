#!/usr/bin/env bash
# Fill the far end of the same canonical diagnostic on the independent slot.
set -euo pipefail
[[ "$PWD" == /mnt/data/fk-p3-reverse-tail.* ]]
readonly canonical="$1" previous="$2" tested="$3" maps="$4" bank="$5"
[[ "$canonical" == /mnt/data/fk-resume-*/probe-output ]]
[[ "$previous" == /mnt/data/fk-p3-g30-compact-full.* ]]
[[ "$tested" == /mnt/data/fk-p2-compact-integrated.* ]]
readonly manifest_hash=69e105d5c01168c871a28d5940037c0f37dba5f86ee50ec428f37ad45c5e61a3
readonly binary_hash=9e37347ef679e4d991161709344b5f998c71296c89ca26a11bdd31b8c1fbfd7e
readonly binary="$tested/target/release/adinkra-codespace"
readonly manifest="$canonical/p3-production-manifest.json"
readonly legacy_log="${canonical%/probe-output}/production-resume.log"
test -d "$maps"
printf '%s  %s\n' "$manifest_hash" "$manifest" > manifest.sha256
printf '%s  %s\n' "$binary_hash" "$binary" > binary.sha256
sha256sum -c manifest.sha256
sha256sum -c binary.sha256
test "$(wc -l < late-bank.sha256)" -eq 36
(cd "$bank"; sha256sum -c "$OLDPWD/late-bank.sha256")
while read -r expected f; do
    [[ "$f" == results/adynkra_11d_second_momentum_20001_checkpoints/*.json ||
       "$f" == results/adynkra_11d_second_momentum_30001_checkpoints/*.json ]]
    test -f "$bank/$f"
    mkdir -p "${f%/*}"
    if ! test -f "$f"; then cp -n -- "$bank/$f" "$f"; fi
done < late-bank.sha256
sha256sum -c late-bank.sha256
(cd "$tested"; sha256sum -c cold-parity.sha256)
(cd "$tested/group27"; sha256sum -c balanced.json.sha256)
(cd "$tested/group23"; sha256sum -c second-group.json.sha256)
jq -e '.all_artifact_and_source_hashes_match' "$tested/cold-parity.json"
mkdir -p probe-output
cp -n -- "$manifest" probe-output/p3-production-manifest.json
cmp probe-output/p3-production-manifest.json "$manifest"
owner=$(cat "$previous/control.pid")
while ! test -f "$previous/publication.sha256"; do
    s=$(ps -p "$owner" -o stat= || true)
    if [[ -z "$s" || "$s" == Z* ]]; then
        test -f "$previous/publication.sha256" && break
        echo 'Predecessor did not publish'; exit 2
    fi
    sleep 30
done
(cd "$previous"; sha256sum -c publication.sha256)
test "$(cat "$previous/worker.exit")" -eq 0
jq -e '.group==30 and .completed_words==752' "$previous/publication.json"
unset ADYNKRA_P3_CANARY_MAX_WORDS ADYNKRA_P3_CANARY_MAX_BATCHES ADYNKRA_GPU_SPARSE_LEADING_HOOK
export LC_ALL=C ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS=1 ADYNKRA_P3_COMPACT_LEADING=1
export ADYNKRA_P3_FAST_RAW_ACCOUNTING=0 ADYNKRA_P3_GPU_I128_PACK=0
for g in $(seq 43 -1 31); do
    dest="$canonical/jobs/p3-g$g-mp012"
    touched() {
        [[ -e "$dest" ]] ||
        [[ -e "$canonical/jobs/p3-g$g-p0" || -e "$canonical/jobs/p3-g$g-p1" || -e "$canonical/jobs/p3-g$g-p2" ]]
    }
    while ! touched; do
        free=$(nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits | tr -d ' ')
        test "$free" -lt 13000 || break
        sleep 20
    done
    if touched; then echo "canonical owner already has group $g; skipped"; continue; fi
    current=$(tail -1 "$legacy_log" |
       jq -r '(.group.job_id // "") | try capture("^p3-g(?<ordinal>[0-9]+)-mp012$").ordinal catch ""' || true)
    if [[ "$current" =~ ^[0-9]+$ && "$current" -ge $((g-1)) ]]; then
        echo "canonical cursor is too close to group $g; skipped"; continue
    fi
    read -r -a ids < <(jq -r --argjson g "$g" '.jobs[]|select(.group_index==$g and .prime_index==0)|.global_ordinals|@tsv' "$manifest")
    test "${#ids[@]}" -ge 1
    test "${#ids[@]}" -le 3
    df -Pm . | awk 'NR==2{exit !($4>=12288)}'
    sha256sum -c binary.sha256 >/dev/null
    sha256sum -c manifest.sha256 >/dev/null
    sha256sum -c late-bank.sha256 >/dev/null
    echo "$(date -u +%FT%TZ) start private group $g columns ${ids[*]}"
    "$binary" adynkra-11d-second-momentum-p3-gpu-three-prime-worker "$g" "$maps" \
        "$PWD/probe-output" 0 12884901888 > "worker-$g.log" 2>&1 &
    p=$!
    echo "$p" > "worker-$g.pid"
    rc=0; wait "$p" || rc=$?
    echo "$rc" > "worker-$g.exit"
    test "$rc" -eq 0
    python3 audit_canonical_primal_p3_publication.py "$PWD" "$g" "${ids[@]}" > "publication-$g.tmp"
    mv "publication-$g.tmp" "publication-$g.json"
    sha256sum "publication-$g.json" > "publication-$g.sha256"
    echo "$(date -u +%FT%TZ) sealed private group $g"
done
