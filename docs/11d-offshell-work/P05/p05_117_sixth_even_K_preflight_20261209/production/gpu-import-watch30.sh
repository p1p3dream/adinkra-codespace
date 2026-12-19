#!/bin/sh
set -eu
cd "$(dirname "$0")"
R=$(cat remote.path)
H=7083b2776fe41a554eb3b1bde6ba32995d770ff683aa22a2cd3fe7b173729c48
P=$(cat repo)
mkdir gpu-import-watcher30.claim || exit 3
trap 'rmdir gpu-import-watcher30.claim' EXIT
mkdir -p gpu-batch-import inbox30
tab=$(printf '\t')
while [ ! -f final-b6-audit.json ]; do
 rsync -a --ignore-existing --include='*.tsv' --exclude='*' "stonkbot:$R/gpu-inbox/" inbox30/ || true
 for f in inbox30/*.tsv; do
   [ -f "$f" ] || continue
   IFS="$tab" read -r id rt sha src <"$f"
   case "$id:$rt" in *[!0123456789:]*) continue;; esac
   case "$sha" in *[!0123456789abcdef]*) continue;; esac
   [ "${#sha}" = 64 ] || continue
   case "$src" in /tmp/p05-rightword-gpu.*"/nodes/$id/$rt") ;; *) continue;; esac
   [ "$(basename "$f")" = "$id-$rt.tsv" ] || continue
   grep -q "^$id${tab}$rt${tab}1${tab}" gpu-batch30.tsv || continue
   d="gpu-batch-import/$id-$rt"
   test ! -f "$d/admitted.json" || continue
   mkdir -p "$d"
   rsync -a --ignore-existing --include='n*.json' --include='plan.json' --include='acceptance.json' --include='sparse-finish.json' --include='gpu-detector-audit.json' --include='gpu-stage.log' --exclude='*' "stonkbot:$src/" "$d/"
   test "$(shasum -a 256 "$d/acceptance.json" | awk '{print $1}')" = "$sha" || exit 5
   ./target/release/sparse "$P/results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin" - "$P/docs/11d-offshell-work/P05/p05_117_raw_count5_detector_20261209/first-equation-detector-v2.json" decic216.tsv "$id" "$rt" /dev/null K-roster.tsv "$H" >"$d/local-plan.json"
   cmp "$d/local-plan.json" "$d/plan.json"
   ./target/release/admit_gpu "$d" "$id" "$rt" 0 "$sha" "nodes/$id/$rt" >"$d/.admitted.$$"
   ln "$d/.admitted.$$" "$d/admitted.json"
 done
 sleep 20
done
