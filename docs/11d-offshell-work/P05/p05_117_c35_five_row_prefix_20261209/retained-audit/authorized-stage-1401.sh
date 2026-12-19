#!/usr/bin/env bash
# Coordinator only. Supply an existing explicitly authorized ticket, never mint one here.
set -euo pipefail
umask 077
if [[ $# != 2 ]]; then echo "existing authorization file and independently supplied SHA-256 required" >&2; exit 64; fi
auth=$(realpath -e "$1"); h=$2
[[ $h =~ ^[0-9a-f]{64}$ ]] || exit 65; [[ $(sha256sum "$auth"|cut -d' ' -f1) = "$h" ]]
r=/tmp/p05-candidate-runner-durable.Q9HduXlR
p=/tmp/p05-portable-panel.LgJJZhyk
t=b579d22d0c988e40924a7f85bf20e5a5305606790186086a4f3f8889a50e3eb5
bin="$p/retained-audit/target/release/site1401_admit"
check(){ test "$(sha256sum "$1"|cut -d' ' -f1)" = "$2"; }
check "$r/one-shot-v2.sh" 61ae2be59bf85c6ea05aac37f221f7781995fb1ac39447e6151ebf3803acbf40
check "$bin" 02defe6430f57fb884f54bd7854e03fc730f4f641b18c964b5e2ac4473f12c05
check "$r/thirteen-row.json" "$t"
# v2 owns the exclusive compute lock and calls its final verifier before returning.
"$r/one-shot-v2.sh" "$r/thirteen-row.json" "$t" "$auth" "$h"
out=$(mktemp "$r/.rank-interpretation.XXXXXXXX"); trap 'rm -f "$out"' EXIT
"$bin" "$r" "$p" "$h" "$(cat "$r/candidate-final.digest")" "$(sha256sum "$r/admission.json"|cut -d' ' -f1)" > "$out"
sync -f "$out"
ln "$out" "$r/rank-interpretation.json" 2>/dev/null || cmp "$out" "$r/rank-interpretation.json"
sync -f "$r"
cat "$r/rank-interpretation.json"
