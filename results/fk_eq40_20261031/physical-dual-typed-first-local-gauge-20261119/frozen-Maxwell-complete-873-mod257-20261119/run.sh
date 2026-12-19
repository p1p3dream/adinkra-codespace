#!/bin/bash
set -euo pipefail
trap 'echo "terminated in phase ${phase-unset} line $LINENO"' ERR
Q=$1
prior=/tmp/fk-Maxwell-degree31.OeahQ6
rank="$Q/H23-frames/rank353"
export TMPDIR="$Q/temp" FK_RANK_PIVOTS=1
phase=route-compilation
g++ -std=c++17 -O3 scripts/compile_frozen_Maxwell_weighted_routes.cc -o compile-routes
for p in p4-scalar p3 p4 p5 p6 p7 p8 p9; do
  echo "compile $p"
  if [ "$p" = p3 ] && cmp -s p3/source-keys.u32 ../Maxwell-176-D23/source-keys.u32 && cmp -s p3/A3-words.u32 ../Maxwell-176-D23/A3-words.u32 && cmp -s p3/B-imag.i32 ../Maxwell-176-D23/B-imag.i32; then
    for file in A3-routes.bin A3-route-offsets.u64; do
      test -e p3/$file || ln -s "../../Maxwell-176-D23/$file" p3/$file
    done
    cp ../Maxwell-176-D23/route-compile.json p3/
  else
    ./compile-routes "$p" >"$p/route-compile.json"
  fi
done
phase=await-current-exact-replay
pid=$(<../Maxwell-D23-exact-pivots/full-verify.pid)
while :; do
  st=$(ps -p "$pid" -o stat= || :)
  if [ -z "$st" ] || [[ "$st" == Z* ]]; then break; fi
  sleep 5
done
phase=correct-quartic-scalar
python3 -u scripts/run_frozen_Maxwell_complete_packet.py gpu "$prior" "$prior" p4-scalar weighted-rows.npz .
python3 -u scripts/seal_frozen_Maxwell_complete_packet_mod257.py corrected_quartic ../Maxwell-D23-quartic p4-scalar corrected-quartic
python3 -u scripts/run_frozen_Maxwell_D23_quartic.py join ../Maxwell-D23-quartic/rank25 ../Maxwell-176-D23/out257-D23 ../Maxwell-D23-expanded corrected-quartic
n=$(python3 -c 'import json;print(len(json.load(open("corrected-quartic/rank353-plan.json"))["labels"]))')
"$rank" 353 "$n" corrected-quartic/constraint353.u16c 1 > corrected-quartic/constraint353.log
"$rank" 353 "$((n+1))" corrected-quartic/with-top353.u16c 1 > corrected-quartic/with-top353.log
python3 -u scripts/run_frozen_Maxwell_D23_quartic.py seal corrected-quartic
phase=complete-matter-bands
for p in 3 4 5 6 7 8 9; do
  case "$p" in
    3) src=../Maxwell-176-D23 ;;
    4|5|6|7) src="../H$((31-2*p))-frames"; test -e "$src/transfer.done" ;;
    *) src=. ;;
  esac
  echo "GPU stage p$p"
  python3 -u scripts/run_frozen_Maxwell_complete_packet.py gpu "$prior" "$prior" "p$p" weighted-rows.npz "$src"
done
phase=rank-and-witness
python3 -u scripts/seal_frozen_Maxwell_complete_packet_mod257.py join . upper13.json ../Maxwell-176-D23/out257-D23 corrected-quartic rank
n=$(python3 -c 'import json;print(len(json.load(open("rank/full-rank-plan.json"))["labels"]))')
for k in 0 1 2; do
  modes=(constraint with-top with-bottom); n0=${modes[k]}
  "$rank" 873 "$((n+k))" "rank/$n0.u16c" 1 >"rank/$n0.log"
done
python3 -u scripts/seal_frozen_Maxwell_complete_packet_mod257.py seal rank
touch completed
