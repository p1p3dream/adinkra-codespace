#!/bin/sh
# Verify saved receipts only. No solvers or physical probes.
set -eu
cd "$(dirname "$0")"
for m in ray19 volume19 free-65537; do shasum -a 256 -c "$m.sha256"; done
awk '
  FILENAME==ARGV[1] && $2==":" {gsub(/[)]/,"",$4); x[$1]=$4; next}
  FILENAME==ARGV[2] && $1=="pure" && $2==1 {
    if(!($3 in x)||x[$3]!=$5||seen[$3]++)exit 1
    n++
  }
  END {if(n!=64)exit 1}
' ten_v19cl.log ten_v19highest.log
awk '
  /^masks / { z=$2; b=$3; if ($5<1||(!z&&!b)||seen[z,b]++)exit 1
      if(!b) k=(z==20?1:2);else if(!z) k=3;else k=4+b%2
      if(!n[k]++ || $9<d[k])d[k]=$9
      if(!l[k]||$7<l[k])l[k]=$7
  }
  END{
   split("1 5 3 18 33",a);split("486267 2021824 8602034 9088301 6764464",p)
   split("128 1319 6468 6596 4217",q)
   for(i=1;i<=5;i++)if(n[i]!=a[i]||p[i]!=d[i]||l[i]!=q[i])exit 1
  }
' ten_v19exact.log
grep -Fx 'socle compact invariants [1, 0, 1, 1]' ten_wave3_socle.log
printf '%s\n' '64 pure Z comparisons; 60 first-action profiles checked.'
