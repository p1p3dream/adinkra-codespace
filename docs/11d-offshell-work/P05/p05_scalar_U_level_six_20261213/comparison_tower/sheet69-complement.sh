#!/bin/sh
# Restrict the pinned reverse reader to the omitted part of one saved row.
set -eu
cd "$(dirname "$0")"
src=../../p05_117_transverse_restriction_20261212/regular/ward_spinor
w=../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests
seed=../../p05_117_vertex_exact_thresholds_20261209/D_eta-single117-equation.json.gz
shasum -a 256 -c sheet-wave117.sha256 >/dev/null
(cd "$src" && shasum -a 256 -c audit.sha256 >/dev/null && shasum -a 256 -c decision.sha256 >/dev/null)
o=$(mktemp -d)
mkdir "$o/src"
cp "$src"/Cargo.toml "$src"/Cargo.lock "$src"/rows.log "$src"/source.rs "$src"/audit.log "$o/"
cp "$src"/src/main.rs "$src"/src/native.rs "$src"/src/fock.rs "$o/src/"
{
  sed -n '/const COEFF:/,/^    ];/p' sheet117_even.rs
  sed '/    println!("reverse pivots rows/,$d' "$src/src/audit.rs"
  cat <<'RS'
    let old=format!("reverse pivots rows {ri:?} columns {ci:?}");
    assert_eq!(Some(old.as_str()),include_str!("../audit.log").lines().next());
    assert!(ri.contains(&69));
    let ri=[69usize];
    assert_eq!(ids[69],(0,246,65527));
    assert_eq!(rows[69].len(),65);
    let used:Vec<_>=(0..65).filter(|&j|COEFF[j]!=0).collect();
    assert_eq!(used.len(),43);
    let partial=|old:bool|used.iter().filter(|j|ci.contains(j)==old)
        .map(|&j|COEFF[j]*rows[69][j] as i128).sum::<i128>();
    let (a,b)=(partial(true),partial(false));
    let ci:Vec<_>=used.iter().copied().filter(|j|!ci.contains(j)).collect();
    assert_eq!(ci.len(),18);
    println!("row {:?} omitted indices {ci:?}",ids[69]);
RS
  sed -n '/    let c = src::columns(true)/,/    assert!(neg > 0);/{ /    assert!(neg > 0);/!p; }' "$src/src/audit.rs"
  cat <<'RS'
    let part=|q:usize|ci.iter().enumerate().map(|(i,&j)|COEFF[j]*matrices[q][0][i] as i128).sum::<i128>();
    assert_eq!(part(0),b);
    let dropped=ci.iter().enumerate().filter(|&(i,&j)| (COEFF[j]*matrices[0][0][i] as i128).rem_euclid(65521)!=0).count();
    assert_eq!(dropped,18);
    println!("single source omission changes signed read in {dropped}/18");    assert_eq!(a+b,-6495942);
    assert_eq!((a+b).rem_euclid(65521),56158);
    println!("matched 18/18; sign mutation changes {neg}; stencils {} terms {cost} visits {visits}",raw.len());
    println!("p=65521 old25 {a} reverse18 {b} complete {} residue {}",a+b,(a+b).rem_euclid(65521));
    println!("p=65537 omitted part only {}",part(1).rem_euclid(65537));
}
RS
} >"$o/src/audit.rs"
export CARGO_TARGET_DIR="$o/target"
cargo build -q --offline --locked --release --manifest-path "$o/Cargo.toml"
"$o/target/release/spinor-ward" "$w" "$seed" verify
