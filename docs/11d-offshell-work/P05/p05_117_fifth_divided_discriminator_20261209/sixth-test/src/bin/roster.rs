use std::collections::BTreeSet;
fn main() {
  for jet in [5usize,6] {
    let mut coarse=BTreeSet::new();let mut raw=0;
    for k in 0..=jet {for u in 0..=jet-k {let scale=jet-k-u;let d=u+2*k;assert_eq!(d+u+2*scale,2*jet);raw+=1;}}
    println!("even={jet} pre-resummation rail-count classes={raw}");
    for n in 0..=jet-4 {let available=2*jet-8-2*n;let mut nsplit=0;let mut reachable=BTreeSet::new();
      for k in 0..=jet-n {for ld in 0..=8 {for rd in 0..=available{for ru in 0..=available-rd {
        if ld+rd>jet+k-n || 8-ld+ru>jet-k-n{continue}
        let x=jet+k-n-ld-rd;let y=jet-k-n-(8-ld)-ru;
        assert_eq!(x+y+rd+ru,available);assert_eq!(2*k,(ld+rd+x)-(8-ld+ru+y));
        nsplit+=1;coarse.insert((k,n,ld));reachable.insert((k,ld));
      }}}}
      println!("normal={n} coarse={} explicit-splits={nsplit}",reachable.len());
    }
  }
}
