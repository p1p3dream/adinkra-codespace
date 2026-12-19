#![allow(dead_code)]
include!("../primitives.rs");
include!("../series.rs");
include!("../khat.rs");
fn main(){
 let ar:Vec<_>=std::env::args().collect();
 let b=pin(&ar[1],"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
 let g:Vec<M>=(0..11).map(|s|m(|i,j|{let k=72+2*(1024*s+32*i+j);i16::from_le_bytes([b[k],b[k+1]])as i64})).collect();
 let z=m(|_,_|0);let mut a=vec![(g[0],z,z,0,0)];
 for k in 2..6 {for t in [-2,2]{a.push((m(|i,j|g[k][i][j]+t*g[k+5][i][j]),z,z,0,0));}}
 let qs=a.iter().map(|x|mul(&x.0,&x.0)[0][0]).collect::<Vec<_>>();
 let bank=pin(&ar[2],"5554806f8dd5e3c2599bf8dc94ca9fede1de458a4660280fbbb661373203df61");
 let mut rows=std::collections::BTreeMap::new();
 for l in std::str::from_utf8(&bank).unwrap().lines().skip(1){
  let b=l.split('\t').map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>();
  rows.entry((b[0] as usize,b[1] as usize,b[2])).or_insert_with(std::collections::BTreeMap::new).insert(b[4] as u16,b[5]);
 }
 for ((i,j,t),w) in &rows{
   let v=m(|r,c|a[*i].0[r][c]+t*a[*j].0[r][c]);
   assert_eq!(kh(&v,&a,&qs),*w);
 }
 assert_eq!(rows.len(),81);
 assert_eq!(rows.values().map(|w|w.len()).sum::<usize>(),10344);
 for l in 0..=4{assert_eq!(series(1,4,l)[0],rat(1,pw(2,4+l)*fac(l)));}
 assert_eq!(series(1,0,0)[1],rat(-4,1));assert_eq!(series(1,0,0)[2],rat(41,4));assert_eq!(series(1,0,0)[3],rat(-85,4));
 println!("PASS: 81 archival Khat banks / 10344 keys; grade4 leading normalization and scalar series controls");
}
