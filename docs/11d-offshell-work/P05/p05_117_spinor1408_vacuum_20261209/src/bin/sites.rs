use serde_json::Value;use std::fs;use std::collections::BTreeSet;
fn main(){let p=65521i64;let d:Value=serde_json::from_slice(&fs::read(std::env::args().nth(1).unwrap()).unwrap()).unwrap();let g=&d["gate"];let f=|k:usize,a:usize,v:usize|g[k][a][v].as_i64().unwrap();
println!("3 22 0\n3 24 1");for r in [1usize,3]{let weights:BTreeSet<Vec<i64>>=serde_json::from_value(d["weights"][r].clone()).unwrap();let mut choices=vec![];
 for u in 0..256usize{for t in 0..256usize{if (t.count_ones()+u.count_ones())%2!=1{continue}let ww=(0..4).map(|i|(f(0,i,128)-f(1,i,t)-f(2,i,u)).rem_euclid(p)).collect::<Vec<_>>();if weights.contains(&ww){choices.push((t,u));}}}
 for (t,u) in [(22,0),(24,1)]{if r==3{assert!(choices.contains(&(t,u)));}}choices.retain(|&(_,u)|u>=2);
 // Draw across the admissible interval, not just the first compact weight or right mask.
 let n=8;for j in 0..n{let(t,u)=choices[(2*j+1)*choices.len()/(2*n)];println!("{r} {t} {u}");}
 }}
