use std::{collections::{BTreeMap as B,BTreeSet},fs};
fn row(l:&str)->Vec<i64>{l.split_whitespace().map(|t|t.parse().unwrap()).collect()}
fn main(){
let a:Vec<_>=std::env::args().collect();
let mut f=vec![B::new();81];let mut nodes=vec![];for i in 0..9{nodes.push((i,i,0));}for i in 0..9{for j in i+1..9{for s in [-1,1]{nodes.push((i,j,s));}}}
let mut masks=BTreeSet::new();
for l in fs::read_to_string(&a[1]).unwrap().lines(){let v=row(l);let id=v[0]as usize;assert_eq!(nodes[id],(v[1],v[2],v[3]));let m=v[4]as u16;assert_eq!(m.count_ones(),8);masks.insert(m);assert!(f[id].insert(m,v[5]).is_none());}
let n:i128=f[0].iter().map(|(m,a)| {let bar=m.reverse_bits();let b=f[0].get(&bar).copied().unwrap_or(0);let phase=(0..16).filter(|i|m>>i&1!=0).map(|i|(i&5usize).count_ones()).sum::<u32>();i128::from(*a)*i128::from(b)*if phase%2==0{1}else{-1}}).sum();assert_eq!(n,546*2097152i128.pow(2));eprintln!("signed native Jhat(0) trace norm 546");
let mut coefs=B::new();let mut controls=0;let mut bad_cross=0;
for m in masks{let v:Vec<_>=f.iter().map(|b|*b.get(&m).unwrap_or(&0)).collect();let d:[i64;9]=v[0..9].try_into().unwrap();
let q=[1,-2,2,-2,2,-2,2,-2,2];assert_eq!((0..9).map(|i|2*d[i]/q[i]).sum::<i64>(),0);
let mut xy=vec![];
for i in 0..9{for j in i+1..9{let r=9+2*xy.len();assert_eq!(v[r]+v[r+1],2*(d[i]+d[j]));assert_eq!((v[r+1]-v[r])%2,0);let a=(v[r+1]-v[r])/2;xy.push((i,j,a));if a!=0{assert_ne!(d[i]+d[j]-a,v[r+1]);bad_cross+=1;}controls+=1;}}
coefs.insert(m,(d,xy));}
assert!(bad_cross>0);eprintln!("Cross-sign mutation rejects {bad_cross} actual + directions/masks");
let want:BTreeSet<_>=fs::read_to_string(&a[3]).unwrap().lines().map(|l|row(l)[0]).collect();
let mut out=String::new();for l in fs::read_to_string(&a[2]).unwrap().lines().skip(1){let g=row(l);if !want.contains(&g[0]){continue;}let mut c=0;
for (m,(d,b)) in &coefs{let x=&g[1..10];let z=(0..9).map(|i|d[i]*x[i]*x[i]).sum::<i64>()+b.iter().map(|&(i,j,z)|z*x[i]*x[j]).sum::<i64>();if z!=0{out+=&format!("{}\t{}\t{}\n",g[0],m,z);c+=1;}}
eprintln!("{} Jhat moving terms={c}",g[0]);}
fs::write(&a[4],out).unwrap();eprintln!("checked {controls} exact quadratic ± identities, {} maskwise harmonic constraints",coefs.len());
}
