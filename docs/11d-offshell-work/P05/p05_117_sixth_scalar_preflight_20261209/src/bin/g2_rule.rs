use std::{fs,collections::BTreeMap};use num_bigint::BigInt as Z;use num_rational::BigRational as Q;use num_traits::Zero;use num_integer::Integer;use serde_json::Value;
fn q(a:i64,b:i64)->Q{Q::new(a.into(),b.into())}
fn main(){
let s:Vec<_>=std::env::args().collect();
let g:Vec<[i64;9]>=std::iter::once([0,0,1,0,0,0,0,0,0]).chain((0..=5).map(|t|[1,0,t,0,0,0,0,0,0])).collect();
let f=|i,j:usize|q(2*g[j][2].pow(2),1).pow(i as i32)*q(g[j][0].pow(2),1).pow((6-i) as i32);
let mom=|i:usize|{let mut a=q(64,1);for j in 0..6{a/=q(9+2*j,2);}
for j in 0..i{a*=q(j as i64+1,1);}for j in 0..6-i{a*=q(7+2*j as i64,2);}a};
let mut a:Vec<_>=(0..=6).map(|i|(0..=6).map(|j|f(i,j)).chain(std::iter::once(mom(i))).collect::<Vec<_>>()).collect();
for i in 0..7{let j=(i..7).find(|&j|!a[j][i].is_zero()).unwrap();a.swap(i,j);let d=a[i][i].clone();for x in &mut a[i][i..]{*x/=&d;}let b=a[i].clone();for j in 0..7{if j!=i{let d=a[j][i].clone();for k in i..=7{a[j][k]-=&d*&b[k];}}}}
let w:Vec<_>=a.into_iter().map(|r|r[7].clone()).collect();
for i in 0..=6{assert_eq!((0..7).map(|j|f(i,j)*&w[j]).sum::<Q>(),mom(i));}
assert_ne!(w[0].clone()*f(6,0),q(0,1));assert_ne!(mom(6)-w[0].clone()*f(6,0),mom(6));assert_ne!(mom(6)-q(2,1)*w[0].clone()*f(6,0),mom(6));println!("7 exact signed moments, first-plane omission and wrong sign mutants rejected");
let p=&s[1];fs::write(format!("{p}/grid.tsv"),g.iter().map(|v|v.map(|i|i.to_string()).join("\t")+"\n").collect::<String>()).unwrap();
fs::write(format!("{p}/weights.tsv"),w.iter().enumerate().map(|(i,w)|format!("{i}\t{}\t{}\n",w.numer(),w.denom())).collect::<String>()).unwrap();
let x:Value=serde_json::from_str(&fs::read_to_string(&s[2]).unwrap()).unwrap();
let mut d=BTreeMap::new();let mut den=Z::from(1);
for l in x["literal_read"].as_array().unwrap(){let r=l[0].as_u64().unwrap()as u8;let n=l[3].as_str().unwrap().parse::<Z>().unwrap();let dd=l[4].as_str().unwrap().parse::<Z>().unwrap();den=den.lcm(&dd);d.entry(r).or_insert(Vec::new()).push((n,dd));}
for (r,u) in d{let b:Vec<Z>=u.into_iter().map(|(n,d)|n*&den/d).collect();let gcd=b.iter().fold(Z::from(0),|a,b|a.gcd(b));let max=b.iter().map(|x|(x/&gcd).bits()).max().unwrap();println!("detector r{r} exact coefficient max grouped bits {max}");}
}
