use std::{fs,collections::BTreeMap};use serde_json::Value;
const P:i64=65521;
fn f(x:i64)->i64{x.rem_euclid(P)}
fn iv(x:i64)->i64{assert_ne!(x,0);let(mut x,mut y,mut a)=(x,P-2,1);while y>0{if y&1==1{a=f(a*x);}x=f(x*x);y>>=1;}a}
fn dec(s:&str)->i64{let neg=s.starts_with('-');let t=s.trim_start_matches('-').bytes().fold(0,|a,x|f(a*10+i64::from(x-b'0')));if neg{f(-t)}else{t}}
fn frac(s:&str)->i64{if let Some((a,b))=s.split_once('/'){f(dec(a)*iv(dec(b)))}else{dec(s)}}
fn row(l:&str)->Vec<i64>{l.split_whitespace().map(|x|x.parse().unwrap()).collect()}
fn s(v:&Value)->&str{v.as_str().unwrap()}
fn main(){
let w:BTreeMap<i64,i64>=fs::read_to_string("weights.tsv").unwrap().lines().map(|l|{let r=row(l);(r[0],f(r[1]*iv(f(r[2]))))}).collect();
let g:Vec<_>=fs::read_to_string("grid.tsv").unwrap().lines().skip(1).map(row).collect();
let mut tot=0;let mut n=0;let mut zero=0;
for (&id,&w) in &w{let b=fs::read_to_string(format!("nodes/{id}.json")).unwrap();let v:Value=serde_json::from_str(&b).unwrap();assert_eq!(v["axis"],id);assert_eq!(v["q"],g[id as usize][10]);let den=iv(dec(s(&v["denominator"])));
let t=v["right_splits"].as_array().unwrap().iter().flat_map(|x|x.as_array().unwrap()).map(|x|dec(s(x))).fold(0,|a,b|f(a+b));
tot=f(tot+f(w*den)*t);n+=1;zero+=usize::from(t==0);
}
let d:Value=serde_json::from_str(&fs::read_to_string("joined.json").unwrap()).unwrap();assert_eq!(tot,frac(s(&d["n0_trace"])));
let coef=f(tot*iv(546));assert_eq!(coef,frac(s(&d["one_edge_J_coefficient"])));let even=f(2*coef+5*iv(1274));assert_eq!(even,frac(s(&d["even_sixth_J_coefficient"])));
println!("Independent modular field join p={P} with {n} immutable nodes ({zero} individual zero traces): n0 trace={tot}, c6={coef}, normalized even={even}");
}
