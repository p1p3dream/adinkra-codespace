use std::{collections::{BTreeMap,BTreeSet,HashMap},fs};
const P:i64=65521;
fn mp(a:i64,b:i64)->i64{(a*b).rem_euclid(P)}
fn pow(a:i64,n:i64)->i64{if n==0{1}else{let z=pow(a,n/2);mp(mp(z,z),if n%2==1{a}else{1})}}
fn add<K:Eq+std::hash::Hash+Copy>(o:&mut HashMap<K,i64>,k:K,x:i64){let y=(o.get(&k).copied().unwrap_or(0)+x).rem_euclid(P);if y==0{o.remove(&k);}else{o.insert(k,y);}}
fn sgn(n:u32)->i64{if n%2==0{1}else{-1}}
fn read(f:&str)->impl Iterator<Item=Vec<i128>>{fs::read_to_string(f).unwrap().lines().filter(|s|s.as_bytes()[0].is_ascii_digit()).map(|s|s.split_whitespace().map(|x|x.parse().unwrap()).collect()).collect::<Vec<_>>().into_iter()}
type Request=(u8,u8,u8,u8,u8);
fn main() {
use sha2::{Digest,Sha256};
let h=|p:&str|format!("{:x}",Sha256::digest(fs::read(p).unwrap()));
assert_eq!(h("packet.tsv"),"e7a0713ebb7f981607ac68131c43c6be8115744b95669a0af440d1c35c934802");assert_eq!(h("active84-oracle.tsv"),"3a542d8fa784c90a11be8c7fc57952a3cf12a6f73b6c4c2fd7be6c1bbfc58959");
let id=std::env::args().nth(1).unwrap();let path=format!("raw7-{id}.json");let rgrade=1u8;let ured=30u8;let single=false;
let raw:Vec<[u16;3]>=serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
match id.as_str(){"s"=>{assert_eq!(h("archived-s.json.gz"),"17257a8e4b84e7daad65f7554e7e5916571a8fc3795498cf07afecddf7a1340d");assert_eq!(fs::read(&path).unwrap(),std::process::Command::new("gzip").args(["-dc","archived-s.json.gz"]).output().unwrap().stdout);},"t"=>{assert_eq!(h(&path),"4f82ffa2315e8de20bc01b63c709529572433741e1d5322d26bf7dc39030f77f");},_=>panic!("unregistered row")};
assert_eq!(raw.len(),126);assert!(raw.windows(2).all(|w|(w[0][0],w[0][1])<(w[1][0],w[1][1])));
let mut act=HashMap::<u16,Vec<(u8,i64)>>::new();
for r in read("active84-oracle.tsv"){act.entry(r[0] as u16).or_default().push((r[1] as u8,r[2] as i64));}
assert_eq!(act.len(),84);assert_eq!(act.values().map(Vec::len).sum::<usize>(),648);
let mut x:Vec<Vec<(u8,i64)>>=(0..4).map(|i|vec![(2*i+1,1),(2*i+2,1)]).collect();
let mut y:Vec<Vec<(u8,i64)>>=(0..4).map(|i|vec![(2*i+1,pow(2,P-2)),(2*i+2,-pow(2,P-2))]).collect();
let r=24297;
x.push(vec![(0,1),(9,pow(2*r,P-2))]);
y.push(vec![(0,pow(2,P-2)),(9,-pow(4*r,P-2))]);
x.extend(y);
let eta=[1,1,-1,1,-1,1,-1,1,-1];
let mut wmap=HashMap::<u16,Vec<((u8,u8),i64)>>::new();
for b in 0u16..1024 {if b.count_ones()!=3 {continue}
let mut out=HashMap::from([(0u16,1)]);
for i in 0..10 {if b>>i&1==0{continue}
let mut q=HashMap::new();
for (bb,c) in out{for &(j,z) in &x[i]{let uj=1<<j;if bb&uj==0{add(&mut q,bb|uj,mp(mp(c,z),sgn((bb>>(j+1)).count_ones())));}}}out=q;
}
let mut a=HashMap::new();
for (g,c) in out{
if g&512==0{for &(w,h) in &act[&g]{add(&mut a,(9,w),mp(c,h));}}
else{let base=g^512;for i in 0..9u8{let l=1<<i;if base&l!=0{continue}
let v=mp(mp(c,sgn((base&(l-1)).count_ones())),pow((if single {1}else{7})*eta[i as usize],P-2));
for &(w,h) in &act[&(base|l)]{add(&mut a,(i,w),mp(v,h));}
if single{break;}
}}
}
wmap.insert(b,a.into_iter().collect());
}

let mut bank=HashMap::<u16,Vec<(u8,i64)>>::new();let mut src_keys=BTreeSet::new();
for [m,t,c] in raw {let t=u8::try_from(t).unwrap();let c=i64::from(c);
assert_eq!(m.count_ones(),7);assert!((1..P).contains(&c));assert!(src_keys.insert((m,t)));bank.entry(m).or_default().push((t,c));}
let mut glue=HashMap::<(u16,u8,u8,u8),i64>::new();
let mut source_terms=0;let mut terms_in_domain=0;let mut moves=0usize;
for r in read("packet.tsv"){
let (i,b,j)=(r[0] as u16,r[1] as u16,r[2] as u16);
assert_eq!(i.count_ones(),7);assert_eq!(j.count_ones(),1);source_terms+=1;
if !bank.contains_key(&i){continue} terms_in_domain+=1;
for &((lead,w),x) in &wmap[&b]{moves+=1;add(&mut glue,(i,j.trailing_zeros() as u8,lead,w),mp(x,r[3].rem_euclid(P as i128) as i64));}
assert!(moves<=2_000_000);
}
assert_eq!(source_terms,56212);
let mut requests=HashMap::<Request,i64>::new();let mut keys=BTreeSet::<Request>::new();let mut joins=0;
for (&(m,j,lead,w),&co) in &glue{
for &(t,raw) in &bank[&m]{
let k=(lead,rgrade,j,t,w);keys.insert(k);joins+=1;add(&mut requests,k,mp(co,raw));
}}
assert!(moves+joins<=2_000_000);let mut rhs=HashMap::<Request,i64>::new();let mut joins_rhs=0;
for r in read("packet.tsv"){
let (i,b,j)=(r[0] as u16,r[1] as u16,r[2] as u16);
if let Some(bb)=bank.get(&i) {for &(t,raw) in bb{for &((lead,w),x) in &wmap[&b]{
joins_rhs+=1;assert!(moves+joins+joins_rhs<=2_000_000);add(&mut rhs,(lead,rgrade,j.trailing_zeros()as u8,t,w),mp(mp(x,raw),r[3].rem_euclid(P as i128) as i64));}}}
}
assert_eq!(rhs,requests);eprintln!("raw-first independent additions={joins_rhs}; exact dictionary equality");
let a=requests.keys().filter(|k|k.0==9).count();let b=requests.len()-a;
eprintln!("packet_terms={source_terms} terms_in_domain={terms_in_domain} source_additions={moves} merged_source_keys={} bank_join_additions={joins} structural_requests={} compact_positive_support={a} n_leg_positive_support={b} canceled={} exact_nonzero={}",glue.len(),keys.len(),keys.len()-requests.len(),requests.len());
eprintln!("next_words identity={a} compact_square={} n_leg_linear={b} n_leg_cubic={} total={}",9*a,9*b,10*(a+b));
println!("lead\tr\tj\tt\tu\tw\tresidue_before_packet_prefactor");
for i in 0..10 {eprintln!("lead={i} structural={} nonzero={}",keys.iter().filter(|k|k.0==i).count(),requests.keys().filter(|k|k.0==i).count());}
let q:BTreeMap<_,_>=requests.into_iter().collect();
for ((lead,r,j,t,w),x) in q{println!("{lead}\t{r}\t{j}\t{t}\t{ured}\t{w}\t{x}");}
}


