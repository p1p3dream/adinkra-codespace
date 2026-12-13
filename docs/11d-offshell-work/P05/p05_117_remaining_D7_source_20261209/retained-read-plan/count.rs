use std::{collections::{BTreeMap,BTreeSet,HashMap},fs};
const P:i64=65521;
fn mp(a:i64,b:i64)->i64{(a*b).rem_euclid(P)}
fn pow(a:i64,n:i64)->i64{if n==0{1}else{let z=pow(a,n/2);mp(mp(z,z),if n%2==1{a}else{1})}}
fn add<K:Eq+std::hash::Hash+Copy>(o:&mut HashMap<K,i64>,k:K,x:i64){let y=(o.get(&k).copied().unwrap_or(0)+x).rem_euclid(P);if y==0{o.remove(&k);}else{o.insert(k,y);}}
fn sgn(n:u32)->i64{if n%2==0{1}else{-1}}
fn read(f:&str)->impl Iterator<Item=Vec<i128>>{fs::read_to_string(f).unwrap().lines().filter(|s|s.as_bytes()[0].is_ascii_digit()).map(|s|s.split_whitespace().map(|x|x.parse().unwrap()).collect()).collect::<Vec<_>>().into_iter()}
type Request=(u8,u8,u8,u8,u8);
fn main() {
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
let v=mp(mp(c,sgn((base&(l-1)).count_ones())),pow(7*eta[i as usize],P-2));
for &(w,h) in &act[&(base|l)]{add(&mut a,(i,w),mp(v,h));}
}}
}
wmap.insert(b,a.into_iter().collect());
}
let mut glue=HashMap::<(u16,u8,u8,u8),i64>::new();
let mut source_terms=0;
for r in read("packet.tsv"){
let (i,b,j)=(r[0] as u16,r[1] as u16,r[2] as u16);
assert_eq!(i.count_ones(),7);assert_eq!(j.count_ones(),1);source_terms+=1;
for &((lead,w),x) in &wmap[&b]{add(&mut glue,(i,j.trailing_zeros() as u8,lead,w),mp(x,r[3].rem_euclid(P as i128) as i64));}
}
assert_eq!(source_terms,56212);
let mut by=HashMap::<u16,Vec<(u8,u8,u8)>>::new();for ((i,j,a,w),_) in glue{by.entry(i).or_default().push((j,a,w));}
eprintln!("source_terms={source_terms} source_masks={} merged_glue_keys={}",by.len(),by.values().map(Vec::len).sum::<usize>());
let mut glob=BTreeSet::<(u8,Request)>::new();
let ru=[(3,24),(2,22),(1,63),(1,62),(1,255),(1,255),(1,254),(1,252),(1,252),(1,222),(1,254),(1,24),(1,46)];
println!("row\tr\tu\tarchived_mask_state_keys\tmatched_mask_state_keys\tjoin_emissions_before_cross_mask_cancellation\tcompact_open_j_requests\tn_leg_open_j_requests\tcompact_full_square_requests\tn_leg_full_linear_requests\tn_leg_full_cubic_requests");
for (row,(r,u)) in ru.into_iter().enumerate() {
let mut matched=0;let mut rows=0;let mut emits=0;let mut direct=BTreeSet::<Request>::new();
for x in read(&format!("support-{row}.tsv")){
let (i,t)=(x[0] as u16,x[1] as u8);rows+=1;
if let Some(v)=by.get(&i){matched+=1;emits+=v.len();for &(j,a,w) in v {direct.insert((a,r,j,t,w));}}
}
let a=direct.iter().filter(|x|x.0==9).count();let b=direct.len()-a;
for v in direct{glob.insert((u,v));}
println!("{row}\t{r}\t{u}\t{rows}\t{matched}\t{emits}\t{a}\t{b}\t{}\t{b}\t{}",9*a,9*b);
}
let a=glob.iter().filter(|x|x.1.0==9).count();let b=glob.len()-a;
eprintln!("cross-row dedup (mode,r,j,t,u,w): compact={a} n_leg={b} full_squares={} linear={b} full_cubics={}",9*a,9*b);
}
