use serde::{Deserialize,Serialize};
use serde_json::{json,Value};
use std::{collections::{BTreeMap,HashMap},fs::{self,File},io::{Write,BufWriter},path::Path,process::Command,time::Instant};
const Q:u64=65521;
type Terms=Vec<(u32,u64)>;
type Map=BTreeMap<u32,u64>;
type Act=BTreeMap<u32,Terms>;
type Lift=BTreeMap<u32,Vec<(u32,u32,Vec<u32>,u64)>>;
type Strip=BTreeMap<u32,BTreeMap<(u32,u32),u64>>;
#[derive(Deserialize)]
struct Source {
 site:[u32;4], index:u32, caps:[usize;4], binding14:String, seed:String, stage2:String, compact_basis:String,
 oracle:String, raw:String, raw_archive:String, raw_cursor:String, raw_rows:Vec<(u32,u32,u64)>,
 outer:Vec<(u32,u32,u64)>, eta:Vec<u64>,pair:Act,compact:Lift,vec:BTreeMap<u32,Act>,contr:BTreeMap<u32,BTreeMap<u32,Vec<(u32,i64)>>>,spin:Act,
}
#[derive(Deserialize)]
struct Checks { cases:Vec<(usize,Terms)>, feed:Terms, outer:Terms,spin:Terms }
fn update<K:Ord+Copy>(map:&mut BTreeMap<K,u64>,k:K,x:u64) {
 let t=(map.get(&k).copied().unwrap_or(0)+x%Q)%Q;
 if t==0 {map.remove(&k);} else {map.insert(k,t);}
}
fn minus(x:u64)->u64 {(Q-x%Q)%Q}
fn pack(w:&[u32],j:u32,t:u32,b:u32)->u32 {
 assert!(w.len()<=3 && j<16 && t<256 && b<1024);
 let mut a=0;
 for (n,x) in w.iter().enumerate() {assert!(*x<9);a+=(x+1)*[100,10,1][n];}
 (((a*16+j)*256+t)*1024)+b
}
struct Meter { started:Instant,moves:usize,peak:usize,fixed:usize }
impl Meter {
 fn new(fixed:usize)->Self{Self{started:Instant::now(),moves:0,peak:fixed,fixed}}
 fn charge(&mut self,n:usize){self.moves+=n;assert!(self.moves<=2_000_000 && self.started.elapsed().as_secs_f64()<210.0,"move or wall cap at {} moves",self.moves);}
 fn live(&mut self,n:usize){self.peak=self.peak.max(self.fixed+n);assert!(self.peak<=1_000_000,"live cap at {}",self.peak);}
 fn info(&mut self)->Value {self.charge(0);json!({"moves":self.moves,"live_bound":self.peak,"seconds":self.started.elapsed().as_secs_f64()})}
}
fn strip(s:&Source)->Strip{
 let mut r=Strip::new();
 for &(i,t,x) in &s.raw_rows {assert_eq!(i.count_ones(),5);assert!(x>0&&x<Q);
   for a in 0..16 {if i&(1<<a)!=0 {let n=i^(1<<a);let sign=(n>>(a+1)).count_ones()%2;
      update(r.entry(n).or_default(),(a,t),if sign==0{x}else{minus(x)});
   }}
 }
 r
}
fn join(s:&Source,r:&Strip,a:u32,b:u32,m:&mut Meter,base:usize)->BTreeMap<(u32,u32),u64> {
 let mut w=Map::new();
 let p=&s.pair[&a];let q=&s.pair[&b];
 m.charge(p.len()*q.len());
 for &(i,x) in p {for &(j,y) in q {if i&j==0 {
   let mut signs=0;
   for z in 0..16 {if j&(1<<z)!=0 {signs+=(i>>(z+1)).count_ones();}}
   let c=x*y%Q;update(&mut w,i|j,if signs%2==0{c}else{minus(c)});
   m.live(base+w.len());
 }}}
 let mut z=BTreeMap::new();
 for (&i,&x) in &w {if let Some(t)=r.get(&i){m.charge(t.len());
   for (&k,&y) in t {update(&mut z,k,x*y);m.live(base+w.len()+z.len());}
 }}
 z
}
fn patch(s:&Source,r:&Strip,i:usize,m:&mut Meter,base:usize)->Map {
 let (a,b,x)=s.outer[i];
 let spec:Vec<_>=if b>>9!=0 {vec![(None,b^512,minus(x))]} else {
  (0..9u32).flat_map(|j|s.contr[&j][&b].iter().map(move |&(t,g)|(Some(j),t,minus((x*g.rem_euclid(Q as i64) as u64%Q)*s.eta[j as usize])))).collect()
 };
 let mut d=Map::new();let mut memo=HashMap::new();let mut cached=0;
 for (j,t,g) in spec {
  for (aa,b,w,v) in &s.compact[&t] {
   let mut z=Vec::new();if let Some(j)=j{z.push(j);}z.extend(w);
   let emit=|u:u32,w:&[u32],c:u64,d:&mut Map,m:&mut Meter,memo:&mut HashMap<_,_>,cached:&mut usize|{
    let t=memo.entry(u).or_insert_with(||{let v=join(s,r,a,u,m,base+d.len()+*cached);*cached+=1+v.len();v});
    m.charge(t.len());
    for (&(i,t),&p) in t.iter(){update(d,pack(w,i,t,*b),((p*g%Q)*v%Q)*c);m.live(base+d.len()+*cached);}
   };
   emit(*aa,&z,1,&mut d,m,&mut memo,&mut cached);
   if let Some(j)=j {for &(bb,c) in &s.vec[&j][aa] {emit(bb,w,c,&mut d,m,&mut memo,&mut cached);}}
  }
 }
 d
}
fn spun(s:&Source,y:&mut Map,k:u32,v:u64,m:&mut Meter,base:usize) {
 let b=k%1024;let a=&s.spin[&b];
 m.charge(1+a.len());
 for &(f,g) in a {update(y,k-b+f,v*g);m.live(base+y.len());}
}
fn digest(p:&str)->String {
 let t=Command::new("sha256sum").args(["--",p]).output().expect("sha256sum");
 assert!(t.status.success(),"sha256sum failed for {p}");
 String::from_utf8(t.stdout).unwrap().split_whitespace().next().unwrap().to_owned()
}
fn atomic<T:Serialize>(path:&str,x:&T) {
 let temp=format!("{path}.tmp");
 let f=File::create(&temp).unwrap();let mut w=BufWriter::new(f);
 serde_json::to_writer(&mut w,x).unwrap();w.write_all(b"\n").unwrap();w.flush().unwrap();w.get_ref().sync_all().unwrap();
 fs::rename(temp,path).unwrap();File::open(".").unwrap().sync_all().unwrap();
}
fn load<T:serde::de::DeserializeOwned>(p:&str)->T{
 serde_json::from_reader(std::io::BufReader::new(File::open(p).unwrap())).unwrap()
}
fn phase(a:u32,b:u32)->u64 {
 let inv=(0..16).filter(|&j| b&(1<<j)!=0).map(|j|(a>>(j+1)).count_ones()).sum::<u32>();
 if inv%2==0{1}else{Q-1}
}
/// Independent reference: select the unique exterior complement of each
/// first pair mask in each supported quintic row, rather than expand a wedge
/// tensor or call the production strip/join kernels.
fn join_reference(s:&Source,a:u32,b:u32,m:&mut Meter)->BTreeMap<(u32,u32),u64>{
 let b:BTreeMap<_,_>=s.pair[&b].iter().copied().collect();
 let mut z=BTreeMap::new();
 for &(i,t,x) in &s.raw_rows {
  for j in 0..16 {
   if i&(1<<j)==0 {continue;}
   let h=i^(1<<j);let sign=if (h>>(j+1)).count_ones()%2==0{1}else{Q-1};
   for &(f,v) in &s.pair[&a] {
    m.charge(1);
    if f&h!=f {continue;}
    if let Some(&w)=b.get(&(h^f)){update(&mut z,(j,t),x*v%Q*w%Q*sign%Q*phase(f,h^f));}
   }
  }
 }
 z
}
fn parent_reference(s:&Source,i:usize,m:&mut Meter)->Map {
 let (a,b,x)=s.outer[i];let mut v=Map::new();let mut cache=BTreeMap::new();
 let mut add=|rad:u32,spin:u32,word:&[u32],factor:u64,m:&mut Meter|{
  let u=cache.entry(rad).or_insert_with(||join_reference(s,a,rad,m));
  for (&(j,t),&x) in u.iter(){m.charge(1);update(&mut v,pack(word,j,t,spin),factor*x);}
  m.live(v.len()+cache.values().map(BTreeMap::len).sum::<usize>());
 };
 if b&512!=0{
  for (r,d,w,y) in &s.compact[&(b^512)]{add(*r,*d,w,minus(x*y),m);}
 }else{
  for j in 0..9 {for &(t,c) in &s.contr[&j][&b]{
   for (r,d,w,y) in &s.compact[&t]{
    let g=minus(x*y%Q*s.eta[j as usize]%Q*c.rem_euclid(Q as i64) as u64);
    let ordered:Vec<_>=std::iter::once(j).chain(w.iter().copied()).collect();
    add(*r,*d,&ordered,g,m);
    for &(r1,f) in &s.vec[&j][r]{add(r1,*d,w,g*f%Q,m);}
   }
  }}
 }
 v
}
fn main(){assert_eq!(digest("operator-tables.json"),"3ab323218b0989e4973b5ce57ef92d57630b332a57758afcfcc5fa91ddb991e1");assert_eq!(digest("raw5-t.json"),"007b8a6e650e58d50ed7a8df337dd223bc3826f4f41329a549e48961237e2c96");assert_eq!(digest("independent-pair.json"),"84a190eff9eaf93e4028636196473da06fb72ed57dc92226767a196047f50b80");
 let site=[1,180,30,49023];let mut s:Source=load("operator-tables.json");s.raw_rows=load("raw5-t.json");s.site=site;
 assert_eq!((s.raw_rows.len(),s.outer.len(),s.compact.values().map(Vec::len).sum::<usize>()),(50,280,58968));let fix=196608+58968;let r=strip(&s);let mut outer=Map::new();let mut spin=Map::new();let mut blocks=vec![];let mut nref=0;
 for i in 0..280{let mut m=Meter::new(fix);let b=patch(&s,&r,i,&mut m,outer.len());if i==0||i==16{let mut mr=Meter::new(fix);let c=parent_reference(&s,i,&mut mr);assert_eq!(b,c);nref+=c.len();}
 for(k,v) in b{update(&mut outer,k,v);m.charge(1);}m.live(outer.len());blocks.push(m.info());}assert!(nref>0);
 let ar:Vec<_>=outer.iter().map(|(&k,&v)|(k,v)).collect();for chunk in ar.chunks(8192){let mut m=Meter::new(fix);for &(k,v) in chunk{spun(&s,&mut spin,k,v,&mut m,outer.len());}blocks.push(m.info());}
 let mut trans:BTreeMap<u32,Vec<(u32,u64)>>=BTreeMap::new();for(&b,a)in &s.spin{for &(f,v)in a{trans.entry(f).or_default().push((b,v));}}
 let groups:std::collections::BTreeSet<_>=outer.keys().map(|k|k>>10).collect();let mut checks=0;for g in groups{let mut m=Meter::new(fix);for (f,ls) in &trans{let mut x=0;for (b,v)in ls{m.charge(1);x=(x+outer.get(&(g*1024+b)).copied().unwrap_or(0)*v)%Q;}assert_eq!(x,spin.get(&(g*1024+f)).copied().unwrap_or(0));if x!=0{checks+=1;}}}assert_eq!(checks,spin.len());atomic("pre-ward.json",&spin);println!("{}",json!({"site":site,"parent_count":280,"independent_parent_controls":nref,"n_outer":outer.len(),"spin_rows":spin.len(),"transpose_verified":checks,"source_sha":digest("pre-ward.json"),"signed_input_sha":digest("raw5-t.json"),"scope":"C35-2 input to ordered Ward action only; no terminal value","blocks":blocks}));}
