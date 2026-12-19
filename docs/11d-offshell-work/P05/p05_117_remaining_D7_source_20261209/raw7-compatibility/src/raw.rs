use serde_json::{Value,json};use std::{collections::{BTreeMap,BTreeSet,HashMap},fs::{self,File},io::{Write,BufWriter},process::Command,time::Instant};
const P:i64=65521;const C:i64=41224;
const H:[i64;16]=[1,-1,1,-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1,1];
const SITES:[[u32;4];4]=[[1,18,222,64495],[1,1,254,61435],[1,108,24,65439],[1,116,46,32703]];
const TENSORS:[(&str,&str);4]=[("120-22-tensor.json.gz","506a479072c7701f3aee3cfb74b3ee1c337d0f041526c9ab2bfb709ae9e14f00"),("120-11-tensor.json.gz","699d3811a51ae74a57b086039c12a0c7a6bf40744ad90a49c136b56c71660670"),("210-11-tensor.json.gz","f4f04ae3fdd511b1bd344927a4520b734daaf55a9230139d5a739d4743966af6"),("210-22-tensor.json.gz","e173e5df8ccf57e1eccabf79906c5cfa6fe66ccd5c3d0d10b9bfff702bcdfe53")];
fn digest(p:&str)->String {let o=Command::new("sha256sum").arg(p).output().unwrap(); assert!(o.status.success());String::from_utf8(o.stdout).unwrap().split_whitespace().next().unwrap().to_owned()}
fn load(p:&str)->Value {serde_json::from_reader(File::open(p).unwrap()).unwrap()}
fn gunzip(p:&str)->Vec<(u32,u32,i64)> {let o=Command::new("gzip").args(["-dc","--",p]).output().unwrap();assert!(o.status.success());serde_json::from_slice(&o.stdout).unwrap()}
fn atomic<T:serde::Serialize>(p:&str,x:&T){let f=format!("{p}.tmp");let mut w=BufWriter::new(File::create(&f).unwrap());serde_json::to_writer(&mut w,x).unwrap();w.write_all(b"\n").unwrap();w.flush().unwrap();w.get_ref().sync_all().unwrap();fs::rename(f,p).unwrap();File::open(".").unwrap().sync_all().unwrap();}
fn sg(n:u32)->i64{if n%2==0{1}else{-1}}
fn add<K:Ord+Copy>(m:&mut BTreeMap<K,i64>,k:K,v:i64){let x=(m.get(&k).copied().unwrap_or(0)+v).rem_euclid(P); if x==0{m.remove(&k);}else{m.insert(k,x);}}
fn g(i:u32,w:u32)->Option<(u32,i64)> {
 let j=i.min(15-i); let b=1<<j;
 if (w&b!=0)!=(i<8){return None;}
 let base=sg((w&(b-1)).count_ones());
 Some((w^b,if i<8 {2*sg((j&5).count_ones())*base}else{base}))
}
fn gpre(i:u32,w:u32)->Option<(u32,i64)>{
 let (v,_)=g(15-i,w)?;let (a,x)=g(i,v).unwrap();assert_eq!(a,w);Some((v,x))
}
pub struct Meter{start:Instant,moves:usize,peak:usize}
impl Meter{pub fn new()->Self{Self{start:Instant::now(),moves:0,peak:0}} fn tick(&mut self,n:usize,live:usize){
 self.moves+=n;self.peak=self.peak.max(live);assert!(self.moves<=2_000_000&&self.peak<=1_000_000&&self.start.elapsed().as_secs_f64()<210.);
}}
pub type Vac=Vec<(u32,i64)>;
fn fullvac(w:u32,u:u32,m:u32,cache:&mut HashMap<(u32,u32),Vac>,items:&mut usize,work:&mut Meter)->Vac {
 if m==0{return vec![(w,1)];}
 if let Some(r)=cache.get(&(w,m)){return r.clone();}
 let k=m.trailing_zeros();let p=15-k;let n=m^(1<<k);
 let sign=H[p as usize]*sg((n&((1<<k)-1)).count_ones());
 let mut out=BTreeMap::new();
 if let Some((v,x))=gpre(p,w){
  for (a,b) in fullvac(v,u,n,cache,items,work){work.tick(1,*items+out.len()+128);add(&mut out,a,b*x*C*sign*sg(w.count_ones()+u.count_ones()));}
 }
 if n&(1<<p)!=0{
  for (a,b) in fullvac(w,u,n^(1<<p),cache,items,work){work.tick(1,*items+out.len()+128);add(&mut out,a,-b*sign*sg((n&((1<<p)-1)).count_ones()));}
 }
 let out:Vac=out.into_iter().collect();*items+=out.len()+1;work.tick(1,*items+128);cache.insert((w,m),out.clone());out
}
pub fn word(site:[u32;4],mask:u32,work:&mut Meter,cache:&mut HashMap<(u32,u32),Vac>,items:&mut usize)->BTreeMap<u32,i64>{
 let [_,v,u,m]=site;let mut z:BTreeMap<(u32,u32),i64>=[((v,m),1)].into();
 for i in 0..16u32 {if mask&(1<<i)!=0 {
  let mut next=BTreeMap::new();let p=15-i;
  for (&(w,m),&x) in &z {
   let s=sg(w.count_ones()+u.count_ones());
   if m&(1<<i)!=0 {work.tick(1,*items+z.len()+next.len()+128);add(&mut next,(w,m^(1<<i)),x*s*sg((m&((1<<i)-1)).count_ones()));}
   if m&(1<<p)==0 {work.tick(1,*items+z.len()+next.len()+128);add(&mut next,(w,m^(1<<p)),x*s*H[i as usize]*sg((m&((1<<p)-1)).count_ones()));}
   if let Some((w0,y))=gpre(i,w){work.tick(1,*items+z.len()+next.len()+128);add(&mut next,(w0,m),x*C*y);}
  }
  z=next;
 }}
 let mut out=BTreeMap::new();for ((w,m),x) in z{for (t,y) in fullvac(w,u,m,cache,items,work){work.tick(1,*items+out.len()+128);add(&mut out,t,x*y);}}
 out
}
