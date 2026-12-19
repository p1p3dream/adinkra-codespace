use anyhow::{ensure,Context,Result,bail};
use rustc_hash::FxHashMap as Map;
use serde::Deserialize;
use serde_json::{Value,json};
use sha2::{Digest,Sha256};
use std::{fs,io::{Read,Write},path::Path,time::Instant, os::{fd::AsRawFd,unix::ffi::OsStrExt}};
const Q:u32=65521;
const CAP:u64=2_000_000;
const LIVE:usize=1_000_000;
const RESERVE:usize=285_000;
type Sparse=Vec<(u32,u32)>;
type Acc=Map<u32,u32>;
#[derive(Deserialize)]
struct Action {right:Vec<(usize,usize,u32)>,j:Vec<Sparse>,w:Vec<Sparse>}
#[derive(Deserialize)]
struct Tables {q:u32,c:u32,factor:u32,eta:Vec<u32>,primitive:Vec<Vec<Sparse>>,actions:Vec<Action>,
 comp:Vec<Vec<Sparse>>,tail:Vec<Vec<Vec<Sparse>>>,gate:Vec<Vec<Vec<u32>>>,
 weights:Vec<Vec<[u32;4]>>,center:Vec<Vec<(u32,u32)>>,parity:Vec<Vec<Vec<u32>>>}
#[derive(Deserialize)]
struct Block {id:u32,stage:i32,rows:Sparse,meta:Value}
#[derive(Deserialize)]
struct Binding {ward_sha:String, tables_sha:String, ward_receipt:String, site:[u32;4], keys:u64, ward_inputs:u64}
struct Meter{n:u64,peak:usize,start:Instant,extra:usize}
impl Meter{
 fn new()->Self {Self{n:0,peak:0,start:Instant::now(),extra:0}}
 fn add(&mut self,n:usize)->Result<()> {self.n+=n as u64;ensure!(self.n<=CAP,"move cap");ensure!(self.start.elapsed().as_secs()<210,"wall cap");Ok(())}
 fn live(&mut self,n:usize)->Result<()> {self.peak=self.peak.max(n+RESERVE+self.extra);ensure!(self.peak<=LIVE,"combined live support");Ok(())}
}
#[inline] fn mul(a:u32,b:u32)->u32{(a*b)%Q}
#[inline] fn neg(a:u32)->u32{if a==0{0}else{Q-a}}
fn inv(x:u32)->u32{let(mut z,mut v,mut p)=(1,x,Q-2);while p>0{if p&1!=0{z=mul(z,v)}v=mul(v,v);p>>=1}z}
#[inline]fn put(m:&mut Acc,k:u32,v:u32){if v==0{return} use std::collections::hash_map::Entry;
 match m.entry(k){Entry::Occupied(mut e)=>{let z=(e.get()+v)%Q;if z==0{e.remove();}else{*e.get_mut()=z;}},Entry::Vacant(e)=>{e.insert(v);}}}
#[inline] fn unpack(k:u32)->[usize;5]{[(k>>28) as usize,((k>>24)&15) as usize,((k>>16)&255) as usize,((k>>8)&255) as usize,(k&255) as usize]}
#[inline] fn pack(r:u32,j:u32,t:u32,u:u32,w:u32)->u32{r<<28|j<<24|t<<16|u<<8|w}
fn hex(h:Sha256)->String{format!("{:x}",h.finalize())}
fn sha(p:&Path)->Result<String>{let mut f=fs::File::open(p)?;let mut h=Sha256::new();let mut b=[0u8;65536];loop{let n=f.read(&mut b)?;if n==0{break}h.update(&b[..n])}Ok(hex(h))}
fn push(h:&mut Sha256,k:u32,v:u32){h.update((k as u64).to_le_bytes());h.update(v.to_le_bytes());}
fn row_sha(rows:&[(u32,u32)])->String{let mut h=Sha256::new();for &(k,v) in rows{push(&mut h,k,v)}hex(h)}
impl Tables{
 fn validate(&self)->Result<usize>{
  ensure!(self.q==Q&&self.factor==64936&&mul(self.factor,112)==1&&self.c<Q&&mul(self.c,self.c)==Q-1,"normalization");
  ensure!(self.eta.len()==9&&self.eta.iter().all(|&x|x==1||x==Q-1),"eta");
  ensure!(self.primitive.len()==32&&self.actions.len()==45&&self.comp.len()==9&&self.tail.len()==9&&self.center.len()==4&&self.gate.len()==4&&self.weights.len()==5&&self.parity.len()==5,"table dimensions");
  let mut n=0usize;
  for z in &self.primitive {ensure!(z.len()==256);for s in z{n+=1+s.len();ensure!(s.iter().all(|&(k,v)|k<256&&v<Q));}}
  for z in &self.actions{n+=z.right.len();ensure!(z.right.iter().all(|&(x,y,v)|x<32&&y<32&&v<Q));ensure!(z.j.len()==16&&(z.w.is_empty()||z.w.len()==256));
   for (s,lim) in [(&z.j,16),(&z.w,256)]{for a in s{n+=1+a.len();ensure!(a.iter().all(|&(k,v)|k<lim&&v<Q));}}}
  for a in 0..9{ensure!(self.comp[a].len()==2&&self.tail[a].len()==5);for zs in &self.tail[a]{ensure!(zs.len()==5);for s in zs {n+=1+s.len();ensure!(s.iter().all(|&(k,v)|k<38&&v<Q));}} for s in &self.comp[a]{n+=1+s.len();ensure!(s.iter().all(|&(k,v)|k<38&&v<Q));}}
  for (a,z) in self.center.iter().enumerate(){let lim=if a==0{16}else{256};ensure!(z.len()==lim);n+=z.len();ensure!(z.iter().all(|&(k,v)|(k as usize)<lim&&v>0&&v<Q));}
  for (a,z) in self.gate.iter().enumerate(){ensure!(z.len()==4);for s in z{ensure!(s.len()==if a==3{16}else{256});n+=s.len();ensure!(s.iter().all(|&v|v<Q));}}
  for z in &self.parity{ensure!(z.len()==256);for s in z{n+=1+s.len();ensure!(s.iter().all(|&v|v<256)&&s.windows(2).all(|x|x[0]<x[1]));}}
  for w in &self.weights{n+=4*w.len();ensure!(w.iter().flatten().all(|&x|x<Q)&&w.windows(2).all(|a|a[0]<a[1]));}
  ensure!(n<RESERVE/2,"reserved static table budget");Ok(n)
 }
 #[inline] fn good(&self,k:u32)->bool{let [r,j,t,u,w]=unpack(k);let mut xs=[0;4];for (i,x) in xs.iter_mut().enumerate(){*x=(3*Q+self.gate[0][i][w]-self.gate[1][i][t]-self.gate[2][i][u]-self.gate[3][i][j])%Q;}self.weights[r].binary_search(&xs).is_ok()}
 #[inline] fn which(&self,k:u32)->bool{let [r,j,t,u,w]=unpack(k);self.parity[r][u].binary_search(&((t^w^(1<<j.min(15-j))) as u32)).is_ok()}
 fn back(&self,k:u32)->(u32,u32){let [r,j,t,u,w]=unpack(k);let(j0,jp)=self.center[0][j];let(t0,tp)=self.center[1][u];let(u0,up)=self.center[2][t];let(w0,wp)=self.center[3][w];
  let a=t.count_ones();let b=u.count_ones();
  let p=match (a+b)%4{0=>1,1=>neg(self.c),2=>Q-1,_=>self.c};
  let v=mul(mul(mul(p,jp),mul(tp,up)),wp);
  (pack(4-r as u32,j0,t0,u0,w0),if (r as u32+a*b)&1!=0{neg(v)}else{v})}
 fn prim(&self,i:usize,t:usize,u:usize,mut f:impl FnMut(usize,usize,u32)){
  if i<16{for &(t0,x) in &self.primitive[i][t]{f(t0 as usize,u,x)}}
  else{let odd=t.count_ones()&1!=0;for &(u0,x) in &self.primitive[i][u]{f(t,u0 as usize,if odd{neg(x)}else{x})}}
 }
 fn apply(&self,a:usize,k:u32,out:&mut Acc,m:&mut Meter,scale:u32,compact:bool)->Result<()>{
  let [r,j,t,u,w]=unpack(k);let op=&self.actions[a];
  for &(j0,v) in &op.j[j]{m.add(1)?;put(out,pack(r as u32,j0,t as u32,u as u32,w as u32),mul(v,scale));}
  if compact{for &(w0,v) in &op.w[w]{m.add(1)?;put(out,(k&!255)|w0,mul(v,scale));}}
  let scale=if compact{neg(scale)}else{scale};
  let mut n=op.right.len();
  for &(i,l,v) in &op.right{let coef=mul(v,scale);self.prim(i,t,u,|t0,u0,x|{
   n+=1;self.prim(l,t0,u0,|t1,u1,y|{n+=1;put(out,pack(r as u32,j as u32,t1 as u32,u1 as u32,w as u32),mul(coef,mul(x,y)));})
  });}
  m.add(n)?;Ok(())
 }
 fn theta(&self,rr:usize,z:&Sparse,k:u32,y:&mut Acc,m:&mut Meter)->Result<()>{
  let k=(k&0x0fffffff)|((rr as u32)<<28);
  for &(i,x) in z{
   if i>=36 {m.add(1)?;put(y,k,mul(x,if i==36{4-rr as u32}else{rr as u32}));}
   else{self.apply(i as usize+9,k,y,m,x,true)?;}
  } Ok(())
 }
 fn accum(&self, y:&mut Acc,z:&Acc,v:u32,gate:bool,m:&mut Meter,live:usize)->Result<()>{
  m.add(z.len())?; for (&k,&x) in z {if !gate||self.good(k){put(y,k,mul(x,v));}}
  m.live(live+y.len()+z.len())
 }
 fn square(&self,a:usize,rows:&Sparse,m:&mut Meter)->Result<Acc>{
  let mut y=Acc::default();let mut b=Acc::default();let mut z=Acc::default();let n=rows.len();
  for &(k,v) in rows {z.clear();self.apply(a,k,&mut z,m,1,false)?;self.accum(&mut b,&z,v,false,m,n)?;}
  for (&k,&v) in &b{z.clear();self.apply(a,k,&mut z,m,1,false)?;self.accum(&mut y,&z,v,true,m,n+b.len())?;
   let r=(k>>28) as i32;
   for i in 0..2{let rr=r+1-2*i as i32;if (0..=4).contains(&rr){z.clear();self.theta(rr as usize,&self.comp[a][i],k,&mut z,m)?;self.accum(&mut y,&z,mul(2,v),true,m,n+b.len())?;}}
  }
  drop(b);
  for r in 0..5 {for rr in 0..5{
    if ![r as i32-2,r as i32,r as i32+2].contains(&(rr as i32)){continue}
    let tail=&self.tail[a][r][rr];
    if !tail.is_empty(){for &(k,v) in rows.iter().filter(|x|x.0>>28==r as u32){z.clear();self.theta(rr,tail,k,&mut z,m)?;self.accum(&mut y,&z,v,true,m,n)?;}}
    for i in 0..2{for j in 0..2{if rr as i32!=r as i32+2-2*(i+j) as i32{continue}
     let mut tmp=Acc::default();
     for &(k,v) in rows.iter().filter(|x|x.0>>28==r as u32){z.clear();self.theta(rr,&self.comp[a][j],k,&mut z,m)?;self.accum(&mut tmp,&z,v,false,m,n+y.len())?;}
     for (&k,&v) in &tmp{z.clear();self.theta(rr,&self.comp[a][i],k,&mut z,m)?;self.accum(&mut y,&z,v,true,m,n+tmp.len())?;}
    }}
  }}
  Ok(y)
 }
 fn delta(&self,a:i32,rows:&Sparse,m:&mut Meter,mutation:&str)->Result<Sparse>{
  ensure!((-1..=8).contains(&a)&&!rows.is_empty()&&rows.len()<=512&&rows.windows(2).all(|x|x[0].0<x[1].0)&&rows.iter().all(|&(k,v)|k>>28<=4&&v>0&&v<Q),"invalid Ward block");
  m.add(rows.len())?;
  let factor=mul(if mutation=="scale"{1}else{self.factor},if a==-1{3}else{inv(mul(4,self.eta[a as usize]))});
  let y=if a<0{rows.iter().copied().collect()}else{self.square(a as usize,rows,m)?};
  let mut d=Acc::default();
  for (&k,&v) in &y{
   m.add(2)?;let v=mul(v,factor);
   if self.which(k){put(&mut d,k,v);}
   let(l,sg)=self.back(k);
   if self.which(l){let x=mul(mul(v,self.c),sg);put(&mut d,l,if mutation=="sign"{x}else{neg(x)});}
   m.live(rows.len()+y.len()+3*d.len())?;
  }
  m.add(d.len())?;
  let mut z:Sparse=d.into_iter().collect();z.sort_unstable();Ok(z)
 }
}
const TABLES_SHA:&str="7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1";
const JOINT_SHA:&str="23529e2ca6cf5a5d8e59bc8413fc86e01897ba38305d27a80759754fb5aeb4a6";
const CONTROL_SHA:&str="b6bc89ae456c3be010aa62e7846506a4bba13fcebc993904d91dd4b101f695d1";
const BIND_SHA:&str="fc6b55786fcec664ffd6b602cd8f561480daf7a09f35f79948d1878a355c71f9";
fn h(p:&str)->String{sha(Path::new(p)).unwrap()}
fn read<T:serde::de::DeserializeOwned>(p:&str)->T{serde_json::from_reader(fs::File::open(p).unwrap()).unwrap()}
use std::collections::BTreeMap as B;
type Matrix=[[u32;16];16];
type Stream=B<(Vec<u8>,u8),u32>;
fn add_b<K:Ord+Clone>(x:&mut B<K,u32>,k:K,v:u32){let z=(x.get(&k).copied().unwrap_or(0)+v)%Q;if z==0{x.remove(&k);}else{x.insert(k,z);}}
fn sg(n:u32)->u32{if n&1!=0{Q-1}else{1}}
fn modn(x:i64)->u32{x.rem_euclid(i64::from(Q)) as u32}
fn pow1(x:u8)->u16{1u16<<x}
fn walk(a:u8,l:&[u8],m:&[Matrix])->Stream{
 let mut d=Stream::new();
 if l.is_empty(){add_b(&mut d,(vec![],a),1);return d;}
 let j=l[0];
 for ((mut w,b),x) in walk(a,&l[1..],m){w.insert(0,j);add_b(&mut d,(w,b),x);}
 for b in 0..16{let x=m[j as usize][a as usize][b];if x!=0{for (k,y) in walk(b as u8,&l[1..],m){add_b(&mut d,k,mul(x,y));}}}
 d
}
fn creator(i:u8,z:&B<u16,u32>)->B<u16,u32>{let mut o=B::new();for (&k,&x) in z{let b=pow1(i);if k&b==0{add_b(&mut o,k|b,mul(x,sg((k&(b-1)).count_ones())));}}o}
fn dual(i:u8,z:&B<u16,u32>)->B<u16,u32>{let mut o=B::new();for (&k,&x) in z{let b=pow1(i);if k&b!=0{add_b(&mut o,k^b,mul(x,sg((k&(b-1)).count_ones())));}}o}
fn action(j:u8,z:&B<u16,u32>,m:&[Matrix],spectator:&[u32])->B<u16,u32>{
 let mut o=B::new();for (&k,&x) in z{add_b(&mut o,k,mul(spectator[j as usize],x));}
 for s in 0..16{let dz=dual(s,z);if dz.is_empty(){continue;}for n in 0..16{let a=m[j as usize][n][s as usize];if a!=0{for (w,x) in creator(n as u8,&dz){add_b(&mut o,w,mul(a,x));}}}}
 o
}
fn word(w:&[u8],mut z:B<u16,u32>,m:&[Matrix],spectator:&[u32])->B<u16,u32>{for &j in w.iter().rev(){z=action(j,&z,m,spectator);}z}
fn eval(exp:&Stream,z:&B<u16,u32>,m:&[Matrix],sp:&[u32])->B<u16,u32>{let mut o=B::new();for ((w,b),x) in exp{for (k,y) in word(w,dual(*b,z),m,sp){add_b(&mut o,k,mul(*x,y));}}o}
fn charges()->(Vec<Matrix>,Vec<(u8,u8)>){
 const PATH:&str="literal-root-controls.tsv";assert_eq!(h(PATH),"10f9d7ea72b31517f6dfdcb566b59ec0f99879360dd77a91624ac8ba00342ef2");
 let mut a=B::new();for l in fs::read_to_string(PATH).unwrap().lines(){let v=l.split_whitespace().map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>();assert_eq!(v.len(),7);let d=a.entry((v[0] as u8,v[1] as u8)).or_insert([[0u32;32];32]);let(r,s)=(v[3] as usize,v[4] as usize);assert_eq!(d[r][s],0);d[r][s]=mul(modn(v[5]),inv(modn(v[6])));}
 assert_eq!(a.len(),45);let mut mats=vec![];let mut labels=vec![];
 for (k,d) in a{let c=41224;let mut s=[[0u32;16];16];for i in 0..16{for j in 0..16{let u=(d[i][j]+mul(c,d[i][j+16]))%Q;let l=(d[i+16][j]+mul(c,d[i+16][j+16]))%Q;assert_eq!(l,mul(c,u));s[i][j]=u;}}mats.push(s);labels.push(k);}
 (mats,labels)
}
fn p120_formulas(t:&Tables,m:&[Matrix],labs:&[(u8,u8)])->Vec<Stream>{
 let mut r=vec![];for a in 0..16{
  let mut s=Stream::new();add_b(&mut s,(vec![],a),mul(17,inv(14)));
  for i in 0..9{
   let j=labs.iter().position(|&x|x==(i,9)).unwrap() as u8;let v=inv(mul(56,t.eta[i as usize]));
   for (k,x) in walk(a,&[j,j],m){add_b(&mut s,k,mul(v,x));}
  }
  r.push(s);
 }r
}
fn gz<T:serde::de::DeserializeOwned>(p:&str,x:&str)->T{assert_eq!(h(p),x);let o=std::process::Command::new("gzip").args(["-dc",p]).output().unwrap();assert!(o.status.success());serde_json::from_slice(&o.stdout).unwrap()}
fn one(t:&Tables,a:usize,k:u32,m:&mut Meter)->Result<Acc>{
 let mut d=Acc::default();t.apply(a,k,&mut d,m,1,false)?;
 let [r,_,_,_,_]=unpack(k);for i in 0..2{let rr=r as i32+1-2*i as i32;if (0..=4).contains(&rr){t.theta(rr as usize,&t.comp[a][i],k,&mut d,m)?;}}
 Ok(d)
}
fn test_hhh(t:&Tables)->Result<Value>{
 let pp="D7-2-price-10.json";let pin="a1d3f7a4f2a99319686b69b162db1703bc3cd7e5a3ad8456b27a8dee319cd6b5";ensure!(h(pp)==pin);
 let p:Value=read(pp);let site=[1,1,254,61435];ensure!(p["site"]==json!(site)&&p["choice"]==2&&p["seed_visits"]==0);
 let bank:Vec<(i8,u32,u32,u32,u32,u32,u32)>=gz("D7-2-bank-10.json.gz",p["bank"].as_str().unwrap());
 let expected:Vec<(u32,u32,u32,u32,u32,u32)>=gz("D7-2-parent-10.json.gz",p["merged_parent"].as_str().unwrap());
 ensure!(p["bank_keys"]==bank.len()&&p["keys"]==expected.len());
 let mut all=Acc::default();let mut wrong=Acc::default();let mut work=Meter::new();
 for (a,r,j,v,u,w,x) in bank{
  let k=pack(r,j,v,u,w);
  if t.good(k){put(&mut wrong,k,x);}
  let y=if a<0{[(k,1)].into_iter().collect()}else{one(t,a as usize,k,&mut work)?};
  for (k,v) in y{work.add(1)?;if t.good(k){put(&mut all,k,mul(x,v));}}work.live(all.len()+wrong.len())?;
 }
 let mut out:Sparse=all.iter().map(|(&k,&v)|(k,v)).collect();out.sort_unstable();
 let exp:Sparse=expected.into_iter().map(|(r,j,s,u,w,v)|(pack(r,j,s,u,w),v)).collect();
 ensure!(out==exp,"archived HHH parent differs, {} vs {}",out.len(),exp.len());
 ensure!(wrong!=all,"HHH gate fails to reject dropping one-letter Ward terms");
 Ok(json!({"site":site,"archive_price_sha":pin,"archive_bank_sha":p["bank"],"archive_parent_sha":p["merged_parent"],"replayed_parent_logical":row_sha(&out),"bank_keys":p["bank_keys"],"parent_keys":out.len(),"moves":work.n,"live_cap":work.peak,"negative_control_dropped_Ward_rejected":true,"scope":"archived HHH pre-parent key equality only; no squared Casimir terminal or seed contractions"}))
}
type R<K>=B<K,u32>;
const RP:&str="e9d67c266b05d1861339252ae3b7b4386ccc287842951b2df5d04f062f95c0fd";
const AS:&str="019c693de9d892e0aea11a5d4892b94efd2d9b0ebb10f0db2ebbefdd6339aa47";
fn exterior(a:u16,b:u16)->u32{
 if a&b!=0{return 0}
 sg((0..16).filter(|&j|b>>j&1!=0).map(|j|((a as u32)>>(j+1)).count_ones()).sum())
}
fn metric(m:u16,t:&Tables)->u32{(0..10).filter(|&i|m>>i&1!=0).map(|i|if i==9{4}else{t.eta[i]}).fold(1,mul)}
fn hodge(a:u16,b:u16,t:&Tables)->Option<(u16,u32)>{
 let s=exterior(a,b);if s==0{return None};let u=a|b;let d=1023^u;
 Some((d,mul(mul(s,exterior(d,u)),metric(u,t))))
}
fn top(m:u16)->bool{m&512!=0&&(m&6).count_ones()==1&&(m&24).count_ones()==1&&(m&96).count_ones()==1}
fn outer(forms:&[u16],t:&Tables)->B<u16,R<u16>>{
 let mut z=B::new();for &a in forms{for &b in forms{if let Some((d,x))=hodge(a,b,t){if top(d){let p=neg(mul(mul(x,metric(d,t)),inv(mul(metric(a,t),metric(b,t)))));add_b(z.entry(a).or_insert_with(R::new),b,p);}}}}z
}
fn inner(forms:&[u16],t:&Tables)->B<u16,Vec<(u16,u16,u32)>>{
 let mut all:B<u16,Vec<(u16,u16,u32)>>=forms.iter().map(|&d|(d,forms.iter().filter_map(|&a|hodge(a,d,t).map(|(b,x)|(a,b,mul(x,inv(metric(a,t)))))).collect())).collect();
 for d in (0..1024u16).filter(|x|x.count_ones()==4){
  let g=1023^d;let mut z=vec![];
  for &a in forms {if a&g!=a{continue;}let b=g^a;
   let (d0,x)=hodge(a,b,t).unwrap();assert_eq!(d0,d);
   z.push((a,b,mul(mul(x,metric(d,t)),inv(mul(metric(a,t),metric(b,t))))));
  }
  all.insert(d,z);
 }
 all
}
fn compact(args:&[u16],act:&B<u16,Sparse>,t:&Tables)->B<u16,Vec<(i8,u32,u32)>>{
 args.iter().map(|&b|{
 let mut o=vec![];
 if b&512==0{for &(w,x) in &act[&b]{o.push((-1,w,x));}}
 else{let d=b^512;for i in 0..9{if d&(1<<i)==0{let sg0=exterior(1<<i,d);for &(w,x) in &act[&(d|1<<i)]{o.push((i as i8,w,mul(mul(inv(7),inv(t.eta[i])),mul(sg0,x))));}}}}
 (b,o)
 }).collect()
}
fn main()->Result<()>{
 ensure!(std::env::args().count()==1,"one pinned archive only");
 assert_eq!(h("tables.json"),TABLES_SHA);let t:Tables=read("tables.json");t.validate()?;
 assert_eq!(h("abstract-stencil-container.json"),AS);let a:Value=read("abstract-stencil-container.json");let pair:B<u16,Sparse>=serde_json::from_value(a["pair"].clone())?;let act:B<u16,Sparse>=serde_json::from_value(a["spin"].clone())?;
 let site=[1,1,254,61435];let raw:Vec<(u16,u32,u32)>=gz("raw7-10.json.gz",RP);
 ensure!(raw.len()==231&&raw.windows(2).all(|x|(x[0].0,x[0].1)<(x[1].0,x[1].1))&&raw.iter().all(|(i,j,k)|i.count_ones()==7&&*j<256&&*k>0&&*k<Q));
 let p:Value=read("D7-2-price-10.json");ensure!(h("D7-2-price-10.json")=="a1d3f7a4f2a99319686b69b162db1703bc3cd7e5a3ad8456b27a8dee319cd6b5"&&p["site"]==json!(site)&&p["raw"]["raw"]==RP&&p["raw"]["words"]==11440);
 let forms:Vec<_>=pair.keys().copied().collect();assert_eq!(forms.len(),120);let ow=outer(&forms,&t);let iw=inner(&forms,&t);let comp=compact(&forms,&act,&t);
 let mut reverse=B::<u16,R<u16>>::new();for (&a,r) in &pair{for &(n,x) in r{add_b(reverse.entry(n as u16).or_default(),a,x);}}
 let pp:B<u16,B<u32,u32>>=pair.clone().into_iter().map(|(b,v)|(b,v.into_iter().collect())).collect();
 let mut strip= B::<u16,R<(u8,u32)>>::new();let st=std::time::Instant::now();
 for &(i,t,x) in &raw{for a in 0..16u8{let bit=1u16<<a;if i&bit!=0{let m=i^bit;add_b(strip.entry(m).or_default(),(a,t),mul(x,exterior(m,bit)));}}}
 // Stage 1, merge the outer HHH geometric leg for each signed six-creator row.
 let mut by_d=B::<u16,R<(u16,u8,u32)>>::new();let mut n1=Meter::new();
 for (&m,vals) in &strip{let mut sub=m;while sub!=0{
  if sub.count_ones()==2{let q=m^sub;let s=exterior(sub,q);
   let mut v=R::new();for (&a,&x) in &reverse[&sub]{if let Some(b)=ow.get(&a){for (&d,&y) in b{n1.add(1)?;add_b(&mut v,d,mul(s,mul(x,y)));}}}
   for (d,z) in v{let b=by_d.entry(d).or_default();for (&(j,t),&y) in vals{n1.add(1)?;add_b(b,(q,j,t),mul(z,y));}}
  }sub=(sub-1)&m;
 }}
 let l1=by_d.values().map(B::len).sum::<usize>();n1.live(l1+strip.values().map(B::len).sum::<usize>())?;
 // Direct seven-creator/one-dual row schedule. Expand the degree-one
 // identity on the right of the signed six-creator HHH tensor; the dual
 // keeps its old120 charge slot. No archived bank coefficient is used.
 let mut legacy_raw_packet=B::<u16,R<(u16,u8,u32)>>::new();
 let mut dead_wrong=B::<u16,R<(u16,u8,u32)>>::new();
 let mut outer_packet_moves=0u64;let mut outer_packet_max=0u64;
 for &(i,u,x) in &raw{
  let mut n=i;
  let mut pass=Meter::new();
  while n!=0{
   if n.count_ones()==2{
    let free=i^n;
    for a in 0..16u8{
     let ca=1u16<<a;if free&ca==0{continue;}
     let q=free^ca;let six=n|q;
     let signed=mul(exterior(n,q),exterior(six,ca));
     ensure!(signed!=0);
     for (&k,&y) in &reverse[&n] {if let Some(row)=ow.get(&k){
      for (&d,&z) in row {
       pass.add(1)?;
       let factor=mul(mul(x,y),z);
       add_b(legacy_raw_packet.entry(d).or_default(),(q,a,u),mul(signed,factor));
       add_b(dead_wrong.entry(d).or_default(),(q,a,u),mul(exterior(n,q),factor));
      }
     }}
    }
   }n=(n-1)&i;
  }
  pass.live(l1+legacy_raw_packet.values().map(B::len).sum::<usize>()+dead_wrong.values().map(B::len).sum::<usize>())?;
  outer_packet_moves+=pass.n;outer_packet_max=outer_packet_max.max(pass.n);
 }
 ensure!(legacy_raw_packet==by_d&&dead_wrong!=by_d,"raw7 packet schedule or wrong creator-sign negative failed");
 drop(dead_wrong);drop(legacy_raw_packet);
 // Stage 2, compute exact demanded complementary wedge with two Hodge legs.
 let mut inneracc=R::<(u16,u8,u32)>::new();let mut n2=Meter::new();let mut charged=0;let mut worst=0;let mut bound_v=Vec::new();
 let mut independent=R::<(u16,u8,u32)>::new();let mut n4=Meter::new();let mut charge4=0;let mut biggest4=0;
 for (&d,x) in &by_d{
  let need=x.keys().map(|(m,_,_)|*m).collect::<std::collections::BTreeSet<_>>();
  let mut cached=B::<u16,R<u16>>::new();
  for &m in &need {
   let mut v=R::<u16>::new();
   for &(a,b,z) in &iw[&d]{for &(c,e,h) in &iw[&b]{
    let mut dot=0;
    for (&i,&u) in &pp[&a]{n2.add(1)?;if (i as u16)&m==i as u16{
     let j=m^(i as u16);if let Some(&v)=pp[&c].get(&(j as u32)){dot=(dot+mul(mul(u,v),exterior(i as u16,j)))%Q;}
    }}
    add_b(&mut v,e,mul(mul(z,h),dot));
   }}
   cached.insert(m,v);
   n2.live(l1+inneracc.len()+cached.values().map(B::len).sum::<usize>())?;charged+=n2.n;worst=worst.max(n2.n);n2=Meter::new();
  }
  for (&(m,j,u),&x) in x{for (&b,&y) in &cached[&m]{n2.add(1)?;add_b(&mut inneracc,(b,j,u),mul(x,y));}}
  n2.live(l1+inneracc.len()+cached.values().map(B::len).sum::<usize>())?;charged+=n2.n;worst=worst.max(n2.n);bound_v.push(json!([d,need.len(),n2.n]));n2=Meter::new();
  // Independent literal basis resolution: gather a pair2 for each subset
  // of the 4-letter mask, carry both factors and the ordered complement.
  for (&(m,j,u),&z) in x {
   let mut q=m;while q!=0{
    if q.count_ones()==2{
     let other=m^q;let ss=exterior(q,other);
     for (&a,&pa) in &reverse[&q]{for &(a1,b,v) in &iw[&d]{n4.add(1)?;if a1!=a{continue;}
      for &(c,e,h) in &iw[&b]{n4.add(1)?;if let Some(&q0)=pp[&c].get(&(other as u32)){
       add_b(&mut independent,(e,j,u),mul(mul(pa,q0),mul(mul(v,h),mul(ss,z))));
      }}
     }}
    }q=(q-1)&m;
   }
   n4.live(l1+independent.len())?;
   charge4+=n4.n;biggest4=biggest4.max(n4.n);n4=Meter::new();
  }charge4+=n4.n;biggest4=biggest4.max(n4.n);n4=Meter::new();
 }
 ensure!(inneracc==independent,"independent subset/complement row sum differs");
 let mut meter=Meter::new();let mut bank=R::<(i8,u32,u8,u32,u32,u32)>::new();
 for ((b,j,u),x) in &inneracc{for &(g,w,y) in &comp[b]{meter.add(1)?;add_b(&mut bank,(g,site[0],*j,*u,site[2],w),mul(*x,y));}}
 meter.live(bank.len()+inneracc.len())?;
 let expected:Vec<(i8,u32,u8,u32,u32,u32,u32)>=gz("D7-2-bank-10.json.gz",p["bank"].as_str().unwrap());
 let out:Vec<_>=bank.iter().map(|(&(g,r,j,t,u,w),&x)|(g,r,j,t,u,w,x)).collect();
 ensure!(out==expected,"full golden archive bank mismatch, ours {}, expected {}",out.len(),expected.len());
 ensure!(l1 as u64==p["folded_outer"].as_u64().unwrap()&&inneracc.len()as u64==p["folded_inner"].as_u64().unwrap());
 // Convert the signed bank through the unchanged literal one-letter Ward
 // and Cartan gate. This check does not recover the abstract PBW geometry.
 let mut par=Acc::default();let mut m0=Meter::new();
 for (g,r,j,t0,u,w,x) in out{
  let k=pack(r,j as u32,t0,u,w);let v=if g<0{[(k,1)].into_iter().collect()}else{one(&t,g as usize,k,&mut m0)?};
  for (q,y) in v{m0.add(1)?;if t.good(q){put(&mut par,q,mul(x,y));}}
 }
 let mut act0:Sparse=par.into_iter().collect();act0.sort_unstable();let ex:Vec<(u32,u32,u32,u32,u32,u32)>=gz("D7-2-parent-10.json.gz",p["merged_parent"].as_str().unwrap());
 ensure!(act0==ex.into_iter().map(|(r,j,t,u,w,x)|(pack(r,j,t,u,w),x)).collect::<Vec<_>>());
 let out=json!({"site":site,"scope":"Legacy signed HHH full raw7-to-parent golden, no v1, archived raw input only.","raw":RP,"bundle":AS,"bank_keys":bank.len(),"bank_archive":p["bank"],"parent_keys":act0.len(),"parent_archive":p["merged_parent"],"parent_logical":row_sha(&act0),"omitted_last_creator_sign_rejected":true,"retained_source":{"outer":l1,"inner":inneracc.len()},
 "independence":"Full native signed bank reconstructed from raw7, not used as an input; two schedules exact at inner merge. Identity on degree one resolved by ordered C_a B_a via sign of joining M and a; need independent new compact PBW geometry-to-native comparison before v1.",
 "moves":{"outer":n1.n,"outer_degree_one_packet":outer_packet_moves,"outer_packet_max_raw_row":outer_packet_max,"demanded_wedge_inner":charged,"independent_inner":charge4,"bank":meter.n,"ward":m0.n,"worst_per_leg":worst,"independent_worst_per_leg":biggest4},
 "bounds":{"moves_per_block":CAP,"live_per_block":LIVE,"wall_seconds_per_block":210,"seed_visits":0,"elapsed_s":st.elapsed().as_secs_f64()},"center_ell":"not applied at pre-Ward parent stage: negative (A-cB)/2 and +1/4 with (17+K)/14 belong to physical convention once","remaining":"Not an end-to-end check of the new abstract PBW HHH packet or v1; no native seed contraction performed by this control."});
 let raw=serde_json::to_vec_pretty(&out)?;fs::write("hhh-archived-golden.json",&raw)?;println!("{} {out}",hex(Sha256::new().chain_update(raw)));
 Ok(())
}
