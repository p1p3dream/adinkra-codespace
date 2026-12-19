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
mod split {
use std::{collections::{BTreeMap,HashMap},io::Write};
type W=[i8;5]; type K=(u16,u8,u8,u8);
type Row=Vec<(usize,i64)>;
fn gam(a:u8,m:u8)->Option<(u8,i64)>{let b=1<<(a%5);if (m&b!=0)!=(a>=5){return None}Some((m^b,1-2*((m&(b-1)).count_ones()%2) as i64))}
fn es(m:u8,r:u8)->Option<(u8,i64)>{let (a,b)=if r<4{(r,r+6)}else{(3,4)};let (n,x)=gam(b,m)?;let (j,y)=gam(a,n)?;Some((j,x*y))}
fn ev(a:u8,r:u8)->Option<(u8,i64)>{if r<4{if a==r+1{Some((r,1))}else if a==r+5{Some((r+6,-1))}else{None}}else if a==9{Some((3,1))}else if a==8{Some((4,-1))}else{None}}
fn wt(m:u8,i:usize)->i8{2*((m>>i)&1) as i8-1}
fn vw(a:u8,i:usize)->i8{if a as usize%5!=i{0}else if a<5{2}else{-2}}
type Z=BTreeMap<K,i128>;
fn sign(m:u16,n:u16)->i128{if (0..16).filter(|&i|n>>i&1!=0).map(|i|((m as u32)>>(i+1)).count_ones()).sum::<u32>()%2==0{1}else{-1}}
fn add(z:&mut Z,k:K,x:i128){let v=z.get(&k).copied().unwrap_or(0)+x;if v==0{z.remove(&k);}else{z.insert(k,v);}}
fn trans(a:u8,r:u8,low:bool)->Option<(u8,i64)>{if low{(0..10).find_map(|j|ev(j,r).filter(|&(i,_)|i==a).map(|(_,s)|(j,s)))}else{ev(a,r)}}
fn sp(a:u8,r:u8,low:bool)->Option<(u8,i64)>{if low{(0..32).find_map(|j|es(j,r).filter(|&(i,_)|i==a).map(|(_,s)|(j,s)))}else{es(a,r)}}
fn vect(k:u16,r:u8,low:bool)->Vec<(u16,i128)>{
(0..10).filter(|&j|k>>j&1!=0).filter_map(|j|{let (i,s)=trans(j,r,low)?;if k>>i&1!=0{return None}let m=k^(1<<j);Some((m|(1<<i),s as i128*sign(1<<j,m)*sign(1<<i,m))) }).collect()
}
pub(super) fn step(z:&Z,r:u8,low:bool,ms:&[u8],pair:bool)->Z{
let mut out=Z::new();
for (&(k,a,b,v),&coef) in z{
if !pair {
if let Some((m,s))=sp(v,r,low){add(&mut out,(k,a,b,m),coef*s as i128);}
for (j,t,flip) in [(a,b,false),(b,a,true)]{if let Some((m,s))=trans(j,r,low){if m!=t {add(&mut out,(k,m.min(t),m.max(t),v),coef*if (m>t)^flip{-s as i128}else{s as i128});}}}
}
for (j,&w) in ms.iter().enumerate(){if k>>j&1==0{continue}if let Some((m,s))=sp(w,r,low){
let l=ms.binary_search(&m).unwrap();if k>>l&1!=0{continue}
let kk=k^(1<<j);add(&mut out,(kk^(1<<l),a,b,v),coef*s as i128*sign(1<<j,kk)*sign(1<<l,kk));
}}
}
out
}

fn lift(z:Z,ms:&[u8],pair:bool)->HashMap<u16,Z>{
let mut rows=BTreeMap::<u16,(BTreeMap<u16,i128>,Z)>::new();
let mut queue=std::collections::VecDeque::from([(BTreeMap::from([(7,1)]),z)]);
while let Some((mut a,mut b))=queue.pop_front(){
while let Some((&i,&x))=a.first_key_value(){
if let Some((aa,bb))=rows.get(&i){
for (&k,&y) in aa {let z=a.get(&k).copied().unwrap_or(0)-x*y;if z==0{a.remove(&k);}else{a.insert(k,z);}}
for (&k,&y) in bb {add(&mut b,k,-x*y);}
}else{
for y in a.values_mut(){assert_eq!(*y%x,0);*y/=x;}
for y in b.values_mut(){assert_eq!(*y%x,0);*y/=x;}
for r in 0..5{
let mut next=BTreeMap::new();for (&k,&v) in &a{for (h,t) in vect(k,r,true){let z=next.get(&h).copied().unwrap_or(0)+t*v;if z==0{next.remove(&h);}else{next.insert(h,z);}}}
queue.push_back((next,step(&b,r,true,ms,pair)));
}
rows.insert(i,(a.clone(),b.clone()));break;
}
}
if a.is_empty(){assert!(b.is_empty());}
}
assert_eq!(rows.len(),120);
let mut out=HashMap::new();
for (&i,(a,b)) in rows.iter().rev(){
let mut x=b.clone();
for (&k,&c) in a.iter().skip(1){let y:&Z=&out[&k];for (&j,&v) in y{add(&mut x,j,-c*v);}}
out.insert(i,x);
}
for (&k,z) in &out{for r in 0..5{
let a=step(z,r,false,ms,pair);let mut b=Z::new();for (h,c) in vect(k,r,false){for (&j,&v) in &out[&h]{add(&mut b,j,c*v);}}
assert_eq!(a,b);
}}
out
}
}
fn pair_join(a:&Sparse,b:&Sparse)->R<u16>{
 let mut d=R::new();for &(m,x) in a{for &(n,y) in b{let z=exterior(m as u16,n as u16);if z!=0{add_b(&mut d,m as u16|n as u16,mul(mul(x,y),z));}}}d
}
fn native_legacy(t:&Tables,pair:&B<u16,Sparse>)->Result<(B<(u16,u16,u8),u32>,Value)>{
 let forms=pair.keys().copied().collect::<Vec<_>>();let inn=inner(&forms,t);let ou=outer(&forms,t);
 let par:Vec<(u16,u16,u8,u8,u32)>=gz("oldmap-120.json.gz","b1a95d28c270ed53b24aab91c130108695a2582c1e13a401c55454a153469aaf");
 let mut source=B::<u16,Vec<(u16,u8,u8,u32)>>::new();for (w,g,j,s,z) in par{source.entry(w).or_default().push((g,j,s,z));}
 let mut by=B::<u16,Vec<(u16,u32)>>::new();for (&a,o) in &ou{for (&b,&x) in o{by.entry(b).or_default().push((a,x));}}
 let mut out=B::<(u16,u16,u8),u32>::new();let mut ps=B::new();let mut total=0;let mut max=0;let mut n_6=0;let start=Instant::now();
 for (d,row) in by {
  let mut co=R::<(u16,u16)>::new();let mut n=Meter::new();
  for &(a,b,z) in &inn[&d]{for &(c,e,h) in &inn[&b]{
   let q=ps.entry((a,c)).or_insert_with(||pair_join(&pair[&a],&pair[&c]));
   for (&m,&x) in q.iter(){n.add(1)?;if n.n==250_000{total+=n.n;max=max.max(n.n);n=Meter::new();}add_b(&mut co,(m,e),mul(mul(z,h),x));}
  }}
  n.live(co.len()+out.len()+ps.values().map(B::len).sum::<usize>())?;total+=n.n;max=max.max(n.n);
  let mut six=R::<(u16,u16)>::new();let mut n=Meter::new();
  for (a,k) in row {for (&(m,e),&x) in &co{for &(v,y) in &pair[&a]{
   n.add(1)?;if n.n==250_000{total+=n.n;max=max.max(n.n);n=Meter::new();}let sg=exterior(v as u16,m);if sg!=0{add_b(&mut six,(v as u16|m,e),mul(mul(x,k),mul(y,sg)));}
  }}}
  n.live(six.len()+co.len()+out.len()+ps.values().map(B::len).sum::<usize>())?;total+=n.n;max=max.max(n.n);n_6+=six.len();
  let mut n=Meter::new();
  for ((m,e),x) in six{for &(g,j,s,y) in &source[&e]{
   n.add(1)?;if n.n==250_000{total+=n.n;max=max.max(n.n);n=Meter::new();}let bit=1<<j;let z=exterior(m,bit);if z!=0{add_b(&mut out,(m|bit,g,s),mul(mul(x,y),z));}
  }}
  n.live(out.len()+ps.values().map(B::len).sum::<usize>())?;total+=n.n;max=max.max(n.n);
 }
 Ok((out,json!({"metered_moves":total,"worst_guarded_chunk":max,"six_terms_per_outer_merged_sum":n_6,"pair_wedges":ps.len(),"elapsed_s":start.elapsed().as_secs_f64()})))
}
const HHH:&str="9fdbc56fa659ec06294c4f7aaebbe1657bf787a3bd34087ebaaa56527a9c9d49";
const LHH:&str="4f12c39bbda626f4b7ec38e04c5da7e06acaab58ceb8e91afa13eaf8d32f6568";
const ROOT:&str="c4bfa6b472f93bab3c225e40e8831f1593c9c5d95e3d1922fac3bf88fe1734c3";
fn split_read(f:&str,hx:&str)->B<(u16,u8,u8,u8),i128>{
 assert_eq!(h(f),hx);fs::read_to_string(f).unwrap().lines().skip(1).map(|line|{
 let t:Vec<i128>=line.split_whitespace().map(|v|v.parse().unwrap()).collect();assert_eq!(t.len(),5);((t[0]as u16,t[1]as u8,t[2]as u8,t[3]as u8),t[4])
 }).collect()
}
fn transform(z:&B<(u16,u8,u8,u8),i128>)->Result<B<(u16,u16,u8),u32>>{
 let rt=24297;let ms:Vec<u8>=(0..32u8).filter(|a|a.count_ones()%2==1).collect();
 let sc=inv(((1u64<<49)%u64::from(Q))as u32);
 let mut z:B<_,i128>=z.iter().map(|(&k,&x)|(k,i128::from(mul(sc,x.rem_euclid(i128::from(Q)) as u32)))).collect();z.retain(|_,v|*v!=0);
 let mut compact=B::new();
 for (r,a) in [(3,neg(rt)),(4,mul(2,rt))]{
  for (k,v) in split::step(&z,r,true,&ms,false){add_b(&mut compact,k,mul(a,v.rem_euclid(i128::from(Q))as u32));}
 }
 ensure!(h("checked-letters.tsv")==ROOT);
 let mut map=B::new();for line in fs::read_to_string("checked-letters.tsv")?.lines().filter(|x|x.starts_with("0 ")){
  let t:Vec<u32>=line.split_whitespace().map(|n|n.parse().unwrap()).collect();map.insert(t[1]as u8,(t[2]as u8,t[3]));
 }
 assert_eq!(map.len(),16);
 let mut o=B::new();
 for ((mask,a,b,s),x) in compact{
  let (s0,sc)=map[&s];let mut nm=0;let mut y=mul(x,sc);
  for (i,t) in ms.iter().enumerate(){if mask>>i&1!=0{let (n,sc)=map[t];let n=1<<n;y=mul(mul(y,sc),exterior(nm,n));nm|=n;}}
  add_b(&mut o,(nm,(1<<a)|(1<<b),s0),y);
 }
 Ok(o)
}
fn main()->Result<()>{
 ensure!(std::env::args().count()==1,"read-only source audit only");
 assert_eq!(h("tables.json"),TABLES_SHA);let t:Tables=read("tables.json");t.validate()?;
 assert_eq!(h("abstract-stencil-container.json"),AS);let a:Value=read("abstract-stencil-container.json");let pair:B<u16,Sparse>=serde_json::from_value(a["pair"].clone())?;
 let (native,work)=native_legacy(&t,&pair)?;
 let hhh=split_read("hhh.out",HHH);let lhh=split_read("lhh.out",LHH);
 ensure!(hhh.len()==12700&&lhh.len()==hhh.len()&&hhh.iter().all(|(k,v)|lhh.get(k)==Some(&-*v)));
 let comp=transform(&hhh)?; let comp2=transform(&lhh)?;
 ensure!(comp2.len()==comp.len()&&comp.iter().all(|(k,v)|comp2.get(k)==Some(&neg(*v))));
 let fixed=mul(64,24297);assert_eq!(fixed,48025);
 let mismatches=comp.iter().filter(|(k,v)|native.get(k)!=Some(&mul(fixed,**v))).count();let missing=native.keys().filter(|k|!comp.contains_key(k)).count();
 eprintln!("full C^7 tensor compare: native {}, abstract {}, mismatches {mismatches}, native-only {missing}",native.len(),comp.len());
 for (g,k,t,expect) in [(9,11034,6,16387),(65,3355,13,49134)]{eprintln!("archived anchor {k},{g},{t} actual {:?} translated {:?} expected {expect}",native.get(&(k,g,t)),comp.get(&(k,g,t)).map(|v|mul(fixed,*v)));}
 ensure!(mismatches==0&&missing==0,"abstract/native common tensor mismatch");
 let (shadow,inverse)=inverse_shadow()?;ensure!(shadow==native,"PBW T(W,b) image differs; shadow {}, native {}",shadow.len(),native.len());
 let refs=seal_native_refs()?;
 let p=serde_json::to_vec(&native.into_iter().map(|((m,g,s),v)|[m as u32,g as u32,s as u32,v]).collect::<Vec<_>>())?;
 fs::write("common-tensor-native.json",&p)?;
 let out=json!({"scope":"Read-only reference-norm common quotient source tensor. No seed, physical site or pole evaluation.","source":HHH,"lhh":LHH,
 "common_input":"compact n∧X1∧X2∧X3; highest-to-compact uses rt(-F4+2F5)","scale_abstract_to_native":fixed,"abstract_PBW_after_T":inverse,"pure_physical_anchors":refs,"common_coordinates_sha":hex(Sha256::new().chain_update(&p)),
 "coordinates":comp.len(),"basis_arrow":"signed native creator and spin16 monomial conversions, geometric legs stay in archived ordered split chart","work":work});
 fs::write("source-common-audit.json",serde_json::to_vec_pretty(&out)?)?;
 println!("{out}");
 Ok(())
}
fn native_vector(i:u8)->R<u16>{
 let rt=24297;
 if i==4{return [(1,1),(512,inv(mul(2,rt)))].into();}
 if i==9{return [(1,inv(2)),(512,neg(inv(mul(4,rt))))].into();}
 let u=i%5;let a=1<<(2*u+1);let b=1<<(2*u+2);
 if i<5{[(a,1),(b,1)].into()}else{[(a,inv(2)),(b,neg(inv(2)))].into()}
}
fn expand_w(w:u16)->R<u16>{
 let mut z=R::from([(0,1)]);for i in 0..10 {if w>>i&1!=0{
  let mut q=R::new();for (&k,&x) in &z{for (b,v) in native_vector(i){let s=exterior(k,b);if s!=0{add_b(&mut q,k|b,mul(mul(x,v),s));}}}z=q;
 }}z
}
fn inverse_shadow()->Result<(B<(u16,u16,u8),u32>,Value)>{
 let p="HHH-inverse-native.tsv";let by=fs::read(p)?;let dig=hex(Sha256::new().chain_update(&by));let s=std::str::from_utf8(&by)?;
 ensure!(s.lines().next().unwrap().contains("-64*8192/(562949953421312*1811939328*16384)"));
 let modu=|v:i128|v.rem_euclid(i128::from(Q)) as u32;
 let scale=mul(modu(-64i128*8192),inv(modu((1i128<<49)*1811939328*16384)));
 let raw:Vec<(u16,u16,u8,u8,u32)>=gz("oldmap-120.json.gz","b1a95d28c270ed53b24aab91c130108695a2582c1e13a401c55454a153469aaf");
 let mut t=B::<(u16,u8),Vec<(u16,u8,u32)>>::new();for (w,g,a,j,v) in raw{t.entry((w,a)).or_default().push((g,j,v));}
 let mut tw=B::<(u16,u8),R<(u16,u8)>>::new();for w in (0..1024u16).filter(|m|m.count_ones()==3){
  for (x,c) in expand_w(w){for a in 0..16u8{let d=tw.entry((w,a)).or_default();if let Some(f)=t.get(&(x,a)){for &(g,j,v) in f{add_b(d,(g,j),mul(v,c));}}}}
 }
 let mut out=B::new();let mut n=0;let mut moves=0;let mut max=0;
 for l in s.lines().skip(1){
  let q:Vec<i128>=l.split_whitespace().map(|v|v.parse().unwrap()).collect();let (m,w,b,z)=(q[0]as u16,q[1]as u16,q[2]as u16,q[3]);
  ensure!(m.count_ones()==7&&w.count_ones()==3&&b.count_ones()==1);
  let mut met=Meter::new();
  for (&(g,j),&x) in &tw[&(w,b.trailing_zeros()as u8)]{met.add(1)?;add_b(&mut out,(m,g,j),mul(mul(modu(z),scale),x));}
  met.live(out.len()+tw.values().map(B::len).sum::<usize>())?;moves+=met.n;max=max.max(met.n);n+=1;
 }
 ensure!(n==57920);
 Ok((out,json!({"rows":n,"source":dig,"normalized_scale_field":scale,"applications":moves,"largest_per_word":max,"dual_comparison":"signed T(W,b) on all geometry coordinates"})))
}
fn seal_native_refs()->Result<Value>{
 let p="D7-first4.json";let hin="d19d968834d4814154d6e86be81ba66f2ed3fd597ce039664bbe42b87db4edd0";ensure!(h(p)==hin);
 let s:Value=read(p);let route:Value=read("route12.json");const RH:&str="49e38785083b18dc9d5a8da092360d1ddb536d62f05db6b627c5d3afffb1b331";
 ensure!(h("route12.json")==RH&&s["selection"]==RH&&route["choice"]==2&&route["name"]=="D7-210-222");
 let mut q=vec![];
 for (i,z) in [38603,60649,43681,58027].into_iter().enumerate(){
  let p=format!("native-{i}.json");let sh=h(&p);ensure!(s["sources"][i]==sh&&s["rows"][i]==z);
  let r:Value=read(&p);ensure!(r["index"]==i&&r["ell_order"]==-2&&r["prime"]==Q&&r["normalized_ell"]==z&&r["scope"].as_str().unwrap().starts_with("Raw degree-seven triple Hodge 210"));
  let passes=r["scalar_passes"].as_array().unwrap();let (mut n,mut v,mut y)=(0,0,0);for s in passes{ensure!(s["first"]==n);n=s["next"].as_u64().unwrap();v+=s["visits"].as_u64().unwrap();y=(y+s["sum"].as_u64().unwrap())%u64::from(Q);}
  ensure!(r["native_visits"]==v&&z as u64==y);
  q.push(json!({"receipt":sh,"index":i,"signed_ell":z,"native_visits":v,"keys":n}));
 }
 Ok(json!({"selection":RH,"reference_collection":hin,"records":q,"normalization":"pure old HHH (not mixed); negative geometric center, old120 projector and ell +1/4 retained once"}))
}
