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
pub(crate) type Acc=Map<u32,u32>;
#[derive(Deserialize)]
struct Action {right:Vec<(usize,usize,u32)>,j:Vec<Sparse>,w:Vec<Sparse>}
#[derive(Deserialize)]
pub(crate) struct Tables {q:u32,c:u32,factor:u32,eta:Vec<u32>,primitive:Vec<Vec<Sparse>>,actions:Vec<Action>,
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
#[inline] pub(crate) fn unpack(k:u32)->[usize;5]{[(k>>28) as usize,((k>>24)&15) as usize,((k>>16)&255) as usize,((k>>8)&255) as usize,(k&255) as usize]}
#[inline] pub(crate) fn pack(r:u32,j:u32,t:u32,u:u32,w:u32)->u32{r<<28|j<<24|t<<16|u<<8|w}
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
 #[inline] fn good(&self,k:u32)->bool{if self.weights.is_empty(){return true}let [r,j,t,u,w]=unpack(k);let mut xs=[0;4];for (i,x) in xs.iter_mut().enumerate(){*x=(3*Q+self.gate[0][i][w]-self.gate[1][i][t]-self.gate[2][i][u]-self.gate[3][i][j])%Q;}self.weights[r].binary_search(&xs).is_ok()}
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
pub(crate) fn p120(k:u32,dual:u8,ordered:&serde_json::Value,gated:bool)->Result<Acc>{
 let mut t:Tables=read("tables.json");assert_eq!(h("tables.json"),TABLES_SHA);t.validate()?;
 // J on degree zero has no charge-spin row. Delay the full input
 // weight test until rightmost dual index is restored.
 for a in &mut t.actions[..9]{for row in &mut a.j{row.clear();}} if !gated{t.weights.clear();}
 let mut total=Acc::default();
 let coeff=&ordered[dual as usize]["terms"];
 let mut work=Meter::new();
 for term in coeff.as_array().unwrap(){
  let mut p:Acc=[(k,1)].into_iter().collect();
  for label in term[0].as_array().unwrap(){
   let a=label[0].as_u64().unwrap() as usize;assert_eq!(label[1],9);
   let mut q=Acc::default();
   for (&k,&v) in &p{
    let mut y=Acc::default();t.apply(a,k,&mut y,&mut work,1,false)?;
    let r=unpack(k)[0] as i32;
    for i in 0..2 {let rr=r+1-2*i as i32;if (0..=4).contains(&rr){t.theta(rr as usize,&t.comp[a][i],k,&mut y,&mut work)?;}}
    for (f,x) in y{put(&mut q,f,mul(x,v));work.add(1)?;}
   }
   p=q;
  }
  let b=term[1].as_u64().unwrap() as u32;let x=term[2].as_u64().unwrap() as u32;
  for (k,y) in p {let a=(k&0xf0ff_ffff)|(b<<24);if t.good(a){put(&mut total,a,mul(x,y));}}
 }
 Ok(total)
}
pub(crate) fn direct_p120(k:u32)->Result<Acc>{
 let mut t:Tables=read("tables.json");t.validate()?;t.weights.clear();
 let mut a=Acc::default();let mut w=Meter::new();
 put(&mut a,k,mul(17,inv(14)));
 for j in 0..9{for (out,x) in t.square(j,&vec![(k,1)],&mut w)?{put(&mut a,out,mul(inv(mul(56,t.eta[j])),x));}}
 Ok(a)
}
type V32=[u32;32];
type G32=[[u32;32];32];
fn mat(m:&G32,x:&V32)->V32{std::array::from_fn(|i|m[i].iter().zip(x).fold(0,|a,(k,v)|(a+mul(*k,*v))%Q))}
fn comb32(y:&mut V32,x:&V32,c:u32){for (p,v) in y.iter_mut().zip(x){*p=(*p+mul(c,*v))%Q;}}
struct Tangent{basis:Vec<G32>,sol:std::collections::BTreeMap<usize,(V32,[u32;38])>,p:V32,non:[G32;9]}
fn tangent(t:&Tables)->Tangent{
 let mut ba=vec![];
 for j in 0..36 {let mut d=[[0;32];32];for i in 0..16{for &(v,x) in &t.actions[9+j].j[i]{d[i][v as usize]=x;d[i+16][v as usize+16]=x;}}ba.push(d);}
 for v in [16,0]{let mut d=[[0;32];32];for i in v..v+16{d[i][i]=1;}ba.push(d);}
 let mut p=[0;32];for i in [0,7,24,31]{p[i]=1;}
 let mut sol=std::collections::BTreeMap::<usize,(V32,[u32;38])>::new();
 for (j,t) in ba.iter().enumerate(){
  let mut a=mat(t,&p);let mut b=[0;38];b[j]=1;
  while let Some(i)=a.iter().position(|x|*x!=0){let k=a[i];
   if let Some((v,w))=sol.get(&i){comb32(&mut a,v,neg(k));for (p,x) in b.iter_mut().zip(w){*p=(*p+mul(neg(k),*x))%Q;}}
   else{let z=inv(k);for v in &mut a{*v=mul(*v,z);}for v in &mut b{*v=mul(*v,z);}sol.insert(i,(a,b));break;}
  }
 }
 assert_eq!(sol.len(),23);
 ensure_root();
 let mut non=[[[0;32];32];9];
 for l in fs::read_to_string("literal-root-controls.tsv").unwrap().lines(){
  let a:Vec<i64>=l.split_whitespace().map(|v|v.parse().unwrap()).collect();if a[1]!=9{continue;}let (r,s)=(a[3]as usize,a[4]as usize);
  non[a[0] as usize][r][s]=mul((-a[5]).rem_euclid(Q as i64)as u32,inv(a[6]as u32));
 }
 Tangent{basis:ba,sol,p,non}
}
fn ensure_root(){assert_eq!(h("literal-root-controls.tsv"),"10f9d7ea72b31517f6dfdcb566b59ec0f99879360dd77a91624ac8ba00342ef2");}
impl Tangent{
 fn matching(&self,mut x:V32)->(Sparse,G32){
  let target=x;let mut h=[0u32;38];
  while let Some(i)=x.iter().position(|v|*v!=0){let z=x[i];let (v,k)=&self.sol[&i];comb32(&mut x,v,neg(z));for (p,y) in h.iter_mut().zip(k){*p=(*p+mul(z,*y))%Q;}}
  let mut out=[[0;32];32];for (a,b) in h.iter().zip(&self.basis){if *a!=0{for (x,y) in out.iter_mut().zip(b){comb32(x,y,*a);}}}
  assert_eq!(mat(&out,&self.p),target);
  (h.into_iter().enumerate().filter(|(_,x)|*x!=0).map(|(i,x)|(i as u32,x)).collect(),out)
 }
 fn parts(&self,a:usize,s:u32)->(Sparse,Sparse){
  let n: G32=std::array::from_fn(|i|std::array::from_fn(|j|mul(self.non[a][i][j],mul(if j<16{s}else{1},if i<16{inv(s)}else{1}))));
  let one=mat(&n,&self.p);let (b,g)=self.matching(one);let raw=mat(&n,&one);let inner=mat(&g,&one);let mut c=raw;comb32(&mut c,&inner,Q-1);let(out,m)=self.matching(c);let mut proof=mat(&m,&self.p);comb32(&mut proof,&inner,1);assert_eq!(raw,proof);(b,out)
 }
}
fn coeff(s:u32,r:usize)->u32 {
 let mut p=[0u32;5];p[0]=1;for v in 1..=5{if v!=s{
  let mut q=[0;5];let z=inv((s+Q-v)%Q);for i in 0..5{q[i]=(q[i]+mul(mul(neg(v),z),p[i]))%Q;if i<4{q[i+1]=(q[i+1]+mul(z,p[i]))%Q;}}p=q;
 }}p[r]
}
pub(crate) fn raw_direct_p120(k:u32)->Result<Acc>{
 let t:Tables=read("tables.json");t.validate()?;let tg=tangent(&t);let mut out=Acc::default();let mut mm=Meter::new();
 put(&mut out,k,mul(17,inv(14)));
 let rout=unpack(k)[0];
 for a in 0..9{
  let mut spin=Acc::default();t.apply(a,k,&mut spin,&mut mm,1,false)?;
  let scale=inv(mul(56,t.eta[a]));
  for s in 1..=5 {
   let (b,full)=tg.parts(a,s);let e=coeff(s,rout);let mut sp=1;
   for r in 0..5{
    let f=mul(scale,mul(e,sp));sp=mul(sp,s);if f==0{continue;}
    let dest=|x| (x&0x0fff_ffff)|((r as u32)<<28);
    for (&l,&v) in &spin{
     let mut z=Acc::default();t.apply(a,l,&mut z,&mut mm,1,false)?;
     for (j,w) in z{put(&mut out,dest(j),mul(mul(f,v),w));}
     let mut z=Acc::default();t.theta(r,&b,l,&mut z,&mut mm)?;
     for (j,w) in z{put(&mut out,j,mul(mul(mul(2,f),v),w));}
    }
    let mut z=Acc::default();t.theta(r,&full,k,&mut z,&mut mm)?;
    for (j,w) in z{put(&mut out,j,mul(f,w));}
    let mut z=Acc::default();t.theta(r,&b,k,&mut z,&mut mm)?;
    for (j,w) in z{let mut y=Acc::default();t.theta(r,&b,j,&mut y,&mut mm)?;for (j,u) in y{put(&mut out,j,mul(mul(f,w),u));}}
   }
  }
 }
 Ok(out)
}
fn mm_power(k:usize,s:usize,p:&V32,mm:&[Option<G32>;8])->V32{
 if k==0{return if s==0{*p}else{[0;32]};}if s.count_ones()<k as u32{return [0;32];}
 let mut t=s;let mut x=[0;32];
 while t!=0{if let Some(g)=&mm[t]{comb32(&mut x,&mat(g,&mm_power(k-1,s^t,p,mm)),1);}t=(t-1)&s;}
 x
}
impl Tangent{
 fn word_parts(&self,word:&[usize],s:u32)->[Sparse;8]{
  let full=(1usize<<word.len())-1;let mut target=[[0;32];8];target[0]=self.p;
  for (z,&a) in word.iter().enumerate(){
   let n: G32=std::array::from_fn(|i|std::array::from_fn(|j|mul(self.non[a][i][j],mul(if j<16{s}else{1},if i<16{inv(s)}else{1}))));
   for x in 0..1<<z{target[x|(1<<z)]=mat(&n,&target[x]);}
  }
  let mut mats:[Option<G32>;8]=[None;8];let mut co:[Sparse;8]=std::array::from_fn(|_|vec![]);
  for d in 1..=word.len(){for a in 1..=full{if a.count_ones()!=d as u32{continue;}
   let mut x=target[a];for k in 2..=d{comb32(&mut x,&mm_power(k,a,&self.p,&mats),neg(inv(if k==2{2}else{6})));}
   let (v,b)=self.matching(x);co[a]=v;
   let mut check=mat(&b,&self.p);
   for k in 2..=d{comb32(&mut check,&mm_power(k,a,&self.p,&mats),inv(if k==2{2}else{6}));}
   assert_eq!(check,target[a]);mats[a]=Some(b);
  }}co
 }
}
fn terms(t:&Tables,c:&[Sparse;8],a:usize,n:usize,r:usize,k:u32,w:&mut Meter)->Result<Acc>{
 if a==0{return Ok(if n==0{[(k,1)].into_iter().collect()}else{Acc::default()})}
 if n==0||n>a.count_ones()as usize{return Ok(Acc::default());}
 let mut out=Acc::default();let mut x=a;
 while x!=0{
  if (a^x).count_ones()>=n as u32-1 && !c[x].is_empty(){
   let mut z=Acc::default();t.theta(r,&c[x],k,&mut z,w)?;
   for (b,u) in z{for (j,v) in terms(t,c,a^x,n-1,r,b,w)?{put(&mut out,j,mul(u,v));w.add(1)?;}}
  }x=(x-1)&a;
 }
 Ok(out)
}
fn full_word(t:&Tables,tg:&Tangent,k:u32,word:&[usize],work:&mut Meter)->Result<Acc>{
 assert!((1..=3).contains(&word.len()));let f=(1usize<<word.len())-1;
 let mut spin:[Acc;8]=std::array::from_fn(|_|Acc::default());spin[0].insert(k,1);
 for (i,&a) in word.iter().enumerate(){for m in 0..1<<i{
   let mut z=Acc::default();for (&x,&v) in &spin[m]{t.apply(a,x,&mut z,work,v,false)?;}spin[m|(1<<i)]=z;
 }}
 let mut out=Acc::default();let rout=unpack(k)[0];
 for s in 1..=5{
  let c=tg.word_parts(word,s);let e=coeff(s,rout);let mut sp=1;
  for r in 0..5{
   let a=mul(e,sp);sp=mul(sp,s);if a==0{continue;}
   for g in 0..=f {let mask=f^g;for n in 0..=mask.count_ones()as usize{
    let scale=mul(a,inv(match n{0|1=>1,2=>2,_=>6}));
    for (&k,&v) in &spin[g] {
     let k=(k&0x0fff_ffff)|((r as u32)<<28);
     for (j,x) in terms(t,&c,mask,n,r,k,work)?{put(&mut out,j,mul(mul(scale,v),x));work.add(1)?;}
    }
   }}
  }
 }
 Ok(out)
}
pub(crate) fn raw_direct_p210_known(k:u32)->Result<Acc>{
 let t:Tables=read("tables.json");t.validate()?;let tg=tangent(&t);
 let mut out=Acc::default();
 for b in [7,8]{
  for (j,x) in full_word(&t,&tg,k,&[b],&mut Meter::new())? {put(&mut out,j,mul(mul(14,inv(8)),x));}
  for a in 0..9{for (j,x) in full_word(&t,&tg,k,&[b,a,a],&mut Meter::new())? {put(&mut out,j,mul(inv(mul(32,t.eta[a])),x));}}
 }
 Ok(out)
}
/// Archived output_repr('120',..) on a native n-containing three-form.
/// (word-leading root, compact input form, coefficient).
pub(crate) fn n_leg_120(eta:&[u32],b:u16)->Vec<(usize,u16,u32)>{
 assert_eq!(b.count_ones(),3);assert_ne!(b&512,0);let c=b^512;
 (0..9).filter(|i|c&(1<<i)==0).map(|i|{
  let v=1u16<<i;let x=sg0((c&(v-1)).count_ones());
  (i,c|v,mul(x,inv(mul(7,eta[i]))))
 }).collect()
}
fn sg0(e:u32)->u32{if e&1==0{1}else{Q-1}}
pub(crate) fn n_leg_algebra_controls()->usize{
 let t:Tables=read("tables.json");t.validate().unwrap();
 let mut n=0;
 for b in (512..1024u16).filter(|f|f.count_ones()==3){
  let terms=n_leg_120(&t.eta,b);assert_eq!(terms.len(),7);
  let mut c=0;
  for (i,compact,x) in terms{
   // J_(i,n)e_i = eta_i e_n. Remove e_i at its original exterior
   // position and insert e_n at the end. No other leg is e_i or e_n.
   assert_eq!((compact^(1<<i))|512,b);
   let before=(compact&((1<<i)-1)).count_ones();
   let after=(compact>>(i+1)).count_ones();assert_eq!(before+after,2);
   c=(c+mul(mul(x,t.eta[i]),sg0(after)))%Q;
  }
  assert_eq!(c,1);n+=1;
 }
 n
}
pub(crate) fn raw_direct_n_p120(k:u32,i:usize)->Result<Acc>{
 let t:Tables=read("tables.json");t.validate()?;let tg=tangent(&t);let mut out=Acc::default();
 for (j,x) in full_word(&t,&tg,k,&[i],&mut Meter::new())?{put(&mut out,j,mul(mul(17,inv(14)),x));}
 for a in 0..9{for (j,x) in full_word(&t,&tg,k,&[i,a,a],&mut Meter::new())?{put(&mut out,j,mul(inv(mul(56,t.eta[a])),x));}}
 Ok(out)
}
