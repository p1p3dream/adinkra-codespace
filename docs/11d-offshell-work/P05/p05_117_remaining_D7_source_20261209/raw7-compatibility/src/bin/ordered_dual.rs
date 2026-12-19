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
fn main()->Result<()>{
 ensure!(std::env::args().count()==1,"no physical-input mode");
 ensure!(h("tables.json")==TABLES_SHA);let t:Tables=read("tables.json");t.validate()?;
 let (m,l)=charges();
 let p=p120_formulas(&t,&m,&l);
 let mut checks=0;let mut no_cross=0;
 let spec:Vec<u32>=(0..45).map(|i|3+i*7).collect();
 let mut states:Vec<B<u16,u32>>=vec![];
 for s in 0..16u8{states.push([(pow1(s),1)].into());}
 states.push([(0x0037u16,7),(0x0107,201),(0x0899,65520),(0x007f,123)].into());
 for (i,e) in p.iter().enumerate(){
  for z in &states{
   let mut proj=B::new();for (&k,&v) in z{add_b(&mut proj,k,mul(17*inv(14)%Q,v));}
   for a in 0..9u8{
    let j=l.iter().position(|&x|x==(a,9)).unwrap() as u8;
    for (k,x) in word(&[j,j],z.clone(),&m,&spec){add_b(&mut proj,k,mul(inv(mul(56,t.eta[a as usize])),x));}
   }
   let direct=dual(i as u8,&proj);let sp=eval(e,z,&m,&spec);ensure!(direct==sp);checks+=1;
   let omitted:Stream=e.iter().filter(|((w,_),_)|w.len()!=1).map(|(k,&v)|(k.clone(),v)).collect();if direct!=eval(&omitted,z,&m,&spec){no_cross+=1;}
  }
 }
 ensure!(no_cross>0);
 let mut creator_checks=0;let creators:[u8;7]=[0,2,4,7,9,12,15];
 let cm=|word:&[u8],z:&B<u16,u32>|{let mut y=z.clone();for &j in word.iter().rev(){y=creator(j,&y);}y};
 for g in 0..45u8{for z in &states[..4]{
  let lhs=action(g,&cm(&creators,z),&m,&spec);
  let mut rhs=cm(&creators,&action(g,z,&m,&spec));
  for pos in 0..7{let j=creators[pos];for i in 0..16u8{let v=m[g as usize][i as usize][j as usize];if v==0{continue;}let mut order=creators;order[pos]=i;for (k,x) in cm(&order,z){add_b(&mut rhs,k,mul(x,v));}}}
  ensure!(lhs==rhs);creator_checks+=1;
 }}
 let hhh=test_hhh(&t)?;
 let arr:Vec<_>=p.iter().enumerate().map(|(a,e)|json!({"dual":a,"terms":e.iter().map(|((w,b),&v)|json!([w.iter().map(|&x|l[x as usize]).collect::<Vec<_>>(),b,v])).collect::<Vec<_>>()})).collect();
 let bytes=serde_json::to_vec_pretty(&arr)?;fs::write("ordered-dual-coefficients.json",&bytes)?;
 let ok=json!({"scope":"Constructor and a single already archived HHH parent replay; no v1/native scalar/site1401 interaction",
 "prime":Q,"A_orientation":"[J,C_j]=sum_i A[i,j] C_i; B_i J=J B_i+sum_j A[i,j] B_j",
 "projector":"B_i times 17/14+sum_{a=0}^8 J_(a,9)^2/(56 eta_a); center branch stays external",
 "constructor":hex(Sha256::new().chain_update(&bytes)),"native_tables":TABLES_SHA,"formal_checks":checks,"missing_mixed_terms_detected":no_cross,"seven_creator_Liebniz_checks":creator_checks,
 "archived_HHH_post_bank_equality":hhh,"physical_bridge":"not yet exported: the constructor emits Ward words with a rightmost dual. Need the literal same-frame contracted old120 compact anchor B_j U84 (the selected pre-Casimir degree-one compact seed, not a vacuum vector), in native vacuum indexed rows, or a degree-one anchor permitting that exact dual extraction. The HHH check starts with the archived already formed native bank and cannot certify the upstream B_j-to-geometry map."});
 let by=serde_json::to_vec_pretty(&ok)?;fs::write("ordered-dual-audit.json",&by)?;println!("ordered-dual audit {} {ok}",hex(Sha256::new().chain_update(by)));
 Ok(())
}
