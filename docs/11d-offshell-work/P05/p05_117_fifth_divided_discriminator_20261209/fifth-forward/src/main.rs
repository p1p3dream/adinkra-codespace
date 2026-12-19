use std::{collections::{HashMap as H,HashSet as S},fs,process::Command,time::Instant};
use serde_json::Value;use sha2::{Sha256,Digest};
const P:i64=65521;
type K=(u8,u16);type V=H<K,i64>;type T=S<K>;type M=[[i64;16];16];
fn f(x:i64)->i64{x.rem_euclid(P)} fn s(n:u32)->i64{if n%2==0{1}else{-1}} fn h(i:usize)->i64{s((i&5).count_ones())}
fn pow(mut a:i64,mut n:usize)->i64{let mut z=1;while n>0{if n%2==1{z=f(z*a)}a=f(a*a);n/=2;}z}
fn inv(a:i64)->i64{assert_ne!(f(a),0);pow(a,65519)}
fn num(x:&str)->i64{let z=x.trim_start_matches('-').bytes().fold(0,|a,b|f(10*a+i64::from(b-b'0')));if x.starts_with('-'){f(-z)}else{z}}
fn put(z:&mut V,k:K,c:i64){if c!=0{let a=z.entry(k).or_default();*a=f(*a+c);}}
fn pin(p:&str,sha:&str)->Vec<u8>{let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),sha);b}
fn m(g:impl Fn(usize,usize)->i64)->M{std::array::from_fn(|i|std::array::from_fn(|j|g(i,j)))}
fn a(x:&M,y:&M,t:i64)->M{m(|i,j|x[i][j]+t*y[i][j])}
fn mul(x:&M,y:&M)->M{m(|i,j|(0..16).map(|k|x[i][k]*y[k][j]).sum())}
fn op(u:u8,p:usize)->Option<(u8,i64)>{let i=p.min(15-p);let b=1<<i;if (u&b!=0)!=(p<8){return None;}Some((u^b,s((u&(b-1)).count_ones())*if p<8{-2*h(i)}else{1}))}
fn theta(m:u16,i:usize,w:bool)->Option<(u16,i64)>{let b=1<<i;if (b&m!=0)==w{return None;}Some((m^b,s((m&(b-1)).count_ones())))}
type E=Vec<Vec<(usize,i64)>>;
struct Compact{spin:E,rev:E,rad:Vec<(usize,usize,i64)>}
impl Compact{
 fn new(n:M)->Self{
 let mut spin:E=vec![vec![];256];let mut rev=spin.clone();let mut rad=vec![];
 for i in 0..16{for j in 0..16{let c=n[j][i];if c!=0{rad.push((j,i,c));}}}
 for u in 0..=255u8{let mut row=H::<usize,i64>::new();
  for &(j,i,c) in &rad{if let Some((v,b))=op(u,15-i){if let Some((w,a))=op(v,j){*row.entry(w as usize).or_default()+=-c*h(i)*a*b;}}}
  for (v,c) in row{if c!=0{let z=f(c*inv(4));spin[u as usize].push((v,z));rev[v].push((u as usize,z));}}
 }
 Self{spin,rev,rad}
 }
 fn around(&self,k:K,reverse:bool,mut g:impl FnMut(K,i64)){
  let (u,m)=k;
  for &(v,c) in &(if reverse{&self.rev}else{&self.spin})[u as usize]{g((v as u8,m),c);}
  for &(i,j,c) in &self.rad{let (i,j)=if reverse{(j,i)}else{(i,j)};
    if let Some((n,b))=theta(m,j,false){if let Some((w,a))=theta(n,i,true){g((u,w),c*a*b);}}
  }
 }
 fn pre(&self,t:&T)->T{let mut z=T::new();for &k in t{self.around(k,true,|j,_|{z.insert(j);});}z}
 fn fw(&self,v:&V,t:&T)->V{let mut z=V::new();for (&k,&c) in v{self.around(k,false,|j,a|if t.contains(&j){put(&mut z,j,a*c)});}z}
}
#[derive(Clone,Copy)]
struct Rail(usize,usize,i64,bool); // packed i from common base, active p, coeff signed, down?
fn around(r:&[Rail],k:K,reverse:bool,mut g:impl FnMut(K,i64)){
 let (u,m)=k;for &Rail(i,p,c,d) in r{
 // down -g P_R W_i; up +h_i g P_R I_bar(i) already in c.
 let ri=if d{i}else{15-i};let w=d^reverse;
 if let Some((mi,a))=theta(m,ri,w){
  let ui=if reverse{u^(1<<p.min(15-p))}else{u};
  if let Some((uo,b))=op(ui,p){assert!(!reverse||uo==u);
   g((if reverse{ui}else{uo},mi),c*a*b*s(ui.count_ones() as u32));
  }
 }
 }
}
fn right_pre(r:&[Rail],t:&T)->T{let mut z=T::new();for &k in t{around(r,k,true,|j,_|{z.insert(j);});}z}
fn right_fw(r:&[Rail],v:&V,t:&T)->V{let mut z=V::new();for (&k,&c) in v{around(r,k,false,|j,a|if t.contains(&j){put(&mut z,j,a*c)});}z}
fn sign(u:u32)->i64{s(u)}
include!("khat.rs");
fn fac(d:usize)->i64{(1..=d as i64).product()}
fn bin(n:i64,k:usize)->i64{(0..k).map(|i|n-i as i64).product::<i64>()/fac(k)}
fn genpow(x:i64,n:usize)->i64{(0..n).fold(1,|a,j|f(a*f(x-j as i64)*inv(j as i64+1)))}
fn pf(l:usize,n:usize)->i64{
 let mut v=[0;4];for t in 0..4{for i in 0..=6{for j in 0..=2{let alpha=f(-2-(i+j)as i64*inv(2));v[t]=f(v[t]+s(j as u32)*bin(6,i)*bin(2,j)*genpow(alpha,t+2)*inv(256));}}}
 for _ in 0..l {let w=v;for k in 0..4{v[k]=f((0..=k).map(|j|s(j as u32)*inv(2*j as i64+1)*w[k-j]).sum());}} f(v[n]*inv((1i64<<l)*fac(l)))
}
fn alt(seq:&mut Vec<usize>,rem:&[usize],mask:u16,ph:i64,z:&mut H<u16,i64>){if rem.is_empty(){let(mut st,mut nt)=(H::from([(mask,ph)]),H::new());for &a in seq.iter(){for (m,b) in st.drain(){
for down in [true,false]{let i=if down{a}else{15-a};if let Some((mm,c))=theta(m,i,!down){*nt.entry(mm).or_default()+=b*c*if down{1}else{h(a)};}}}std::mem::swap(&mut st,&mut nt);}for(m,b)in st{*z.entry(m).or_default()+=b;}return}for i in 0..rem.len(){let mut r=rem.to_vec();seq.push(r.remove(i));alt(seq,&r,mask,ph*s(i as u32),z);seq.pop();}}
fn step(v:&V,r:&[Rail],reverse:bool)->V{let mut w=V::new();for(&k,&c)in v{around(r,k,reverse,|j,b|put(&mut w,j,b*c))}w.retain(|_,v|*v!=0);w}
fn dot(a:&V,b:&V)->i64{if a.len()>b.len(){return dot(b,a)}a.iter().fold(0,|s,(k,v)|f(s+v*b.get(k).unwrap_or(&0)))}
fn main(){
 let ar:Vec<_>=std::env::args().collect();
 let b=pin(&ar[1],"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
 let ga=|v:usize|m(|i,j|{let p=72+2*(1024*v+32*i+j);i16::from_le_bytes([b[p],b[p+1]])as i64});
 let gg:Vec<_>=(0..11).map(ga).collect();let zero=m(|_,_|0);
 let mut axes=vec![(gg[0],mul(&gg[0],&gg[7]),a(&zero,&mul(&gg[0],&gg[2]),-1),0,0)];
 for k in 2..=5{for t in [-2,2]{
 let (u,v,c,d)=if k==2{(zero,zero,1,t)}else{(a(&mul(&gg[k],&gg[7]),&mul(&gg[7],&gg[k+5]),-t),a(&mul(&gg[2],&gg[k]),&mul(&gg[2],&gg[k+5]),t),0,0)};
 axes.push((a(&gg[k],&gg[k+5],t),u,v,c,d));
 }}
 let det:Value=serde_json::from_slice(&pin(&ar[2],"526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b")).unwrap();
 let mut dd:Vec<V>=vec![V::new();5];
 for x in det["literal_read"].as_array().unwrap(){let r=x[0].as_u64().unwrap()as usize;let k=(x[1].as_u64().unwrap()as u8,x[2].as_u64().unwrap()as u16);
 let v=f(num(x[3].as_str().unwrap())*inv(num(x[4].as_str().unwrap())));assert!(dd[r].insert(k,v).is_none());}
 pin(&ar[3],"8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796");
 let src=Command::new("gzip").args(["-dc",&ar[3]]).output().unwrap();assert!(src.status.success());let j:Value=serde_json::from_slice(&src.stdout).unwrap();
 let mut data:Vec<Vec<V>>=vec![vec![V::new();5];6];
 for x in j["entries"].as_array().unwrap(){
 let k=x[0].as_u64().unwrap()as usize;if k>5{continue}let r=x[1].as_u64().unwrap()as usize;
 let u=x[2].as_u64().unwrap()as u8;let m:u16=x[3].as_array().unwrap().iter().map(|j|1u16<<j.as_u64().unwrap()).sum();
 assert_eq!(r+16-m.count_ones()as usize,5+2*k);
 assert!(data[k][r].insert((u,m),f(num(&x[4].to_string())*inv(num(&x[5].to_string())))).is_none());
 }
let q=-2;let axis=1usize;let g0=axes[axis].0;assert_eq!(axes[axis].1,zero);assert_eq!(axes[axis].2,zero);assert_eq!((axes[axis].3,axes[axis].4),(1,-2));
let khat=kh(&g0,&axes,&axes.iter().map(|a|mul(&a.0,&a.0)[0][0]).collect::<Vec<_>>());let mut rails=vec![];
for i in 0..16{for p in 0..16{let b=g0[i][15-p]*h(p);if b!=0{rails.push(Rail(i,p,-b,true));rails.push(Rail(i,p,b*h(i),false));}}}
let mut back=vec![];for rt in 0..5{let mut v=V::new();
for (&(u,m),&w)in &dd[rt]{assert_eq!(m.count_ones(),11+rt as u32);for(&mask,&a)in &khat{let mut z=H::new();let ids=(0..16).filter(|&i|mask&(1<<i)!=0).collect::<Vec<_>>();alt(&mut vec![],&ids,m,1,&mut z);for(m,n)in z{assert_eq!(n%24,0);put(&mut v,(u,m),f(-2*w*inv(1024))*f(a*(n/24)));}}}v.retain(|_,c|*c!=0);let mut b=vec![v];for i in 0..3{b.push(step(&b[i],&rails,true));}back.push(b);}
let mut groups=[0;6];let mut bins=[[0;7];6];let now=Instant::now();for k in 0..6{for r in 0..5{let mut front=data[k][r].clone();for depth in 0..=3{for l in 0usize..=6{let b=l.min(3);if depth!=l-b{continue;}for rt in 0..5{let twice=rt as i64-r as i64+2*k as i64+4+l as i64;if twice%2!=0{continue}let down=twice/2;let up=4+l as i64-down;if down<0||up<0{continue}let mut c=0;for n in 0..=(6-l)/2{
let x=5+k as i64-n as i64-down;let y=5-k as i64-n as i64-up;
if x<0||y<0||x>r as i64||y>4-r as i64{continue}assert_eq!(r as i64,rt as i64+x-y);
c=f(c+f(bin(r as i64,x as usize)*bin(4-r as i64,y as usize)*pow(2,y as usize))*f(pf(l,n)*pow(q,n)));
}if c!=0{let w=f(c*dot(&front,&back[rt][b]));groups[k]=f(groups[k]+w);bins[k][l]=f(bins[k][l]+w);}}}if depth<3{front=step(&front,&rails,false);}}}}
let ex:Value=serde_json::from_slice(&fs::read(&ar[4]).unwrap()).unwrap();assert_eq!(ex["node"],1);let den=inv(num(ex["denominator"].as_str().unwrap()));for k in 0..6{assert_eq!(groups[k],f(den*num(ex["groups"][k].as_str().unwrap())));}
let val=f(groups.iter().sum());let w=bins.iter().map(|p|p[6]).sum::<i64>();let mutv=f(val+(fac(6)-1)*w);assert_ne!(mutv,val);assert_ne!(groups[5],0);println!("PASS independent forward/cut F_65521 at node1, k=0..5 {:?}, total {}, sign-flip k5 {}, omit k5 {}, omit right 6! {}. {}s. {:?}",groups,val,f(val-2*groups[5]),f(val-groups[5]),mutv,now.elapsed().as_secs_f64(),bins);
}
