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
fn bin(n:i64,k:usize)->i64{let v=(0..k).map(|i|n-i as i64).product::<i64>();v/[1,1,2,6,24][k]}
fn lc(x:usize,y:usize,i:usize,j:usize,r:i64,c:i64,d:i64,k:i64)->i64{
 let mut z=0;
 for n in 0..=(x-i).min(y-j){
 z=f(z+bin(4-r-j as i64,n)*pow(k,n)*f(bin(r-i as i64-n as i64,x-i-n)*pow(c,x-i-n))*f(bin(4-r-j as i64-n as i64,y-j-n)*pow(d,y-j-n)));
 }
 f(z*s((y+j) as u32)*inv([1,1,2,6,24][i]*[1,1,2,6,24][j]))
}
fn lambda(seed:&V,target:&T,ac:&[Compact;2],xd:usize,yu:usize,r:u8,c:i64,d:i64,q:i64)->V{
 let mut all=V::new();
 for i in 0..=xd{for j in 0..=yu{
 let w=lc(xd,yu,i,j,r as i64,c,d,q);if w==0{continue;}
 let order:Vec<_>=std::iter::repeat_n(1,j).chain(std::iter::repeat_n(0,i)).collect(); // P first then R
 let mut ts=vec![target.clone()];
 for &action in order.iter().rev(){ts.push(ac[action].pre(ts.last().unwrap()));}
 let mut x:V=ts.last().unwrap().iter().filter_map(|k|seed.get(k).map(|&v|(*k,v))).collect();
 for (a,&action) in order.iter().enumerate(){x=ac[action].fw(&x,&ts[order.len()-a-1]);}
 for (k,v) in x{put(&mut all,k,v*w);}
 }}
 all
}
fn fac(n:usize)->i64{(1..=n as i64).product()}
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
 let mut data:Vec<Vec<V>>=vec![vec![V::new();5];7];
 for x in j["entries"].as_array().unwrap(){
 let k=x[0].as_u64().unwrap()as usize;if k>6{continue}let r=x[1].as_u64().unwrap()as usize;
 let u=x[2].as_u64().unwrap()as u8;let m:u16=x[3].as_array().unwrap().iter().map(|j|1u16<<j.as_u64().unwrap()).sum();
 assert_eq!(r+16-m.count_ones()as usize,5+2*k);
 assert!(data[k][r].insert((u,m),f(num(&x[4].to_string())*inv(num(&x[5].to_string())))).is_none());
 }
let mut cov=vec![];let cb=pin(&ar[4],"aea206744d59ecc3f67af39f4647ed98b3d632d82a957a97652f32a7fdf635ca");for l in std::str::from_utf8(&cb).unwrap().lines(){let (m,v)=l.split_once('\t').unwrap();cov.push((m.parse::<u16>().unwrap(),v.parse::<i64>().unwrap()));}assert_eq!(cov.len(),198);
// Independent antisymmetrization via half a local commutator rather than Wick subtraction.
fn one(a:usize,x:(u16,usize),b:i64,z:&mut H<(u16,usize),i64>){for down in [true,false]{let i=if down{a}else{15-a};if let Some((t,g))=theta(x.0,i,!down){*z.entry((t,x.1+usize::from(down))).or_default()+=b*g*(if down{1}else{h(a)});}}}
fn two(a:usize,b:usize,m:(u16,usize))->H<(u16,usize),i64>{let mut v=H::new();for(x,y,sg)in [(a,b,1),(b,a,-1)]{let mut w=H::new();one(x,m,sg,&mut w);for(k,c)in w{one(y,k,c,&mut v);}}for c in v.values_mut(){assert_eq!(*c%2,0);*c/=2;}v}
let mut left=vec![vec![V::new();9];5];
for rt in 0..5{for (&(u,m),&w)in &dd[rt]{for &(ms,n)in &cov{
let mut twist=1;let mut order=vec![];let mut v=H::from([((m,0usize),1i64)]);for i in 0..8{let hi=15-i;let lo=ms&(1<<i)!=0;let up=ms&(1<<hi)!=0;if lo{order.push(i)}if up{order.push(hi)}if !lo&&!up{continue}let mut tmp=H::new();for(k,c)in v{if lo&&up{for(j,e)in two(i,hi,k){*tmp.entry(j).or_default()+=c*e}}else{one(if lo{i}else{hi},k,c,&mut tmp);}}v=tmp;}
for(j,h)in order.iter().enumerate(){for m in &order[..j]{if m>h{twist=-twist}}}
for((z,ld),e)in v{put(&mut left[rt][ld],(u,z),f(w*n)*f(e*twist));}
}}}
let j:Value=serde_json::from_str(fs::read_to_string(&ar[5]).unwrap().lines().next().unwrap()).unwrap();assert_eq!(j["axis"],0);let ac=[Compact::new(axes[0].1),Compact::new(axes[0].2)];let mut by_k=[0;7];let mut mixed=0;let mut cells=vec![];
for k in 0..7{for rt in 0..5{for l in 0..=8{let x=6+k as i32-l as i32;let y=6-k as i32-(8-l)as i32;let r=rt as i32+x-y;if x<0||y<0||!(0..=4).contains(&r){continue}
let x=x as usize;let y=y as usize;let t=left[rt][l].keys().copied().collect::<T>();let v=lambda(&data[k][r as usize],&t,&ac,x,y,r as u8,0,0,1);
let z=f(v.iter().fold(0,|s,(a,v)|f(s+v*left[rt][l][a]))*f(16*inv(1024*256)));
if x>0&&y>0&&z!=0{mixed+=1;cells.push((k,rt,l,z));}by_k[k]=f(by_k[k]+z);
}}}let den=inv(num(j["denominator"].as_str().unwrap()));for k in 0..7{assert_eq!(by_k[k],f(num(j["right_splits"][k][0].as_str().unwrap())*den));}
assert!(mixed>0);let mut rev=[Compact::new(axes[0].2),Compact::new(axes[0].1)];let mut nfail=0;let mut dropped=0;
for(k,rt,l,z)in cells{let x=6+k-l;let y=6-k-(8-l);let tar=left[rt][l].keys().copied().collect::<T>();let r=(rt as i64+x as i64-y as i64)as usize;
// Same scalar factors, but R and P applied in the wrong order.
let mut val=0;let mut baseonly=0;for i in 0..=x{for j in 0..=y{let c=lc(x,y,i,j,r as i64,0,0,1);if c==0{continue}let order:Vec<_>=std::iter::repeat_n(1,i).chain(std::iter::repeat_n(0,j)).collect();let mut need=vec![tar.clone()];for &v in order.iter().rev(){need.push(rev[v].pre(need.last().unwrap()));}let mut v:V=need.last().unwrap().iter().filter_map(|g|data[k][r].get(g).map(|e|(*g,*e))).collect();for (t,p)in order.iter().enumerate(){v=rev[*p].fw(&v,&need[order.len()-t-1]);}let cval=c*v.iter().fold(0,|s,(g,w)|f(s+w*left[rt][l][g]));val=f(val+cval);if i+j==0{baseonly=f(baseonly+cval);}}}
dropped+=usize::from(f(baseonly*f(16*inv(1024*256)))!=z);nfail+=usize::from(f(val*f(16*inv(1024*256)))!=z);}
assert!(dropped>0);println!("PASS zero-right physical axis0: all seven seed-order bins {by_k:?} mod 65521; {mixed} nonzero mixed compact cells; {nfail} changed when reversing physical P then R order; the compact-omission mutation changes {dropped} cells.");
}
