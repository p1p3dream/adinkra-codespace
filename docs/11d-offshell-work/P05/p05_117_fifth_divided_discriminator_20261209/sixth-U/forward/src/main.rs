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
 let k=x[0].as_u64().unwrap()as usize;if k!=6{continue}let r=x[1].as_u64().unwrap()as usize;
 let u=x[2].as_u64().unwrap()as u8;let m:u16=x[3].as_array().unwrap().iter().map(|j|1u16<<j.as_u64().unwrap()).sum();
 assert_eq!(r+16-m.count_ones()as usize,5+2*k);
 assert!(data[k][r].insert((u,m),f(num(&x[4].to_string())*inv(num(&x[5].to_string())))).is_none());
 }
let grid=String::from_utf8(pin("grid.tsv","c2f24bd00b1381c6af2a76cb71ce495f530f92a31bf7360eb196260f5cb7e612")).unwrap().lines().map(|l|l.split_whitespace().take(9).map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>()).collect::<Vec<_>>();let mut admitted=0;
for line in fs::read_to_string(&ar[5]).unwrap().lines(){let j:Value=serde_json::from_str(line).unwrap();let id=j["axis"].as_u64().unwrap()as usize;
let cb=fs::read_to_string(format!("banks/{id}.tsv")).unwrap();let mut cov=vec![];for l in cb.lines(){let (m,v)=l.split_once('\t').unwrap();cov.push((m.parse::<u16>().unwrap(),num(v)));}
let mut out=vec![V::new();5];for rt in 0..5{for (&(u,m),&w) in &dd[rt]{for &(ms,n) in &cov{if ms&m!=ms{continue}let mut mo=m;let mut v=f(w*n);for i in 0..16{if (ms>>i)&1!=0{let (mm,sg)=theta(mo,i,false).unwrap();mo=mm;v=f(v*sg);}}put(&mut out[rt],(u,mo),v);}}}
let v=&grid[id];let mk=|s:usize|m(|i,j|axes.iter().zip(v).map(|(a,b)|b*match s{0=>a.0[i][j],1=>a.1[i][j],_=>a.2[i][j]}).sum());let a0=mk(0);let ac=[Compact::new(mk(1)),Compact::new(mk(2))];let c=axes.iter().zip(v).map(|(a,b)|a.3*b).sum::<i64>();let d=axes.iter().zip(v).map(|(a,b)|a.4*b).sum::<i64>();let q=mul(&a0,&a0)[0][0];let mut rhs=vec![];for i in 0..16{for p in 0..16{let b=a0[i][15-p]*h(p);if b!=0{rhs.push(Rail(i,p,-b,true));}}}
let den=inv(num(j["denominator"].as_str().unwrap()));let mut bins=[0;5];for rt in 0..5{let mut tar=vec![out[rt].keys().copied().collect::<T>()];for l in 0..4{tar.push(right_pre(&rhs,&tar[l]));}
for l in 0..=4{let x=4-l;let r=rt+x;if r>4{continue}let mut v=lambda(&data[6][r],&tar[l],&ac,x,0,r as u8,c,d,q-c*d);
for h in (0..l).rev(){v=right_fw(&rhs,&v,&tar[h]);}let value=v.iter().fold(0,|s,(k,b)|f(s+b*out[rt][k]));bins[l]=f(bins[l]+f(4*inv(286*4194304))*f(inv((1i64<<(8+l))*fac(l))*value));}}
let refv=j["right_splits"][6].as_array().unwrap().iter().map(|v|f(num(v.as_str().unwrap())*den)).collect::<Vec<_>>();assert_eq!(bins.as_slice(),refv.as_slice());println!("node {id}: k6 all forward signed right/lambda bins {:?}; total {}",bins,f(bins.iter().sum()));admitted+=1;}assert!(admitted>0);
}
