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
fn pre()->[[i64;5];9]{
 fn times(a:[i64;5],b:[i64;5])->[i64;5]{std::array::from_fn(|i|f((0..=i).map(|j|a[j]*b[i-j]).sum()))}
 let mut a=[0;5];let mut choose=1;
 for j in 0..=8{
  let alpha=f((-4-j as i64)*inv(2));let mut b=[0;5];b[0]=1;
  for n in 1..=4{b[n]=f(b[n-1]*f(alpha-(n-1)as i64)*inv(n as i64));}
  for k in 0..=4{a[k]=f(a[k]+f(choose*inv(256))*b[k]);}
  choose=choose*(8-j as i64)/(j as i64+1);
 }
 assert_eq!(a[1],f(-4));assert_eq!(a[2],f(41*inv(4)));assert_eq!(a[3],f(-85*inv(4)));
 let t=std::array::from_fn(|i|f(s(i as u32)*inv((2*i+1)as i64)));
 let mut p=[[0;5];9];p[0]=a;for i in 1..=8{p[i]=times(t,p[i-1]);}p
}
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
 let mut data:Vec<Vec<V>>=vec![vec![V::new();5];5];
 for x in j["entries"].as_array().unwrap(){
 let k=x[0].as_u64().unwrap()as usize;if k>4{continue}let r=x[1].as_u64().unwrap()as usize;
 let u=x[2].as_u64().unwrap()as u8;let m:u16=x[3].as_array().unwrap().iter().map(|j|1u16<<j.as_u64().unwrap()).sum();
 assert_eq!(r+16-m.count_ones()as usize,5+2*k);
 assert!(data[k][r].insert((u,m),f(num(&x[4].to_string())*inv(num(&x[5].to_string())))).is_none());
 }
 let pref=pre();
 for file in ar.iter().skip(4){
 let pilot:Value=serde_json::from_str(fs::read_to_string(file).unwrap().trim()).unwrap();
 let w:Vec<i64>=pilot["v"].as_array().unwrap().iter().map(|x|x.as_i64().unwrap()).collect();
 let mx=|k:usize|m(|i,j|axes.iter().zip(&w).map(|(a,b)|b*match k{0=>a.0[i][j],1=>a.1[i][j],_=>a.2[i][j]}).sum());
 let a0=mx(0);let q=mul(&a0,&a0)[0][0];
 let c:i64=axes.iter().zip(&w).map(|(a,b)|a.3*b).sum();let d:i64=axes.iter().zip(&w).map(|(a,b)|a.4*b).sum();
 let ac=[Compact::new(mx(1)),Compact::new(mx(2))];
 let mut rhs:[Vec<Rail>;2]=[vec![],vec![]];
 for i0 in 0..16{for p in 0..16{
 let b=a0[i0][15-p]*h(p);if b!=0{rhs[0].push(Rail(i0,p,-b,true));rhs[1].push(Rail(i0,p,b*h(i0),false));}
 }}
 assert_eq!(q,pilot["q"].as_i64().unwrap());
 let mut groups=[[0i64;5];5];let mut splitf=[[0i64;9];5];let start=Instant::now();
 for rout in 0..=4{
 let target:T=dd[rout].keys().copied().collect();
 // Backward support only. Supports depend on counts but not k or source values.
 let mut supp:Vec<Vec<T>>=vec![vec![T::new();5];9];supp[0][0]=target;
 for l in 1..=8{for u in 0..=4.min(l){let d=l-u;
  if d>0{let z=right_pre(&rhs[0],&supp[d-1][u]);supp[d][u].extend(z);}
  if u>0{let z=right_pre(&rhs[1],&supp[d][u-1]);supp[d][u].extend(z);}
 }}
 for k in 0..=4{for x in 0..=4{for y in 0..=4-x{
 let rr=rout as i64+x as i64-y as i64;
 if !(0..=4).contains(&rr)||x>rr as usize||y>4-rr as usize{continue;}
 for n in 0..=4-k{
 if x+n>4+k||y+n>4-k{continue;}
 let d0=4+k-x-n;let u0=4-k-y-n;let l=d0+u0;
 let c0=f(f(pref[l][n]*pow(q,n))*inv((1i64<<l)*fac(l)));
 if c0==0||supp[d0][u0].is_empty(){continue;}
 let mut layers:Vec<Vec<V>>=vec![vec![V::new();u0+1];d0+1];
 layers[d0][u0]=lambda(&data[k][rr as usize],&supp[d0][u0],&ac,x,y,rr as u8,c,d,q-c*d);
 for steps in (1..=l).rev(){for u in 0..=u0.min(steps){let d=steps-u;if d>d0{continue}
  let st=std::mem::take(&mut layers[d][u]);
  if d>0{for (z,v) in right_fw(&rhs[0],&st,&supp[d-1][u]){put(&mut layers[d-1][u],z,v);}}
  if u>0{for (z,v) in right_fw(&rhs[1],&st,&supp[d][u-1]){put(&mut layers[d][u-1],z,v);}}
 }}
 let val=layers[0][0].iter().fold(0,|z,(k,v)|f(z+v*dd[rout][k]));
 groups[k][n]=f(groups[k][n]+val*c0);splitf[k][l]=f(splitf[k][l]+val*c0);
 }
 }}}
 }
 let den=inv(num(pilot["den"].as_str().unwrap()));
 let expect:Vec<_>=pilot["nums"].as_array().unwrap().iter().map(|n|f(num(n.as_str().unwrap())*den)).collect();
 let got:Vec<_>=groups.iter().map(|v|f(v.iter().sum())).collect();
 println!("pilot {file} q {q} case groups {groups:?}; by right degree {splitf:?}; forward {got:?}; reference {expect:?}; seconds {:.3}",start.elapsed().as_secs_f64());
 assert_eq!(got,expect);
 let total=f(got.iter().sum());let mut omission=None;let mut signmut=None;let mut factorial=None;
 for k in 0..=4{for n in 0..=4-k{if groups[k][n]!=0{omission=Some((k,n,f(total-groups[k][n])));signmut=Some((k,n,f(total-2*groups[k][n])));}}}
 for k in 0..=4{for l in 2..=8{let v=f(total+(fac(l)-1)*splitf[k][l]);if v!=total{factorial=Some((k,l,v));}}}
 println!("baseline {total}, missing-case {:?}, sign flip {:?}, missing right factorial {:?}",omission.unwrap(),signmut.unwrap(),factorial.unwrap());
 }
}
