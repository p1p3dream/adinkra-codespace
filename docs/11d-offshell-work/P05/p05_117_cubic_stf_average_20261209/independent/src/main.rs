use std::{collections::{HashMap as H,HashSet as S,BTreeMap as B},fs,process::Command,time::Instant};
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
type Word=(Vec<(usize,bool)>,i64);
fn expand(z:&mut Vec<Word>,leg:&[usize],downs:usize,val:i64){
 for up in 0..(1u16<<leg.len()){
  if up.count_ones() as usize!=leg.len()-downs{continue;}let mut c=val;
  let w=leg.iter().enumerate().map(|(j,&i)|if up>>j&1!=0{c*=h(i);(15-i,false)}else{(i,true)}).collect();
  z.push((w,c));
 }
}
fn words(bank:&[(u16,i64)],downs:usize)->Vec<Word>{
 let mut z=vec![];
 for &(mask,val) in bank{
 let l:Vec<_>=(0..16).filter(|i|mask>>i&1!=0).collect();assert_eq!(l.len(),4);
 expand(&mut z,&l,downs,val);
 if (1..=3).contains(&downs) {for i in 0..4{for j in i+1..4{
 if l[i]+l[j]==15{let g:Vec<_>=l.iter().enumerate().filter(|(r,_)|*r!=i&&*r!=j).map(|(_,x)|*x).collect();
  expand(&mut z,&g,downs-1,-val*s((j-i-1)as u32)*h(l[i]));
 }}}}
 if downs==2{
 let g=|i:usize,j:usize|if l[i]+l[j]==15{h(l[i])}else{0};
 expand(&mut z,&[],0,val*(g(0,1)*g(2,3)-g(0,2)*g(1,3)+g(0,3)*g(1,2)));
 }
 }
 let mut out=B::<Vec<(usize,bool)>,i64>::new();
 for (w,c) in z{*out.entry(w).or_default()+=c;}
 out.into_iter().filter(|(_,c)|*c!=0).collect()
}
fn left(k:K,w:&Word,reverse:bool)->Option<(K,i64)>{
 let (u,mut m)=k;let mut z=w.1;
 for j in 0..w.0.len(){let (i,d)=w.0[if reverse{j}else{w.0.len()-1-j}];let (n,c)=theta(m,i,d^reverse)?;m=n;z*=c;}
 Some(((u,m),z))
}
fn permutations(a:&[usize],prefix:&mut Vec<usize>,sg:i64,out:&mut Vec<(Vec<usize>,i64)>){
 if a.is_empty(){out.push((prefix.clone(),sg));}
 for j in 0..a.len(){let mut q=a.to_vec();prefix.push(q.remove(j));permutations(&q,prefix,sg*s(j as u32),out);prefix.pop();}
}
fn literal_wick(){
 let mut checks=0;
 for mask in [0x000fu16,0xa081,0xc003,0x8181,0x01c1]{
 let l:Vec<_>=(0..16).filter(|i|mask>>i&1!=0).collect();assert_eq!(l.len(),4);
 let mut p=vec![];permutations(&l,&mut vec![],1,&mut p);assert_eq!(p.len(),24);
 for dn in 0..=4{
 let w=words(&[(mask,1)],dn);let mut x=vec![];for (l,sg) in &p{expand(&mut x,l,dn,*sg);}
 for m in [0,1,3,0x5555,0xaaaa,0xffff,0x8101,0x4182,0x0081,0xc000]{
 let ev=|e:&[Word]|{let mut z=B::new();for w in e{if let Some((o,v))=left((0,m),w,false){*z.entry(o).or_insert(0)+=v;}}z.retain(|_,v|*v!=0);z};
 let q=ev(&w);let mut z=ev(&x);for v in z.values_mut(){assert_eq!(*v%24,0);*v/=24;}assert_eq!(z,q);checks+=1;
 }}
 }
 eprintln!("independent forward literal Alt4 /24 controls {checks}");
}
fn left_pre(w:&[Word],d:&V)->T{let mut z=T::new();for &k in d.keys(){for e in w{if let Some((a,_))=left(k,e,true){z.insert(a);}}}z}
fn left_dot(w:&[Word],d:&V,x:&V)->i64{
 let mut z=0;for (&k,&v) in x{if v==0{continue}for e in w{if let Some((a,c))=left(k,e,false){if let Some(b)=d.get(&a){z=f(z+f(v*c)*b);}}}}z
}
fn bin(n:i64,k:usize)->i64{let v=(0..k).map(|i|n-i as i64).product::<i64>();v/[1,1,2][k]}
fn lc(x:usize,y:usize,i:usize,j:usize,r:i64,c:i64,d:i64,k:i64)->i64{
 let mut z=0;
 for n in 0..=(x-i).min(y-j){
 z=f(z+bin(4-r-j as i64,n)*pow(k,n)*f(bin(r-i as i64-n as i64,x-i-n)*pow(c,x-i-n))*f(bin(4-r-j as i64-n as i64,y-j-n)*pow(d,y-j-n)));
 }
 f(z*s((y+j) as u32)*inv([1,1,2][i]*[1,1,2][j]))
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
 literal_wick(); let txt=String::from_utf8(pin(&ar[2],"5554806f8dd5e3c2599bf8dc94ca9fede1de458a4660280fbbb661373203df61")).unwrap();let mut banks=B::<(usize,usize,i64),Vec<(u16,i64)>>::new();
 for l in txt.lines().skip(1){let q:Vec<i64>=l.split('\t').map(|x|x.parse().unwrap()).collect();
 banks.entry((q[0] as usize,q[1] as usize,q[2])).or_default().push((q[4] as u16,q[5]));}
 let det:Value=serde_json::from_slice(&pin(&ar[3],"526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b")).unwrap();
 let mut dd:Vec<V>=vec![V::new();5];
 for x in det["literal_read"].as_array().unwrap(){let r=x[0].as_u64().unwrap()as usize;let k=(x[1].as_u64().unwrap()as u8,x[2].as_u64().unwrap()as u16);
 let v=f(num(x[3].as_str().unwrap())*inv(num(x[4].as_str().unwrap())));assert!(dd[r].insert(k,v).is_none());}
 pin(&ar[4],"8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796");
 let src=Command::new("gzip").args(["-dc",&ar[4]]).output().unwrap();assert!(src.status.success());let j:Value=serde_json::from_slice(&src.stdout).unwrap();
 let mut data:Vec<Vec<V>>=vec![vec![V::new();5];4];
 for x in j["entries"].as_array().unwrap(){
 let k=x[0].as_u64().unwrap()as usize;if k>3{continue}let r=x[1].as_u64().unwrap()as usize;
 let u=x[2].as_u64().unwrap()as u8;let m:u16=x[3].as_array().unwrap().iter().map(|j|1u16<<j.as_u64().unwrap()).sum();
 assert_eq!(r+16-m.count_ones()as usize,5+2*k);
 assert!(data[k][r].insert((u,m),f(num(&x[4].to_string())*inv(num(&x[5].to_string())))).is_none());
 }
 let mut bins=String::new();for &(i,j,t) in banks.keys(){if ar.len()>6 && (i,j,t)!=(0,0,0){continue;}
 let start=Instant::now();let (x,u,v,c,d)=axes[i];let(y,uu,vv,cc,dd0)=axes[j];
 let a0=a(&x,&y,t);let q=mul(&a0,&a0)[0][0];let c=c+t*cc;let d=d+t*dd0;
 let ac=[Compact::new(a(&u,&uu,t)),Compact::new(a(&v,&vv,t))];
 let mut rhs:[Vec<Rail>;2]=[vec![],vec![]];
 for i0 in 0..16{for p in 0..16{
 let b=a0[i0][15-p]*h(p);if b!=0{
 rhs[0].push(Rail(i0,p,-b,true));rhs[1].push(Rail(i0,p,b*h(i0),false));
 }}}
 let mut sums=[0i64;4];let mut splits=0;
 for ld in 0..=4{
 let w=words(&banks[&(i,j,t)],ld);
 let lsets:Vec<T>=dd.iter().map(|d|left_pre(&w,d)).collect();
 for k in 0..=3{let nd=3+k;let nu=3-k;if ld>nd||4-ld>nu{continue}
 let xd=nd-ld;let yu=nu-(4-ld);assert_eq!(xd+yu,2);
 for rd in 0..=xd{for ru in 0..=yu{
 let ax=xd-rd;let ay=yu-ru;let mut val=0;
 let mut ords=vec![vec![0;rd]];if ru>0{ords[0].extend(vec![1;ru]);}
 if rd==1&&ru==1{ords.push(vec![1,0]);}
 for r0 in 0..=4{let rr=r0 as i64+ax as i64-ay as i64;if !(0..=4).contains(&rr)||dd[r0].is_empty(){continue;}
 for ord in &ords{
 let mut ts=vec![lsets[r0].clone()];
 for &op in ord.iter().rev(){ts.push(right_pre(&rhs[op],ts.last().unwrap()));}
 let mut v=lambda(&data[k][rr as usize],ts.last().unwrap(),&ac,ax,ay,rr as u8,c,d,q-c*d);
 for (a,&op) in ord.iter().enumerate(){v=right_fw(&rhs[op],&v,&ts[ord.len()-1-a]);}
 val=f(val+left_dot(&w,&dd[r0],&v));
 }}
 let scales=f(-2*inv(1024*16*(1<<(rd+ru))*if rd+ru==2{2}else{1})); bins+=&format!("{i}\t{j}\t{t}\t{k}\t{ld}\t{rd}\t{ru}\t{}\n",f(val*scales));
 sums[k]=f(sums[k]+val*scales);splits+=1;
 }}
 }}
 assert_eq!(splits,30);
 println!("{i}\t{j}\t{t}\t{q}\t{}\t{}\t{}\t{}\t{}\t{:.3}",sums[0],sums[1],sums[2],sums[3],f(sums.iter().sum()),start.elapsed().as_secs_f64());
 }
 fs::write(&ar[5],bins).unwrap();
}
