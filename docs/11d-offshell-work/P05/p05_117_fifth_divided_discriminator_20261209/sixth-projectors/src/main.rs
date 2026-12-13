use std::fs;
use sha2::{Digest,Sha256};
const N:usize=256;
type M=Vec<i64>;
fn h(i:usize)->i64{sg((i.min(15-i)&5).count_ones())}
fn sg(n:u32)->i64{if n%2==0{1}else{-1}}
fn g(i:usize,x:usize)->Option<(usize,i64)>{
 let b=1<<i.min(15-i);if (x&b!=0)==(i<8){return None;}
 Some((x^b,sg((x&(b-1)).count_ones())*if i<8{1}else{2*h(i)}))
}
fn ws(mask:u16)->(Vec<usize>,i64){
 let mut m=vec![];
 for j in 0..8{for i in [j,15-j]{if mask>>i&1!=0{m.push(i)}}}
 let inv=(0..m.len()).map(|i|(i+1..m.len()).filter(|&j|m[j]<m[i]).count()).sum::<usize>();
 (m,sg(inv as u32))
}
fn word(m:&[usize],mut x:usize,mut z:i64)->Option<(usize,i64)>{
 let mut i=m.len();while i>0{
  let j=m[i-1];
  if i>1 && m[i-2]==15-j{
   z*=h(j)*if x&(1<<j.min(15-j))!=0{1}else{-1};i-=2;continue;
  }
  let (u,v)=g(j,x)?;x=u;z*=v;i-=1;
 }Some((x,z))
}
fn load(p:&str,sha:&str)->Vec<u8>{let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),sha);b}
fn comm(p:usize,m:&[i64])->M{
 let mut z=vec![0;N*N];
 for x in 0..N{
  if let Some((u,c))=g(p,x){for v in 0..N{z[v*N+x]-=c*m[v*N+u];}}
  if let Some((u,c))=g(p,x){for v in 0..N{z[u*N+v]+=c*m[x*N+v];}}
 }z
}
fn ph(c:i64,n:i64)->(i64,i64){match n.rem_euclid(4){0=>(c,0),1=>(0,c),2=>(-c,0),_=>(0,-c)}}
fn pair(x:usize,y:usize,sh:i64)->(i64,i64){
 if x^y!=255{return (0,0)}
 let n=(0..8).filter(|&i|x>>i&1!=0).map(|i|(y&((1<<i)-1)).count_ones()).sum::<u32>();
 ph(sg(n),(3+2*sh)*x.count_ones()as i64)
}
fn rr(mut a:i128,mut b:i128)->(i128,i128){
 let(mut x,mut y)=(a.abs(),b.abs());while y!=0{(x,y)=(y,x%y)}
 a/=x;b/=x;if b<0{(-a,-b)}else{(a,b)}
}
fn bigtrace(a:&M,b:&M)->i128{(0..N).flat_map(|i|(0..N).map(move|k|(i,k))).map(|(i,k)|i128::from(a[i*N+k])*i128::from(b[k*N+i])).sum()}
fn parse(b:&[u8],h2:bool)->M{
 let mut out=vec![0i64;N*N];
 for l in std::str::from_utf8(b).unwrap().lines().skip(usize::from(!h2)){
  let t:Vec<i64>=l.split('\t').map(|x|x.parse().unwrap()).collect();assert_eq!(t.len(),6);
  if t[0]!=0||t[1]!=0{continue}
  let (w,z)=ws(t[4]as u16);assert_eq!(w.len(),if h2{8}else{4});
  for u in 0..N{if let Some((v,c))=word(&w,u,z){out[v*N+u]+=t[5]*c;}}
 }
 out
}
use num_rational::BigRational as R;
use num_bigint::BigInt as Z;
use std::collections::BTreeMap as B;
fn r(n:i128,d:i128)->R{R::new(Z::from(n),Z::from(d))}
fn z0(x:&R)->bool{*x.numer()==Z::from(0)}
fn trace(a:&[R],b:&[R])->R{(0..N).flat_map(|i|(0..N).map(move|j|(i,j))).filter(|&(i,j)|!z0(&a[i*N+j])&&!z0(&b[j*N+i])).map(|(i,j)|&a[i*N+j]*&b[j*N+i]).sum::<R>()/r(256,1)}
fn reconstruct(a:&B<u16,R>)->Vec<R>{
 let mut z=vec![r(0,1);N*N];for (&i,v) in a{let(w,s)=ws(i);for c in 0..N{if let Some((d,t))=word(&w,c,s){z[d*N+c]+=v*r(t as i128,1);}}}z
}
fn table(a:&[u8],grade:usize,den:i128,head:bool)->B<u16,R>{
 let mut t=B::new();
 for l in std::str::from_utf8(a).unwrap().lines().skip(usize::from(head)){
  let u:Vec<i64>=l.split('\t').map(|z|z.parse().unwrap()).collect();assert_eq!(u.len(),6);if u[0]!=0||u[1]!=0{continue;}
  let w=u[4]as u16;assert_eq!(w.count_ones()as usize,grade);assert!(t.insert(w,r(u[5]as i128,den)).is_none());
 }
 t
}
fn wd(a:u16,b:u16)->i64{assert_eq!(a&b,0);sg((0..16).filter(|&i|a>>i&1!=0).map(|i|(b&((1<<i)-1)).count_ones()).sum())}
fn gauge(p:usize,a:&[R])->Vec<R>{
 let mut z=vec![r(0,1);N*N];for x in 0..N{if let Some((u,c))=g(p,x){for v in 0..N{
  if !z0(&a[v*N+u]){z[v*N+x]-=r(c as i128,1)*&a[v*N+u];}
  if !z0(&a[x*N+v]){z[u*N+v]+=r(c as i128,1)*&a[x*N+v];}
 }}}z
}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let j=table(&load(&a[1],"b7459adf03a583bdee8c751a7197fc372e68654f0aff0df0d34b8ec68a8b6d85"),8,2097152,false);
 let k=table(&load(&a[2],"5554806f8dd5e3c2599bf8dc94ca9fede1de458a4660280fbbb661373203df61"),4,1024,true);
 let mut o=B::new();
 for l in String::from_utf8(load(&a[3],"e1274114ef358137d688ba64c51d4c5ebd23eb0e84cd844ac7c8ea8f91b03a01")).unwrap().lines().skip(1){
  let t=l.split('\t').collect::<Vec<_>>();o.insert(t[0].parse::<u16>().unwrap(),R::new(t[1].parse().unwrap(),t[2].parse().unwrap()));
 }
 let mut w=B::<u16,R>::new();
 for(&x,y)in &k{for(&a,b)in &k{if x&a==0{
  *w.entry(x|a).or_insert(r(0,1))+=y*b*r(wd(x,a)as i128,1);
 }}}
 w.retain(|_,v|!z0(v));
 let (kk,oo,jj,ww)=(reconstruct(&k),reconstruct(&o),reconstruct(&j),reconstruct(&w));
 let mut sided=vec![r(0,1);N*N];
 for i in 0..16 {
  let c=gauge(15-i,&oo);
  for x in 0..N {if let Some((v,t))=g(i,x) {
   for y in 0..N {if !z0(&c[y*N+v]){sided[y*N+x]+=&c[y*N+v]*r((h(i)*t)as i128,1);}}
  }}
 }
 assert_eq!(sided,oo.iter().map(|x|x*r(-16,1)).collect::<Vec<_>>());
 assert_eq!(trace(&sided,&oo),r(-1848,1));
 println!("PASS actual marked all-label sum [S^i,Omega] S_i = -16 Omega; trace against Omega -1848");
 let norm_o=trace(&oo,&oo);let norm_j=trace(&jj,&jj);
 assert_eq!(norm_o,r(231,2));assert_eq!(norm_j,r(546,1));assert!(z0(&trace(&oo,&jj)));
 let alpha=trace(&ww,&oo)/&norm_o;let beta=trace(&ww,&jj)/&norm_j;
 let mut u=w.clone();
 for (&a,b) in &o{*u.entry(a).or_insert(r(0,1))-=b*&alpha;}
 for (&a,b) in &j{*u.entry(a).or_insert(r(0,1))-=b*&beta;}
 u.retain(|_,v|!z0(v));
 let uu=reconstruct(&u);
 assert!(z0(&trace(&uu,&oo)));assert!(z0(&trace(&uu,&jj)));assert!(z0(&trace(&uu,&kk)));
 let norm=trace(&uu,&uu);assert!(!z0(&norm));
 for sh in 0..2{for x in 0..N{for y in 0..N{
  let a=pair(255^y,y,sh);let b=pair(x,255^x,sh);
  assert_eq!(r(a.0 as i128,1)*&uu[(255^y)*N+x],r(b.0 as i128,1)*&uu[(255^x)*N+y]);
  assert_eq!(r(a.1 as i128,1)*&uu[(255^y)*N+x],r(b.1 as i128,1)*&uu[(255^x)*N+y]);
 }}}
 // Independent ordinary matrix multiplication for K².
 let mut kk2=vec![r(0,1);N*N];
 for i in 0..N{for j in 0..N{if z0(&kk[i*N+j]){continue}
  for l in 0..N{if !z0(&kk[j*N+l]){kk2[i*N+l]+=&kk[i*N+j]*&kk[j*N+l];}}
 }}
 assert_eq!(trace(&uu,&kk2),norm);assert_eq!(trace(&oo,&kk2)/&norm_o,alpha);assert_eq!(trace(&jj,&kk2)/&norm_j,beta);
 // Direct matrix projection onto pure grade8 independently checks the wedge square.
 for m in 0..=u16::MAX{if m.count_ones()==8{
   let (ls,z)=ws(m.reverse_bits());let mut a=r(0,1);
   for x in 0..N{if let Some((y,b))=word(&ls,x,z){a+=&kk2[x*N+y]*r(b as i128,1);}}
   a*=r((0..16).filter(|&i|m>>i&1!=0).map(h).product::<i64>()as i128,256);
   assert_eq!(w.get(&m).cloned().unwrap_or(r(0,1)),a);
 }}
 let mut f=String::from("out\tin\tnum\tden\n");
 let mut c=String::from("local_label\tout\tin\tnum\tden\n");
 let mut p=String::from("mask\tnum\tden\n");
 for (w,a) in &u{p+=&format!("{w}\t{}\t{}\n",a.numer(),a.denom());}
 for x in 0..N{for y in 0..N{
  if !z0(&uu[y*N+x]){let v=&uu[y*N+x]/(&norm*r(256,1));f+=&format!("{x}\t{y}\t{}\t{}\n",v.numer(),v.denom());}
 }}
 let mut double=vec![r(0,1);N*N];let mut found=None;let mut two=None;let mut groups=B::<(usize,R,R,R),(usize,usize,R,R)>::new();
 for i in 0..16{
  let g=gauge(15-i,&uu);let gh=gauge(i,&g);
  let (a,b,d,e)=(gauge(i,&oo),gauge(i,&kk),gauge(i,&jj),gauge(i,&uu));
  for x in 0..N{for y in 0..N{
   let ix=x*N+y;double[ix]+=&gh[ix]*r(h(i)as i128,1);
   if !z0(&g[y*N+x]){let u=-&g[y*N+x]*r(h(i)as i128,1)/(&norm*r(32*256,1));c+=&format!("{i}\t{x}\t{y}\t{}\t{}\n",u.numer(),u.denom());}
   if found.is_none()&&z0(&a[ix])&&z0(&b[ix])&&z0(&d[ix])&&!z0(&e[ix]){found=Some((i,x,y,e[ix].clone()));}
   if let Some(base)= [&a[ix],&b[ix],&d[ix]].into_iter().find(|v|!z0(v)){
    let key=(i,&a[ix]/base,&b[ix]/base,&d[ix]/base);
    let u_ratio=&e[ix]/base;
    if let Some((xx,yy,bb,ur))=groups.get(&key){
     if two.is_none()&&*ur!=u_ratio{two=Some((i,*xx,*yy,x,y,(*bb).clone(),base.clone(),ur-u_ratio));}
    }else{groups.insert(key,(x,y,base.clone(),u_ratio));}
   }
  }}
 }
 assert_eq!(double,uu.iter().map(|x|x*r(32,1)).collect::<Vec<_>>());
 fs::write("u-clifford.tsv",p).unwrap();fs::write("u-full-dual.tsv",f).unwrap();fs::write("u-charge-dual.tsv",c).unwrap();
 println!("alpha={alpha}; beta={beta}; tr_norm(U K^2)=norm U={norm}; {} pure grade8 words",u.len());
 if let Some((i,x,y,z))=found{println!("pure charge entry raw {} [out {x},in {y}] U response {z}",i+16);}
 else{println!("No individual pure U charge cell against Ω,K,J; exact sparse dual provided");}
 let z=[gauge(0,&oo),gauge(0,&kk),gauge(0,&jj),gauge(0,&uu)];
 let mut basis=B::<usize,([R;4],[R;4],usize)>::new();let mut count=0;
 for i in 0..N*N{
  let mut row:[R;4]=std::array::from_fn(|q|z[q][i].clone());
  let mut src:[R;4]=std::array::from_fn(|j|r(i128::from(j==count),1));
  for (&p,(v,c,_)) in &basis{let w=row[p].clone();for j in 0..4{row[j]-=&v[j]*&w;src[j]-=&c[j]*&w;}}
  if let Some(p)=row.iter().position(|a|!z0(a)){
   let d=row[p].clone();for a in row.iter_mut().chain(src.iter_mut()){*a/=&d;}
   basis.insert(p,(row,src,i));count+=1;if count==4{break;}
  }
 }
 assert_eq!(count,4);
 let mut tgt=[r(0,1),r(0,1),r(0,1),r(1,1)];
 let mut co:[R;4]=std::array::from_fn(|_|r(0,1));
 for(&p,(row,v,_))in &basis{let t=tgt[p].clone();for j in 0..4{tgt[j]-=&row[j]*&t;co[j]+=&v[j]*&t;}}
 assert!(tgt.iter().all(z0));
 let mut rows:Vec<_>=basis.values().map(|(_,_,i)|*i).collect();rows.sort_unstable();
 let mut ck:[R;4]=std::array::from_fn(|_|r(0,1));
 for (i,n) in rows.into_iter().enumerate(){for j in 0..4{ck[j]+=&co[i]*&z[j][n];}
  if !z0(&co[i]){println!("S0 U coefficient contrast: weight {}, [out {},in {}]",co[i],n/N,n%N);}}
 assert_eq!(ck,[r(0,1),r(0,1),r(0,1),r(1,1)]);
 if let Some((i,x,y,v,w,c,d,r))=two{println!("two-cell contrast same raw label {}: C[{x},{y}]/({c}) - C[{v},{w}]/({d}) responds U {r}; Ω,K,J eliminated",i+16);}
}
