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
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let j=load(&a[1],"b7459adf03a583bdee8c751a7197fc372e68654f0aff0df0d34b8ec68a8b6d85");let k=load(&a[2],"5554806f8dd5e3c2599bf8dc94ca9fede1de458a4660280fbbb661373203df61");
 let mut o=vec![0i64;N*N];
 for l in String::from_utf8(load(&a[3],"e1274114ef358137d688ba64c51d4c5ebd23eb0e84cd844ac7c8ea8f91b03a01")).unwrap().lines().skip(1){
  let t=l.split('\t').collect::<Vec<_>>();
  let (w,z)=ws(t[0].parse().unwrap());
  let n=t[1].parse::<i64>().unwrap();let d=t[2].parse::<i64>().unwrap();assert_eq!(4%d,0);
  for u in 0..N{if let Some((v,c))=word(&w,u,z){o[v*N+u]+=n*(4/d)*c;}}
 }
 assert_eq!(rr(bigtrace(&o,&o),256*16),(231,2));
 let j=parse(&j,true);let k=parse(&k,false);
 assert_eq!(k[6*N+9],-2048);
 let dd=2097152i128;let nt=bigtrace(&j,&j);
 assert_eq!(nt,614741349136072704);
 assert_eq!(bigtrace(&j,&o),0);assert_eq!(bigtrace(&j,&k),0);
 assert_eq!(j.iter().step_by(257).sum::<i64>(),0);
 let mut rejected=0;
 for sh in 0..2 {for x in 0..N{for y in 0..N{
  let a=pair(255^y,y,sh);let b=pair(x,255^x,sh);
  let l=(a.0*j[(255^y)*N+x],a.1*j[(255^y)*N+x]);
  let r=(b.0*j[(255^x)*N+y],b.1*j[(255^x)*N+y]);
  assert_eq!(l,r); if l!=(0,0){assert_ne!(l,(-r.0,-r.1));rejected+=1;}
 }}}
 let mut cs=vec![0;N*N];let mut bad=vec![0;N*N];
 let mut fd=String::from("out\tin\tnum\tden\n");
 let mut cd=String::from("label\tout\tin\tnum\tden\n");
 let mut pure=[None,None,None];
 for y in 0..N{for x in 0..N{
  let w=j[x*N+y];if w!=0{let(n,d)=rr(i128::from(w)*dd,nt);fd+=&format!("{y}\t{x}\t{n}\t{d}\n");}
 }}
 for i in 0..16{
  let c=comm(15-i,&j);let csx=comm(i,&c);
  let (u,v,w)=(comm(i,&o),comm(i,&k),comm(i,&j));
  for z in 0..N*N{
   cs[z]+=h(i)*csx[z];bad[z]+=csx[z];
   let r=[u[z],v[z],w[z]];
   for m in 0..3{if r[m]!=0&&(0..3).all(|p|p==m||r[p]==0)&&pure[m].is_none(){pure[m]=Some((i,z/N,z%N,r));}}
  }
  for y in 0..N{for x in 0..N{
   let a=c[x*N+y];if a!=0{let(n,d)=rr(-i128::from(h(i)*a)*dd,32*nt);cd+=&format!("{i}\t{y}\t{x}\t{n}\t{d}\n");}
  }}
 }
 assert_eq!(cs,j.iter().map(|x|32*x).collect::<M>());assert_ne!(bad,cs);
 let c:i128=(0..16).map(|i|i128::from(h(i))*bigtrace(&comm(i,&j),&comm(15-i,&j))).sum();
 assert_eq!(c,-32*nt);
 fs::write("h2-full-dual.tsv",&fd).unwrap();fs::write("h2-charge-dual.tsv",&cd).unwrap();
 let q=rr(nt,256*dd*dd);println!("PASS Jhat norm {}/{} real exact; Ω,K,I orthogonal; sharp+ both shifts; ΔJ=32J; full {} cells, charge {} cells",q.0,q.1,fd.lines().count()-1,cd.lines().count()-1);
 let x=(0..N*N).find(|&p|p/N!=p%N&&j[p]!=0&&k[p]==0&&o[p]==0);
 assert!(x.is_none());
 println!("No single pure J off-diagonal even cell; unsigned metric rejected; wrong sharp sign rejected at {rejected} nonzero cells");
 for (m,v) in pure.iter().enumerate(){if let Some((i,y,x,r))=v{println!("channel {m} single charge entry: S{i} [{y},{x}] (Ω,K,J)={:?}",[rr(r[0].into(),4),rr(r[1].into(),1024),rr(r[2].into(),dd)]);}}
}
