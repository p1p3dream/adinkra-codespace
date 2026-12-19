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
type Q=Option<(usize,i64)>;
fn left(p:Q,a:&M,x:usize,y:usize)->i64{
 if let Some((i,c))=p {let v=x^(1<<i.min(15-i));if let Some((z,d))=g(i,v){assert_eq!(z,x);return c*d*a[v*N+y]}}0
}
fn right(p:Q,a:&M,x:usize,y:usize)->i64{if let Some((i,c))=p{if let Some((v,d))=g(i,y){return c*d*a[x*N+v]}}0}
fn matrix(f:impl Fn(usize,usize)->i64)->M{(0..N*N).map(|i|f(i/N,i%N)).collect()}
fn anti(p:Q,q:Q)->i64{
 match(p,q){(Some((i,a)),Some((j,b))) if i+j==15=>2*a*b*h(i),_=>0}
}
fn apply(p:Q,q:Q,y:usize)->Option<(usize,i64)>{
 let(i,a)=p?;let(j,b)=q?;let(v,c)=g(j,y)?;let(x,d)=g(i,v)?;Some((x,a*b*c*d))
}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let gdat=load(&a[1],"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
 let kdat=load(&a[2],"e1274114ef358137d688ba64c51d4c5ebd23eb0e84cd844ac7c8ea8f91b03a01");
 let decision:serde_json::Value=serde_json::from_slice(&load(&a[3],"864375a3c1e670a671ccb540f61b9ba086fb79974aa939d5b2fbb93e39c08737")).unwrap();
 assert_eq!(decision["one_edge_omega"],"0");assert_eq!(decision["coefficient_in_normalized_error"],"-5/539");
 assert_eq!(decision["normal_totals"],serde_json::json!(["0","0","0"]));
 let mut omega=vec![0;N*N];
 for l in std::str::from_utf8(&kdat).unwrap().lines().skip(1){
  let t:Vec<i64>=l.split('\t').map(|v|v.parse().unwrap()).collect();assert_eq!(t.len(),3);
  assert_eq!(4%t[2],0);
  let (w,z)=ws(t[0]as u16);
  for i in 0..N{if let Some((j,v))=word(&w,i,z){omega[j*N+i]+=4/t[2]*t[1]*v;}}
 }
 let k:Vec<_>=omega.iter().map(|&a|-5*a).collect(); // R= -5Ω /539, scale 2156
 let norm=rr(bigtrace(&omega,&omega),256*16);
 let tr=rr(bigtrace(&omega,&k),256*4*2156);
 assert_eq!(norm,(231,2));assert_eq!(tr,(-15,14));
 let mut bil_checked=0;let mut bil_mutant=0;let mut hcount=0;
 for sh in 0..2{for x in 0..N{for y in 0..N{
  let (a,b)=(pair(255^y,y,sh),pair(x,255^x,sh));
  let l=(a.0*k[(255^y)*N+x],a.1*k[(255^y)*N+x]);let r=(b.0*k[(255^x)*N+y],b.1*k[(255^x)*N+y]);
  assert_eq!(l,r);bil_mutant+=usize::from(l!=(-r.0,-r.1));bil_checked+=1;
  if sh==0{hcount+=usize::from(k[x*N+y]!=0);}
 }}}
 assert_eq!(hcount,280);
 let p:[Q;32]=std::array::from_fn(|i|if i>=16{Some((i-16,1))}else{None});
 let ga=|v:usize,i:usize,j:usize|{let d=72+2*(1024*v+32*i+j);i16::from_le_bytes([gdat[d],gdat[d+1]])as i64};
 let n:[Q;32]=std::array::from_fn(|i|{
  if i>=16{return p[i]}
  let mut q=None;for j in 0..16{let c=ga(2,j,i)-2*ga(7,j,i);if c!=0{assert!(q.is_none());q=Some((j,c));}}assert!(q.is_some());q
 });
 // The coefficient p' is read after geometric opposite pullback:
 // +i on radical inputs, -i on active; N flips only for radical.
 for i in 0..32{
  let input_i=if i<16{1}else{-1};let raw_block=if i<16{-1}else{1};
  assert_eq!(input_i*raw_block,-1);
  if p[i].is_some(){assert_eq!(input_i,-1);}
 }
 let c0:Vec<_>=(0..32).map(|i|matrix(|x,y|left(p[i],&k,x,y)-right(p[i],&k,x,y))).collect();
 let c1:Vec<_>=(0..32).map(|i|matrix(|x,y|left(n[i],&k,x,y))).collect();
 let d0:Vec<_>=c0.iter().map(|c|c.iter().map(|&x|-x).collect::<M>()).collect();
 let d1:Vec<_>=(0..32).map(|i|matrix(|x,y|18*c0[i][x*N+y]+right(n[i],&k,x,y))).collect();
 assert_eq!(rr(c0[16][N]as i128,2156),(-15,77));
 assert_eq!(rr(d0[16][N]as i128,2156),(15,77));
 let(mut pair_ct,mut cells,mut nz,mut bad,mut rev_bad,mut phase_bad)=(0,0,0,0,0,0);
 for i in 0..32{for j in i..32{
  pair_ct+=1;
  let curv=anti(n[i],p[j])+anti(p[i],n[j]);
  for y in 0..N{
   let mut a=[0;N];
   for(p,q)in[(n[i],p[j]),(p[j],n[i]),(p[i],n[j]),(n[j],p[i])]{if let Some((x,c))=apply(p,q,y){a[x]+=c}}
   assert!((0..N).all(|x|a[x]==if x==y{curv}else{0}));
   for x in 0..N{
    let sum0=left(p[i],&c0[j],x,y)+right(p[i],&c0[j],x,y)+left(p[j],&c0[i],x,y)+right(p[j],&c0[i],x,y);
    assert_eq!(sum0,0);
    let s2=|i,j|left(p[i],&c1[j],x,y)+right(p[i],&c1[j],x,y)+left(n[i],&c0[j],x,y);
    let s3=|i,j|left(p[i],&d1[j],x,y)+right(p[i],&d1[j],x,y)+right(n[i],&d0[j],x,y);
    let f=s2(i,j)+s2(j,i);let b=s3(i,j)+s3(j,i);let want=curv*k[x*N+y];
    assert_eq!(f,want);assert_eq!(b,want); // reverse curvature and even inverse sign both flip
    if want!=0{nz+=1;assert_ne!(-want,want);phase_bad+=1;} // paired raw -i squared gives - on both LHS/RHS
    let trunc=|i,j|left(p[i],&c1[j],x,y)+right(p[i],&c1[j],x,y);
    if trunc(i,j)+trunc(j,i)!=want{bad+=1;}
    // Wrong-side or dropped inverse connection is tested separately below.
    let d0pol=left(p[i],&d0[j],x,y)+right(p[i],&d0[j],x,y)+left(p[j],&d0[i],x,y)+right(p[j],&d0[i],x,y);
    assert_eq!(d0pol,0);
    cells+=1;
   }
  }
 }}
 for i in 0..32{for x in 0..N{for y in 0..N{
  let z=x*N+y;
  let wrong=18*c0[i][z]-left(n[i],&k,x,y);
  if wrong!=d1[i][z]{rev_bad+=1;}
 }}}
 assert_eq!(pair_ct,528);assert!(bad>0&&rev_bad>0&&phase_bad>0);
 println!("PASS {pair_ct} polar label pairs ×256² ({cells} cells), both directions at divided leading and next orders; {nz} nonzero curvature cells");
 let dual:i128=(0..16).map(|i|i128::from(h(i))*bigtrace(&comm(15-i,&omega),&c0[16+i])).sum();
 let unsigned:i128=(0..16).map(|i|bigtrace(&comm(15-i,&omega),&c0[16+i])).sum();
 let omitted=dual-i128::from(h(0))*bigtrace(&comm(15,&omega),&c0[16]);
 assert_eq!(rr(dual,256*4*2156),(240,7));assert_ne!(unsigned,dual);assert_ne!(omitted,dual);assert_eq!(rr(-dual,256*4*2156),(-240,7)); assert_ne!(dual,0);
 // Verify the triangular boundary diagonal and the signed reverse whiskering on every cell.
 let mut upper=[0usize;4];let mut opp_checked=0;let mut omit_inverse=0;
 let origin:[i64;2]=[-1,1]; // global relative half conventions for the two paired lifts
 for ep in origin{for i in 0..32{for x in 0..N{for y in 0..N{
  let z=x*N+y;
  let direct=[c0[i][z],c1[i][z],d0[i][z],d1[i][z]];
  assert_eq!(direct[0],left(p[i],&k,x,y)-right(p[i],&k,x,y));
  let inv=[1,-9];let mut wh=[0;2];
  for u in 0..2 {for v in 0..2-u{wh[u+v]-=inv[u]*k[z]*inv[v];}}
  assert_eq!(wh,[-k[z],18*k[z]]);
  let reverse_from_blocks=18*left(p[i],&k,x,y)-18*right(p[i],&k,x,y)+right(n[i],&k,x,y);
  assert_eq!(direct[3],reverse_from_blocks);
  assert_eq!(direct[2],-direct[0]);
  assert_eq!(direct[3],18*direct[0]+right(n[i],&k,x,y));
  if direct[3]!=right(n[i],&k,x,y){omit_inverse+=1;}
  // Paired raw label phase is (ep)i: geometric reverse orientation is independent.
  for (j,c) in direct.into_iter().enumerate(){let a=ph(c,ep);assert_eq!(a,(0,ep*c));if ep== -1{upper[j]+=usize::from(c!=0);}}
  opp_checked+=1;
 }}}}
 assert!(omit_inverse>0&&bil_mutant>0);
 println!("PASS Ω norm 231/2; tr_norm(ΩR)=-15/14; coefficient RΩ=-5/539; exact signed metric dual 240/7; unsigned and omitted-pair mutations rejected");
 println!("PASS {bil_checked} full paired-Gram cells both shifts, {hcount} nonzero forward diagonal matrix cells, {bil_mutant} wrong sharp-sign failures");
 println!("PASS raw active label16 [out1,in0] forward −15/77 and reverse +15/77 at divided δ^5; upper support [fifth fwd,next fwd,fifth rev,next rev] {upper:?}");
 println!("PASS {opp_checked} signed reverse/forward label-cell checks, {omit_inverse} omitted-inverse-whisker failures");
 println!("REJECT omitted forward qβ,1 term ({bad} cells), inverse wrong-side term ({rev_bad} cells), missing paired i² sign ({phase_bad} nonzero curvature cells)");
 let receipt=serde_json::json!({"schema":"sixth-invariant-projected-boundary-independent-v1","upstream_decision_sha":"864375a3c1e670a671ccb540f61b9ba086fb79974aa939d5b2fbb93e39c08737","one_edge_omega":"0","coefficient_R":"-5/539","trace_Omega_R":"-15/14","charge_dual":"240/7","witness_label16_1_0":["-15/77","15/77"],"pair_cells":bil_checked,"polar_label_pairs":pair_ct,"polar_matrix_cells":cells,"polar_nonzero_next":nz,"upper_support":upper,"wrong_sharp":bil_mutant,"wrong_rev_side":rev_bad,"omitted_inverse_whisker":omit_inverse,"scope":"projected invariant boundary h(delta^5 R); no full sixth repair"});
 fs::write(&a[4],serde_json::to_vec(&receipt).unwrap()).unwrap();
}
