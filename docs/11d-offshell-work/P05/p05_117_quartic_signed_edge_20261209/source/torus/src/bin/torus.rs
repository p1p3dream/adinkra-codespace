use std::{collections::BTreeMap as Map,fs,process::Command};
use serde_json::Value;
use sha2::{Digest,Sha256};
use num_bigint::BigInt as I;
use num_rational::BigRational as R;
type M=[[i64;32];32];type W=[i64;4];type V=[i64;9];
const G:&str="330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b";
const D:&str="526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b";
const S:&str="8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796";
const GRID:&str="c2f24bd00b1381c6af2a76cb71ce495f530f92a31bf7360eb196260f5cb7e612";
fn pin(p:&str,h:&str)->Vec<u8>{let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),h);b}
fn m(f:impl Fn(usize,usize)->i64)->M{std::array::from_fn(|i|std::array::from_fn(|j|f(i,j)))}
fn mul(a:&M,b:&M)->M{m(|i,j|(0..32).map(|k|a[i][k]*b[k][j]).sum())}
fn w(i:usize,k:usize)->i64{1-2*((i>>(3-k))&1) as i64}
fn phase(r:i64,u:u16,rad:u16,vac:bool,rev:bool)->W{
 std::array::from_fn(|k|{
  (if vac && k==0{4}else{0})-r*w(0,k)-(4-r)*w(8,k)
  +(0..8).filter(|&i|u>>i&1!=0).map(|i|w(if rev{15-i}else{i},k)).sum::<i64>()
  +(0..16).filter(|&i|rad>>i&1!=0).map(|i|w(i,k)).sum::<i64>()
 })
}
fn good(x:W)->bool{x[0]==0&&x[1]==x[2]&&x[2]==x[3]&&x[3]%2==0}
fn ir()->R{R::from_integer(I::from(0))}
fn main(){
 let a:Vec<_>=std::env::args().collect();let dat=pin(&a[1],G);
 let det:Value=serde_json::from_slice(&pin(&a[2],D)).unwrap();pin(&a[3],S);
 let grid=pin(&a[4],GRID);
 let g:Vec<_>=(0..11).map(|u|m(|i,j|{let p=72+2*(1024*u+32*i+j);i16::from_le_bytes([dat[p],dat[p+1]])as i64})).collect();
 for k in 0..4{
  let ab=mul(&g[k+2],&g[k+7]);let ba=mul(&g[k+7],&g[k+2]);
  assert_eq!(m(|i,j|ab[i][j]-ba[i][j]),m(|i,j|if i==j{w(i,k)}else{0}));
  for i in 0..32{
   assert_eq!(w(i,k)+w((i/16)*16+15-i%16,k),0); // paired H terms have zero weight
   for j in 0..32{for (u,a) in g.iter().enumerate(){if a[i][j]!=0{
    let q=if u==k+2{2}else if u==k+7{-2}else{0};assert_eq!(w(i,k)-w(j,k),q);
   }}}
  }
  let phase0=-(0..8).map(|i|w(i,k)).sum::<i64>()/2;
  assert_eq!(phase0,if k==0{-4}else{0});
  let wt=|b:u8|phase0+(0..8).filter(|&i|b>>i&1!=0).map(|i|w(i,k)).sum::<i64>();
  assert_eq!((0..=255u8).map(wt).sum::<i64>(),0);
  for b in 0..=255u8{for i in 0..8{if b>>i&1==0{assert_eq!(wt(b|(1<<i))-wt(b),w(i,k));}}}
 }
 let(mut dw,mut dc)= (Map::new(),Map::new());
 let mut bad=[0usize;3];
 let dr=det["literal_read"].as_array().unwrap();assert_eq!(dr.len(),44);
 for j in dr{
  let r=j[0].as_i64().unwrap();let u=j[1].as_u64().unwrap()as u16;let m=j[2].as_u64().unwrap()as u16;
  assert_eq!(r+16-m.count_ones()as i64,5);
  let p=phase(r,u,m,true,true);assert!(good(p));*dw.entry(p).or_insert(0usize)+=1;
  *dc.entry((r,u.count_ones(),m.count_ones(),p)).or_insert(0usize)+=1;
  bad[0]+=usize::from(!good(phase(r,u,m,false,true)));
  bad[1]+=usize::from(!good(phase(r,u,m,true,false)));
  bad[2]+=usize::from(p!=[0;4]);
 }
 assert_eq!(dw,Map::from([([0,-6,-6,-6],24),([0,-4,-4,-4],20)]));
 assert_eq!(bad[0],44);assert!(bad[1]>0);assert_eq!(bad[2],44);
 let z=Command::new("gzip").args(["-cd",&a[3]]).output().unwrap();assert!(z.status.success());
 let z=std::str::from_utf8(&z.stdout).unwrap();
 let z=z.split_once("\"entries\":[[").unwrap().1.strip_suffix("]]}").unwrap();
 let(mut sc,mut so,mut sw)=(Map::new(),Map::new(),Map::new());
 for rr in z.split("],["){
  let(h,t)=rr.split_once(",[").unwrap();
  let mut j=h.split(',').map(|x|x.parse::<i64>().unwrap());
  let n=j.next().unwrap();let r=j.next().unwrap();let u=u16::try_from(j.next().unwrap()).unwrap();assert!(j.next().is_none());
  // Deliberately do not split, parse or use the rational coefficient fields.
  let mask=t.split_once("],").unwrap().0;
  let mut m=0u16;
  for i in mask.split(',').filter(|v|!v.is_empty()).map(|i|i.parse::<u32>().unwrap()){
   assert!(i<16&&m>>i&1==0);m|=1<<i;
  }
  assert_eq!(r+16-m.count_ones()as i64,5+2*n);
  let p=phase(r,u,m,true,true);assert!(good(p));
  *sw.entry(p).or_insert(0usize)+=1;*so.entry((n,p)).or_insert(0usize)+=1;
  *sc.entry((n,r,u.count_ones(),m.count_ones(),p)).or_insert(0usize)+=1;
 }
 assert_eq!(sw,Map::from([([0,-6,-6,-6],49985),([0,-4,-4,-4],116742),([0,-2,-2,-2],49985)]));
 let mut groups=Map::<[i64;7],Vec<(usize,V,R)>>::new();
 for (i,l) in String::from_utf8(grid).unwrap().lines().enumerate(){
  let x:Vec<i64>=l.split('\t').map(|x|x.parse().unwrap()).collect();assert_eq!(x.len(),11);
  let v:V=x[..9].try_into().unwrap();
  let a=[1,3,5,7].map(|j|v[j]+v[j+1]);let b=[1,3,5,7].map(|j|2*(v[j+1]-v[j]));
  let z:[i64;4]=std::array::from_fn(|j|a[j]*b[j]);
  assert_eq!(v[0]*v[0]+z.iter().sum::<i64>(),(0..9).map(|j|v[j]*v[j]*[1,-2,2,-2,2,-2,2,-2,2][j]).sum::<i64>());
  let u=[v[0],a[1]*a[2]*a[3],b[1]*b[2]*b[3]];let u=u.min(u.map(|x|-x));
  groups.entry([z[0],z[1],z[2],z[3],u[0],u[1],u[2]]).or_default().push((i,v,R::new(I::from(x[9]),I::from(x[10]))));
 }
 let(mut orbits,mut reps)=(Map::new(),Map::new());
 for (sig,gg) in groups{
  let (i,v,_)=gg[0].clone();let w=gg.iter().fold(ir(),|s,(_,_,r)|s+r);
  assert_ne!(w,ir());reps.insert(i,(v,w,gg.len()));
  for (j,_,w) in gg{assert!(orbits.insert(j,(i,w,sig)).is_none());}
 }
 assert_eq!((orbits.len(),reps.len()),(2241,463));
 let mut of=String::from("global_id\trepresentative_global_id\tweight_num\tweight_den\tZ2\tZ3\tZ4\tZ5\taxis0\tU\tV\n");
 for(i,(j,w,s))in orbits{of+=&format!("{i}\t{j}\t{}\t{}\t{}\n",w.numer(),w.denom(),s.map(|x|x.to_string()).join("\t"))}
 let mut rf=String::new();
 for (i,(v,w,n)) in reps{rf+=&format!("{}\t{}\t{}\t{i}\t{n}\n",v.map(|x|x.to_string()).join("\t"),w.numer(),w.denom());}
 fs::write(format!("{}/torus-orbit-rust.tsv",a[5]),of).unwrap();
 fs::write(format!("{}/torus-representatives-rust.tsv",a[5]),rf).unwrap();
 let mut ct=String::from("kind\torder\tr\tright_pop\tdual_radical_pop\tw2\tw3\tw4\tw5\tcount\n");
 for ((n,r,u,m,p),z) in sc{ct+=&format!("source\t{n}\t{r}\t{u}\t{m}\t{}\t{z}\n",p.map(|x|x.to_string()).join("\t"));}
 for ((r,u,m,p),z) in dc{ct+=&format!("detector\t0\t{r}\t{u}\t{m}\t{}\t{z}\n",p.map(|x|x.to_string()).join("\t"));}
 fs::write(format!("{}/torus-classes.tsv",a[5]),ct).unwrap();
 println!("PASS exact all raw Cartan and Clifford slash weights, H-pair and normalized 256-slot spin vacuum checks");
 println!("detector {dw:?}; wrong vacuum, right phase, full torus fail counts {bad:?}");
 println!("seed metadata {sw:?}; grouped by order {so:?}");
 println!("2241 original IDs, 463 exact projective torus signatures; no seed coefficient amplitudes decoded");
}
