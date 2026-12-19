use num_rational::BigRational as Q;
use num_traits::{Zero,One};
use serde_json::{Value,json};
use sha2::{Digest,Sha256};
use std::{collections::{BTreeMap as Map,VecDeque},fs, time::Instant};
type X=Map<usize,Q>;
type Spin=Vec<Vec<X>>;
type H=Map<Vec<usize>,Map<Vec<usize>,Q>>;
type Site=[usize;4];
const L13:&str="/private/tmp/p05-117-L13.BDGuxk7F";
const L12:&str="/private/tmp/p05-117-L12.QnjLNeoK";
const GPATH:&str="/Users/brandon/code/adinkra-codespace/results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin";
const ROSTER:&str="/private/tmp/p05-117-fourteen.aHEenr2P/binding14.json";
const TRANS:[usize;9]=[0,2,3,4,5,7,8,9,10];
const ETA:[usize;11]=[0,6,7,8,9,10,1,2,3,4,5];
const EDGES:[(usize,usize);10]=[(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)];
fn q(x:i64)->Q{Q::from_integer(x.into())}
fn frac(x:i64,y:i64)->Q{Q::new(x.into(),y.into())}
fn s(n:usize)->i64 {if n%2==0{1}else{-1}}
fn parity(n:usize)->i64{s(n.count_ones() as usize)}
fn put<K:Ord+Clone>(x:&mut Map<K,Q>,k:K,n:Q){let y=x.get(&k).cloned().unwrap_or_default()+n;if y.is_zero(){x.remove(&k);}else{x.insert(k,y);}}
fn lin<K:Ord+Clone>(x:&mut Map<K,Q>,y:&Map<K,Q>,c:&Q){for(k,v)in y{put(x,k.clone(),c*v)}}
fn unit(w:usize)->X{Map::from([(w,Q::one())])}
fn store(path:&str,sha:&str)->Vec<u8>{let b=fs::read(path).unwrap();let h=format!("{:x}",Sha256::digest(&b));assert_eq!(h,sha,"{path}");b}
fn json_read(dir:&str,name:&str,sha:&str)->Value{serde_json::from_slice(&store(&format!("{dir}/{name}"),sha)).unwrap()}
fn vecu(v:&Value)->Vec<usize>{v.as_array().unwrap().iter().map(|x|x.as_u64().unwrap() as usize).collect()}
fn same(v:&Value)->Site{vecu(v).try_into().unwrap()}
fn rat(v:&Value)->Q{v.as_str().unwrap().parse().unwrap()}
fn g(i:usize,w:usize,left:bool)->Option<(usize,i64)>{
 let j=i.min(15-i);if (w>>j&1!=0)!=(i<8){return None}
 let f=if i<8{(if left{2}else{-2})*parity(j&5)}else{1};
 Some((w^(1<<j),f*parity(w&((1<<j)-1))))
}
struct Clifford{m:Vec<[[i64;32];32]>,c:Map<(Vec<usize>,usize),[i64;32]>}
impl Clifford{
 fn new(blob:&[u8])->Self{assert_eq!(&blob[..8],b"SQPGATE1"); Self{m:(0..11).map(|a|std::array::from_fn(|i|std::array::from_fn(|j|{let p=72+2*(1024*a+32*i+j);2*i16::from_le_bytes(blob[p..p+2].try_into().unwrap())as i64}))).collect(),c:Map::new()}}
 fn act(&mut self,w:&[usize],j:usize)->[i64;32]{
  if w.is_empty(){let mut z=[0;32];z[j]=1;return z}
  let k=(w.to_vec(),j);if let Some(x)=self.c.get(&k){return *x}
  let i=w[0];let u=self.act(&w[1..],j);
  let mut z=std::array::from_fn(|p|u.iter().enumerate().map(|(v,&x)|self.m[i][p][v]*x).sum());
  for (idx,&v) in w[1..].iter().enumerate(){if ETA[i]==v{
   let t=w[1..].iter().enumerate().filter_map(|(k,&a)|(k!=idx).then_some(a)).collect::<Vec<_>>();
   let x=self.act(&t,j);let f=s(idx)*if i==0{4}else{2};
   for p in 0..32{z[p]-=f*x[p]}
  }}
  self.c.insert(k,z);z
 }
 fn x(&mut self,i:usize,j:usize,w:&[usize])->i64{
  let mut v=w.to_vec();v.sort_unstable();if v.windows(2).any(|x|x[0]==x[1]){return 0}
  let sign=s(w.iter().enumerate().map(|(p,a)|w[p+1..].iter().filter(|b|a>*b).count()).sum());
  parity(i&21)*sign*self.act(&v,j)[31-i]
 }
 fn spin(&self)->Spin{
  let mats:Vec<[[i64;32];32]>=(0..9).map(|a|std::array::from_fn(|i|std::array::from_fn(|j|{
    if a==0{self.m[0][i][j]/2}else{let z=(a-1)/2+2;(self.m[z][i][j]+(if a%2==1{1}else{-1})*self.m[z+5][i][j])/2}
  }))).collect();
  let mut out=Vec::new();
  for a in 0..9{for b in a+1..9{
   let mut ac=vec![X::new();256];
   for i in 16..32{for j in 16..32{
    let v=(0..32).map(|k|mats[b][j][k]*mats[a][k][i]).sum::<i64>();
    if v==0{continue}let c=frac(v*parity(i&5),8);
    for w in 0..256{if let Some((u,x))=g(31-i,w,true){if let Some((k,y))=g(j-16,u,true){put(&mut ac[w],k,&c*q(x*y));}}}
   }}
   out.push(ac);
  }}out
 }
}
fn apply(a:&[X],x:&X)->X{let mut y=X::new();for (&i,t)in x{lin(&mut y,&a[i],t)}y}
fn span(w:usize,m:&Spin)->Map<usize,X>{
 let mut stack=VecDeque::from([unit(w)]);let mut e=Map::new();
 while let Some(mut x)=stack.pop_front(){
  while let Some((&k,c0))=x.first_key_value(){
   let c=c0.clone();
   if let Some(y)=e.get(&k){lin(&mut x,y,&-c);}
   else{for r in x.values_mut(){*r/=c.clone();}for a in m{stack.push_back(apply(a,&x));}e.insert(k,x);break}
  }
 }e
}
fn projections(m:&Spin)->Vec<Vec<X>>{
 let a=span(0,m);let b=span(192,m);assert_eq!((a.len(),b.len()),(44,84));
 let mut e:Map<usize,(X,X)>=Map::new();
 for (k,t) in [a,b].into_iter().enumerate(){
  for v in t.into_values(){let mut z=v.clone();let mut b=if k==0{X::new()}else{v};
   while let Some((&i,c))=z.first_key_value(){let c=c.clone();
    if let Some((a,u))=e.get(&i){lin(&mut z,a,&-c.clone());lin(&mut b,u,&-c);}
    else{for v in z.values_mut().chain(b.values_mut()){*v/=c.clone();}e.insert(i,(z,b));break}
   }
  }
 }
 assert_eq!(e.len(),128);
 let mut out=vec![vec![X::new();256];3];
 for i in 0usize..256{
  if parity(i)<0{out[2][i]=unit(i);continue}
  let mut x=unit(i);let mut y=X::new();
  while let Some((&k,c))=x.first_key_value(){let c=c.clone();let (a,b)=&e[&k];lin(&mut x,a,&-c.clone());lin(&mut y,b,&c);}
  let mut p=unit(i);lin(&mut p,&y,&q(-1));out[0][i]=p;out[1][i]=y;
 }
 assert!(out[1][0].is_empty()&&out[1][192]==unit(192));out
}
