use std::collections::{BTreeMap,BTreeSet};
use std::io::Read;
type V=BTreeMap<u16,i64>;
fn get(a:&V,k:u16)->i64 {*a.get(&k).unwrap_or(&0)}
fn mix(a:&V,c:i64,b:&V,d:i64,p:i64)->V {
 let mut v=V::new(); for (&k,&x) in a {v.insert(k,c*x);}
 for (&k,&x) in b {*v.entry(k).or_insert(0)+=d*x;}
 v.retain(|_,x|{*x=x.rem_euclid(p); *x!=0});v
}
fn sign(n:u32)->i64 {if n%2==0 {1} else {-1}}
const H:[i64;16]=[1,-1,1,-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1,1];
fn q(i:u16,v:&V,p:i64)->V {
 let mut out=V::new();
 for (&m,&x) in v { for (j,wedge) in [(i,true),(15-i,false)] {
  let b=1u16<<j;
  if (m&b==0)!=wedge {continue;}
  *out.entry(m^b).or_insert(0)+=sign((m&(b-1)).count_ones())*x*if wedge{1}else{H[i as usize]};
 }}
 out.retain(|_,x|{*x=x.rem_euclid(p);*x!=0});out
}
fn pow(mut a:i64,mut e:i64,p:i64)->i64 {let mut b=1;while e>0{if e%2==1{b=b*a%p} a=a*a%p;e/=2} b}
fn projector(i:u16,v:&V,p:i64)->V {
 mix(&q(i,&q(15-i,v,p),p),H[i as usize]*(p+1)/2,&V::new(),0,p)
}
fn bit(i:u16,v:&V,p:i64)->(V,V) {
 let z=projector(i,v,p); (mix(v,1,&z,-1,p),z)
}
fn bank(v:&V,p:i64)->Vec<V> {
 let (a,b)=bit(0,v,p);
 let mut cols=vec![];
 for s in [a,b] {
  let mut hist=vec![s];
  for i in [1,2,4,8] {
   let mut next=vec![V::new();hist.len()+1];
   for (j,x) in hist.iter().enumerate() {
    let (a,b)=bit(i,x,p);
    next[j]=mix(&next[j],1,&a,1,p);
    next[j+1]=mix(&next[j+1],1,&b,1,p);
   }
   hist=next;
  }
  for x in hist {
   let mut y=x.clone();
   for i in [3,5,6] { y=mix(&projector(i,&y,p),2,&y,-1,p); }
   cols.push(mix(&x,(p+1)/2,&y,(p+1)/2,p));
   cols.push(mix(&x,(p+1)/2,&y,-((p+1)/2),p));
  }
 }
 let z=cols.iter().fold(V::new(),|a,b|mix(&a,1,b,1,p));
 assert_eq!(&z,v);cols
}
struct Elim(Vec<Option<Vec<i64>>>);
impl Elim {
 fn new(n:usize)->Self {Self(vec![None;n])}
 fn add(&mut self,mut row:Vec<i64>,p:i64)->bool {
  for i in 0..row.len() {
   let a=row[i].rem_euclid(p); if a==0 {continue;}
   if let Some(old)=&self.0[i] {for j in i..row.len(){row[j]=(row[j]-a*old[j]).rem_euclid(p);} }
   else {let inv=pow(a,p-2,p); for x in &mut row[i..]{*x=x.rem_euclid(p)*inv%p;} self.0[i]=Some(row);return true;}
  }false
 }
 fn rank(&self)->usize {self.0.iter().flatten().count()}
 fn piv(&self)->Vec<usize>{self.0.iter().enumerate().filter(|(_,x)|x.is_some()).map(|(i,_)|i).collect()}
}
const C:[usize;8]=[0,1,2,4,8,3,5,6];
fn orientation(m:u16)->(usize,i64){
 let mut old=vec![]; let mut pair=0;
 for (k,i) in C.into_iter().enumerate(){for (j,a) in [i,15-i].into_iter().enumerate(){
  if m&(1<<a)!=0 {pair|=1<<(2*k+j);old.push(a);}
 }}
 let n=old.iter().enumerate().map(|(i,a)|old[i+1..].iter().filter(|b|a>*b).count()).sum::<usize>();
 (pair,sign(n as u32))
}
fn twist(f:usize)->i64{
 let mut n=0;let mut y=0;
 for k in 0..8{if (f>>(2*k))&1!=0{n+=y;} y+=(f>>(2*k+1))&1;}
 sign(n as u32)
}
fn fock(v:&V,p:i64)->Vec<i64>{
 let mut a=vec![0;65536];for (&m,&v) in v{let (j,s)=orientation(m);a[j]=(s*v).rem_euclid(p);}
 let inv=(p+1)/2;
 for (k,i) in C.into_iter().enumerate(){let h=H[i];let x=1<<(2*k);let y=x*2;
  for j in 0..65536 {if j&(x|y)!=0 {continue;}
   let a0=a[j];let a3=a[j|x|y];
   a[j]=(inv*(a0-h*a3)).rem_euclid(p);a[j|x]=(inv*a[j|x]).rem_euclid(p);
   a[j|x|y]=(inv*(h*a0+a3)).rem_euclid(p);
  }
 }
 for (j,v) in a.iter_mut().enumerate(){*v=(*v*twist(j)).rem_euclid(p);} a
}
fn fidx(x:usize,y:usize)->usize{
 let mut j=0;for k in 0..8{j|=(((x>>k)&1)+2*((y>>k)&1))<<(2*k);}j
}
fn inverse_row(m:u16)->Vec<(usize,usize,i64)>{
 let (j,s)=orientation(m);
 let mut a=vec![(0,0,s)];
 for (k,i) in C.into_iter().enumerate(){
  let h=H[i];
  let terms: &[(usize,usize,i64)]=match (j>>(2*k))&3{
   0=>&[(0,0,1),(1,1,h)],1=>&[(1,0,2)],2=>&[(0,1,1)],3=>&[(0,0,-h),(1,1,1)],_=>unreachable!()
  };
  a=a.iter().flat_map(|&(x,y,c)|terms.iter().map(move |&(u,v,b)|(x|(u<<k),y|(v<<k),c*b))).collect();
 }
 for (x,y,c) in &mut a{*c*=twist(fidx(*x,*y));}a
}
fn control(p:i64){
 let mut v=V::new();for m in [0u16,1,32768,32769,33,176,34555,65535,5261]{v.insert(m,37+(m as i64)%110);}
 let a=fock(&v,p);
 for m in 0u16..=65535 {
  let z=inverse_row(m).iter().map(|&(x,y,c)|c*a[fidx(x,y)]).sum::<i64>().rem_euclid(p);
  assert_eq!(z,get(&v,m));
 }
 for (k,i) in C.into_iter().enumerate(){
  let z=fock(&projector(i as u16,&v,p),p);
  for j in 0..65536{assert_eq!(z[j],if j&(1<<(2*k))!=0{a[j]}else{0});}
 }
 // Full single charge, including Koszul twist. An even word has no active right sign.
 for (k,i) in C.into_iter().enumerate(){for (j,create) in [(i,true),(15-i,false)]{
  let out=fock(&q(j as u16,&v,p),p);
  let mut want=vec![0;65536];
  let mask=1<<(2*k);
  for (m,&z) in a.iter().enumerate(){
   if (m&mask==0)!=create {continue;}
   let lower=(0..k).filter(|l|m&(1<<(2*l))!=0).count() as u32;
   want[m^mask]=(z*sign(lower)*if create{1}else{2*H[i]}).rem_euclid(p);
  }
  assert_eq!(out,want);
 }}
}
fn main(){
 let mut raw=Vec::new();std::io::stdin().read_to_end(&mut raw).unwrap();
 let s=|k|u16::from_le_bytes(raw[k..k+2].try_into().unwrap());
 let i=|k|u32::from_le_bytes(raw[k..k+4].try_into().unwrap());
 let p=i(0) as i64; let n=i(4) as usize; assert_eq!(raw.len(),8+10*n);
 control(p);
 let br=std::fs::read(std::env::args().nth(1).unwrap()).unwrap();
 let j=|k|i32::from_le_bytes(br[k..k+4].try_into().unwrap());
 let dim=j(0) as usize; assert_eq!(dim,22);
 let mut offset=4;let mut bank=vec![];
 for _ in 0..dim{
  let len=j(offset) as usize;offset+=4;
  let mut map=vec![vec![];256];
  for _ in 0..len{map[br[offset] as usize].push((br[offset+1] as usize,j(offset+2) as i64));offset+=6;}
  bank.push(map);
 }
 assert_eq!(offset,br.len());
 let mut groups=BTreeMap::<(u16,u16),V>::new();
 for x in (8..raw.len()).step_by(10) {let a=i(x+6) as i64;if a!=0{assert!(groups.entry((s(x),s(x+2))).or_default().insert(s(x+4),a).is_none());}}
 let mut gate=Elim::new(dim);let mut witnesses=vec![];
 let mut gate_rows=vec![vec![];5];
 for r in 0..5 {for m in 0u16..=65535{
   let d=r+16-m.count_ones() as usize;
   if d==1||d==3||d==5&&m&32769==0 {gate_rows[r].push((m,d,inverse_row(m)));}
 }}
 let fidxs=(0..256).map(|x|(0..256).map(|y|fidx(x,y)).collect::<Vec<_>>()).collect::<Vec<_>>();
 let mut row=vec![0;dim];
 for ((r,u),v) in groups {
  let a=fock(&v,p);
  assert!((0..256).filter(|x| (*x as u16).count_ones()%2!=0).all(|x|(0..256).all(|y|a[fidxs[x][y]]==0)));
  for (m,d,inv) in &gate_rows[r as usize] {
   for (id,b) in bank.iter().enumerate(){
    row[id]=inv.iter().map(|&(x,y,c)|c*b[x].iter().map(|&(z,k)|k*a[fidxs[z][y]]).sum::<i64>()).sum::<i64>().rem_euclid(p);
   }
   if gate.add(row.clone(),p){witnesses.push((r,u,*m,*d,row.clone()));}
  }
  if gate.rank()==dim {break;}
 }
 println!("prime={p} gate_rank={} gate_pivots={:?}",gate.rank(),gate.piv());
 for (r,u,m,d,row) in witnesses{println!("{r} {u} {m} {d} {row:?}");}
}
