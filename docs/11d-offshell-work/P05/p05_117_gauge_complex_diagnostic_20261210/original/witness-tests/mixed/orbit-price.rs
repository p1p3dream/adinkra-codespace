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
fn forward_row(x:usize,y:usize)->Vec<(u16,i64)>{let mut v=vec![(0u16,twist(fidx(x,y)))];for(k,i)in C.into_iter().enumerate(){let h=H[i];let(xb,yb)=((x>>k)&1,(y>>k)&1);let ij=1u16<<i;let ji=1u16<<(15-i);let choices=match (xb,yb){(0,0)=>vec![(0,1),(ij|ji,-h)],(1,0)=>vec![(ij,1)],(0,1)=>vec![(ji,2)],(1,1)=>vec![(0,h),(ij|ji,1)],_=>unreachable!()};v=v.into_iter().flat_map(|(m,z)|choices.iter().map(move|&(j,s)|(m|j,s*z))).collect();}
 for(k,z)in &mut v{*z*=orientation(*k).1;}v} // 256 times each unnormalized Fock row.
fn main(){let a:Vec<_>=std::env::args().collect();let br=std::fs::read(&a[1]).unwrap();let j=|k|i32::from_le_bytes(br[k..k+4].try_into().unwrap());let mut b=vec![];let mut o=4;for _ in 0..22{let n=j(o);o+=4;let mut v=vec![vec![];256];for _ in 0..n{v[br[o]as usize].push((br[o+1]as usize,j(o+2)as i64));o+=6;}b.push(v)}assert_eq!(o,br.len());
 let dir=std::path::Path::new(&a[2]);let t=std::fs::read_to_string(dir.join("final-65521.log")).unwrap();
 let mut known=BTreeSet::new();let mut outkeys=vec![];for l in t.lines().filter(|x|x.contains(" row [")){let v=l.split_whitespace().take(3).map(|x|x.parse::<u16>().unwrap()).collect::<Vec<_>>();known.insert((v[0],v[1],v[2]));outkeys.push((v[0],v[1],v[2]));}
 for l in std::fs::read_to_string(dir.join("stage2/addrs.tsv")).unwrap().lines(){let v=l.split_whitespace().map(|x|x.parse::<u16>().unwrap()).collect::<Vec<_>>();known.insert((v[0],v[1],v[2]));}
 let tail=a.len()>4;let out=if tail{"orbit-tail"}else{"orbit"};if tail{for l in std::fs::read_to_string(dir.join("orbit/addrs.tsv")).unwrap().lines(){let v:Vec<u16>=l.split_whitespace().map(|n|n.parse().unwrap()).collect();known.insert((v[0],v[1],v[2]));}let accepted:std::collections::BTreeSet<_>=std::fs::read_to_string(dir.join("orbit/joined-65521.tsv")).unwrap().lines().map(|l|{let v:Vec<u16>=l.split_whitespace().take(3).map(|n|n.parse().unwrap()).collect();(v[0],v[1],v[2])}).collect();outkeys.retain(|k|!accepted.contains(k));}
 let mut price=vec![];let mut fcache=BTreeMap::new();let mut allreq=BTreeSet::new();for(r,u,m)in outkeys{let rr=inverse_row(m);let mut need=BTreeSet::new();let mut lines=String::new();for(i,c)in b.iter().enumerate(){let mut z=BTreeMap::new();for &(x,y,co)in &rr{for &(s,k)in &c[x]{for &(v,w)in fcache.entry((s,y)).or_insert_with(||forward_row(s,y)).iter(){*z.entry(v).or_insert(0i64)+=k*co*w;}}}lines+=&format!("{r} {u} {m} {i}");for(k,v)in z{if v!=0{need.insert((r,u,k));lines+=&format!(" {k}:{v}");}}lines+="\n";}
 allreq.extend(need.iter().copied());price.push((need,lines));}
 let cap:usize=a[3].parse().unwrap();let mut accepted=String::new();let mut live=known.clone();let mut kept=0;while !price.is_empty(){let(j,cost)=price.iter().enumerate().map(|(j,(s,_))|(j,s.difference(&live).count())).min_by_key(|x|x.1).unwrap();if live.len()-known.len()+cost>cap{break}let(s,ss)=price.remove(j);live.extend(s);accepted+=&ss;kept+=1;}
 let add:String=live.difference(&known).map(|(r,u,m)|format!("{r} {u} {m}\n")).collect();std::fs::write(dir.join(out).join("words.tsv"),accepted).unwrap();std::fs::write(dir.join(out).join("addrs.tsv"),add).unwrap();println!("all new {} under cap {cap} accepted rows {kept} new requests {}",allreq.difference(&known).count(),live.len()-known.len());}
