use std::{collections::{BTreeMap,HashMap},io::Write};
type W=[i8;5]; type K=(u16,u8,u8,u8);
type Row=Vec<(usize,i64)>;
fn gam(a:u8,m:u8)->Option<(u8,i64)>{let b=1<<(a%5);if (m&b!=0)!=(a>=5){return None}Some((m^b,1-2*((m&(b-1)).count_ones()%2) as i64))}
fn es(m:u8,r:u8)->Option<(u8,i64)>{let (a,b)=if r<4{(r,r+6)}else{(3,4)};let (n,x)=gam(b,m)?;let (j,y)=gam(a,n)?;Some((j,x*y))}
fn ev(a:u8,r:u8)->Option<(u8,i64)>{if r<4{if a==r+1{Some((r,1))}else if a==r+5{Some((r+6,-1))}else{None}}else if a==9{Some((3,1))}else if a==8{Some((4,-1))}else{None}}
fn wt(m:u8,i:usize)->i8{2*((m>>i)&1) as i8-1}
fn vw(a:u8,i:usize)->i8{if a as usize%5!=i{0}else if a<5{2}else{-2}}
type Z=BTreeMap<K,i128>;
fn sign(m:u16,n:u16)->i128{if (0..16).filter(|&i|n>>i&1!=0).map(|i|((m as u32)>>(i+1)).count_ones()).sum::<u32>()%2==0{1}else{-1}}
fn add(z:&mut Z,k:K,x:i128){let v=z.get(&k).copied().unwrap_or(0)+x;if v==0{z.remove(&k);}else{z.insert(k,v);}}
fn trans(a:u8,r:u8,low:bool)->Option<(u8,i64)>{if low{(0..10).find_map(|j|ev(j,r).filter(|&(i,_)|i==a).map(|(_,s)|(j,s)))}else{ev(a,r)}}
fn sp(a:u8,r:u8,low:bool)->Option<(u8,i64)>{if low{(0..32).find_map(|j|es(j,r).filter(|&(i,_)|i==a).map(|(_,s)|(j,s)))}else{es(a,r)}}
fn vect(k:u16,r:u8,low:bool)->Vec<(u16,i128)>{
(0..10).filter(|&j|k>>j&1!=0).filter_map(|j|{let (i,s)=trans(j,r,low)?;if k>>i&1!=0{return None}let m=k^(1<<j);Some((m|(1<<i),s as i128*sign(1<<j,m)*sign(1<<i,m))) }).collect()
}
fn step(z:&Z,r:u8,low:bool,ms:&[u8],pair:bool)->Z{
let mut out=Z::new();
for (&(k,a,b,v),&coef) in z{
if !pair {
if let Some((m,s))=sp(v,r,low){add(&mut out,(k,a,b,m),coef*s as i128);}
for (j,t,flip) in [(a,b,false),(b,a,true)]{if let Some((m,s))=trans(j,r,low){if m!=t {add(&mut out,(k,m.min(t),m.max(t),v),coef*if (m>t)^flip{-s as i128}else{s as i128});}}}
}
for (j,&w) in ms.iter().enumerate(){if k>>j&1==0{continue}if let Some((m,s))=sp(w,r,low){
let l=ms.binary_search(&m).unwrap();if k>>l&1!=0{continue}
let kk=k^(1<<j);add(&mut out,(kk^(1<<l),a,b,v),coef*s as i128*sign(1<<j,kk)*sign(1<<l,kk));
}}
}
out
}

fn lift(z:Z,ms:&[u8],pair:bool)->HashMap<u16,Z>{
let mut rows=BTreeMap::<u16,(BTreeMap<u16,i128>,Z)>::new();
let mut queue=std::collections::VecDeque::from([(BTreeMap::from([(7,1)]),z)]);
while let Some((mut a,mut b))=queue.pop_front(){
while let Some((&i,&x))=a.first_key_value(){
if let Some((aa,bb))=rows.get(&i){
for (&k,&y) in aa {let z=a.get(&k).copied().unwrap_or(0)-x*y;if z==0{a.remove(&k);}else{a.insert(k,z);}}
for (&k,&y) in bb {add(&mut b,k,-x*y);}
}else{
for y in a.values_mut(){assert_eq!(*y%x,0);*y/=x;}
for y in b.values_mut(){assert_eq!(*y%x,0);*y/=x;}
for r in 0..5{
let mut next=BTreeMap::new();for (&k,&v) in &a{for (h,t) in vect(k,r,true){let z=next.get(&h).copied().unwrap_or(0)+t*v;if z==0{next.remove(&h);}else{next.insert(h,z);}}}
queue.push_back((next,step(&b,r,true,ms,pair)));
}
rows.insert(i,(a.clone(),b.clone()));break;
}
}
if a.is_empty(){assert!(b.is_empty());}
}
assert_eq!(rows.len(),120);
let mut out=HashMap::new();
for (&i,(a,b)) in rows.iter().rev(){
let mut x=b.clone();
for (&k,&c) in a.iter().skip(1){let y:&Z=&out[&k];for (&j,&v) in y{add(&mut x,j,-c*v);}}
out.insert(i,x);
}
for (&k,z) in &out{for r in 0..5{
let a=step(z,r,false,ms,pair);let mut b=Z::new();for (h,c) in vect(k,r,false){for (&j,&v) in &out[&h]{add(&mut b,j,c*v);}}
assert_eq!(a,b);
}}
out
}
fn dual(m:u16)->(u16,i128){(((m&31)<<5)|(m>>5),if (m&31).count_ones()*(m>>5).count_ones()%2==0{1}else{-1})}
fn f2(a:u16,b:u16)->Option<(u16,i128)>{if a&b!=0{return None}let (y,s)=dual(a|b);let out=1023^y;Some((out,s*sign(y,out)*sign(a,b)))}
fn masks(d:u32)->Vec<u16>{(0u16..1024).filter(|m|m.count_ones()==d).collect()}
fn adj(t:u16,aa:&[u16])->Vec<(u16,u16,i128)>{
let (td,ts)=dual(t);let mut out=vec![];
for &a in aa{for &b in aa{if let Some((d,s))=f2(a,b){if d==td{let (ad,asgn)=dual(a);let (bd,bsgn)=dual(b);out.push((ad,bd,s*ts*asgn*bsgn));}}}}
out
}
fn main() {
let ms:Vec<u8>=(0u8..32).filter(|x|x.count_ones()%2==1).collect();
let mut parent=Z::new();
for line in std::fs::read_to_string("exact-120-parent-1-65521.tsv").unwrap().lines(){
let n:Vec<i128>=line.split_whitespace().map(|s|s.parse().unwrap()).collect();
add(&mut parent,(n[0] as u16,n[1] as u8,n[2] as u8,n[3] as u8),8192*n[4]/n[5]);}
let p=lift(parent,&ms,false);
type G=(u8,u8,u8);
type A=(u16,u16);
let mut t=BTreeMap::<A,BTreeMap<G,i128>>::new();
let mut dual=BTreeMap::<G,BTreeMap<A,i128>>::new();
for (&j,z) in &p{for (&(s,a,b,m),&x) in z {
assert_eq!(s.count_ones(),1);assert!(t.entry((j,s)).or_default().insert((a,b,m),x).is_none());assert!(dual.entry((a,b,m)).or_default().insert((j,s),x).is_none());
}}
fn gram(v:&BTreeMap<G,i128>,dual:&BTreeMap<G,BTreeMap<A,i128>>,t:&BTreeMap<A,BTreeMap<G,i128>>)->BTreeMap<G,i128>{
let mut out=BTreeMap::<G,i128>::new();
for (k,c) in v{for (j,d) in &dual[k]{for (&h,&e) in &t[j]{*out.entry(h).or_default()+=c*d*e;}}}out.retain(|_,x|*x!=0);out
}
let trace=t.values().flat_map(|x|x.values()).map(|&x|x*x).sum::<i128>();
assert_eq!(trace%560,0);let lam=trace/560;assert!(lam>0);
for v in t.values(){assert_eq!(gram(v,&dual,&t),v.iter().map(|(&k,&c)|(k,c*lam)).collect());}
eprintln!("exact TT^T source scale factor λ={lam}; {} supported signed T inputs, {} geometric ambient positions",t.len(),dual.len());

let mut src=Z::new();
for line in std::fs::read_to_string("hhh.out").unwrap().lines().skip(1){
let n:Vec<i128>=line.split_whitespace().map(|s|s.parse().unwrap()).collect();assert_eq!(n.len(),5);
add(&mut src,(n[0] as u16,n[1] as u8,n[2] as u8,n[3] as u8),n[4]);}
assert_eq!(src.len(),12700);
let mut lowered=Z::new();
for (r,f) in [(3,-1),(4,2)]{for (k,v) in step(&src,r,true,&ms,false){add(&mut lowered,k,f*v);}}
let mut per=BTreeMap::<u16,BTreeMap<G,i128>>::new();
for ((k,a,b,m),x) in lowered{per.entry(k).or_default().insert((a,b,m),x);}
let mut map=[(0u16,0i128);16];
for l in std::fs::read_to_string("checked-letters.tsv").unwrap().lines().filter(|l|l.starts_with("0 ")){
let v:Vec<usize>=l.split_whitespace().map(|s|s.parse().unwrap()).collect();
let n=match v[3]{49141=>1,16380=>-1,32761=>2,32760=>-2,1=>4,_=>panic!()};
map[ms.binary_search(&(v[1] as u8)).unwrap()]=(1<<v[2],n);
}
assert!(map.iter().all(|&(_,n)|n!=0));
let mut terms=0;
println!("matched native scale common factor: -64*8192/(562949953421312*{lam}*16384); columns: native creator-mask, split parent-3form mask, native dual annihilator one-mask, signed numerator");
for (k,m) in per{
let mut w=BTreeMap::<A,i128>::new();
for (g,x) in &m{for (&a,&z) in &dual[g]{*w.entry(a).or_default()+=x*z;}}
let mut back=BTreeMap::<G,i128>::new();
for ((j,s),z) in w{if z!=0{
for (&g,&x) in &t[&(j,s)]{*back.entry(g).or_default()+=x*z;}

let mut kn=0u16;let mut coeff=z;
for (i,&(bit,n)) in map.iter().enumerate(){if k>>i&1!=0{coeff*=n*sign(kn,bit);kn|=bit;}}
let (sn,n)=map[s.trailing_zeros() as usize];assert_eq!(4%n,0); coeff*=4/n;
println!("{kn} {j} {sn} {coeff}");terms+=1;
}}
back.retain(|_,x|*x!=0);assert_eq!(back,m.into_iter().map(|(g,x)|(g,x*lam)).collect());
}
eprintln!("exact coordinate-level reconstruction passed, nonzero words={terms}");
}
