static PRIME:std::sync::atomic::AtomicI64=std::sync::atomic::AtomicI64::new(65521);
fn prime()->i64{PRIME.load(std::sync::atomic::Ordering::Relaxed)}
type Mat=[i64;256];
fn w(i:usize,a:usize)->i8{1-2*((i>>(3-a)&1)as i8)}
fn mult(a:&Mat,b:&Mat)->Mat {std::array::from_fn(|ij|{let (i,j)=(ij/16,ij%16);(0..16).map(|k|a[16*i+k]*b[16*k+j]).sum()})}
fn bracket(a:&Mat,b:&Mat)->Mat {let x=mult(a,b);let y=mult(b,a);std::array::from_fn(|i|x[i]-y[i])}
fn inv(mut x:i64)->i64{assert_ne!(x,0);let(mut y,mut n)=(1,prime()-2);while n>0{if n&1==1{y=y*x%prime()} x=x*x%prime();n>>=1;}y}
fn insert<const N:usize>(a:[i64;N], piv:&mut Vec<(usize,[i64;N])>)->bool{
 let mut a=a.map(|x|x.rem_euclid(prime()));for (j,b) in piv.iter(){let x=a[*j];for i in 0..N{a[i]=(a[i]-x*b[i]).rem_euclid(prime())}}
 if let Some(j)=a.iter().position(|&x|x!=0){let q=inv(a[j]);a=a.map(|x|q*x%prime());piv.push((j,a));true}else{false}
}
fn rank(pt:[Vec<usize>;2],g:&[Mat])->usize{
 let mut a=vec![]; for x in g {let v=std::array::from_fn(|i|pt[i/16].iter().map(|&j|x[16*(i%16)+j]).sum());insert::<32>(v,&mut a);}
 for z in 0..2{insert::<32>(std::array::from_fn(|i|i64::from(i/16==z&&pt[z].contains(&(i%16)))),&mut a);}
 a.len()
}
use std::collections::{BTreeMap as Map,BTreeSet as Set};
type Row=Map<usize,i64>;
type Atom=(usize,u16);
type Vecs=Map<Atom,i64>;
fn add<K:Ord+Copy>(a:&mut Map<K,i64>,k:K,x:i64){let z=(a.get(&k).copied().unwrap_or(0)+x).rem_euclid(prime());if z==0{a.remove(&k);}else{a.insert(k,z);}}
fn echelon(rows:impl IntoIterator<Item=Row>)->Map<usize,Row>{let mut out=Map::<usize,Row>::new();for mut r in rows {
 while let Some((&i,&x))=r.first_key_value(){if let Some(v)=out.get(&i){for (&j,&y) in v{add(&mut r,j,-x*y)}}else{let q=inv(x);r.values_mut().for_each(|v|*v=*v*q%prime());out.insert(i,r);break;}}
 }out}
fn kernel(n:usize,p:&Map<usize,Row>)->Vec<Row>{(0..n).filter(|j|!p.contains_key(j)).map(|j|{let mut v=Row::from([(j,1)]);for (&i,r) in p.iter().rev(){let d=-r.iter().filter_map(|(k,x)|v.get(k).map(|y|x*y)).sum::<i64>();add(&mut v,i,d);}v}).collect()}
fn signed(a:i64)->i64{let a=a.rem_euclid(prime());if a>prime()/2{a-prime()}else{a}}
fn lift(a:i64)->(i64,i64){for d in 1..=181{let x=signed(a*d);if x.abs()<=181{return (x,d)}}panic!("failed rational reconstruction: {a}")}
fn sign(n:u32)->i64{1-2*i64::from(n%2)}
fn gm(i:usize,u:usize)->Option<(usize,i64)>{let j=i.min(15-i);if (u>>j&1!=0)!=(i<8){return None}
 Some((u^(1<<j),sign((u&((1<<j)-1)).count_ones())*if i<8{-2*sign((j&5).count_ones())}else{1}))}
struct Act{f:Vec<Vec<(usize,i64)>>,s:Vec<Vec<(usize,i64)>>,aa:i64,rr:i64}
fn act(g:&Mat,aa:i64,rr:i64)->Act{
 let f=(0..16).map(|j|(0..16).filter_map(|i|(g[16*i+j]!=0).then_some((i,g[16*i+j]))).collect::<Vec<_>>()).collect::<Vec<_>>();
 let s=(0..256).map(|u|{let mut v=Row::new();for(j,col)in f.iter().enumerate(){if let Some((x,a))=gm(15-j,u){for &(i,c)in col{if let Some((k,b))=gm(i,x){add(&mut v,k,-sign((j&5).count_ones())*a*b*c);}}}}v.into_iter().map(|(k,n)|{let n=signed(n);assert_eq!(n%2,0);(k,n/2)}).collect()}).collect();
 Act{f,s,aa,rr}
}
impl Act{
 fn walk(&self,(u,m):Atom,mut put:impl FnMut(Atom,i64)) {
  for &(v,c) in &self.s[u]{put((v,m),c);}
  for i in (0..16).filter(|&i|m>>i&1!=0){for &(j,c)in &self.f[i]{
   if i==j{put((u,m),2*c);continue;}if m>>j&1!=0{continue;}
   let lo=i.min(j);let hi=i.max(j);let between=((1u16<<hi)-1)^((1u16<<(lo+1))-1);
   put((u,m^(1<<i)^(1<<j)),2*c*sign((m&between).count_ones()));
  }}
 }
 fn apply(&self,x:&Vecs)->Vecs {let mut v=Vecs::new();for (&k,&x) in x{self.walk(k,|l,y|add(&mut v,l,x*y))}v}
}
fn combine(b:&[Vecs],v:&Row)->Vecs{let mut out=Vecs::new();for (&j,&x)in v{for(&k,&y)in&b[j]{add(&mut out,k,x*y)}}out}
fn wa(i:usize)->[i64;4]{std::array::from_fn(|j|i64::from(w(i,j)))}
type Exact=Map<Atom,(i128,i128)>;
fn gcd(mut a:i128,mut b:i128)->i128{while b!=0{(a,b)=(b,a%b);}a.abs()}
fn exact(v:&Exact,g:usize,r:usize,acts:&[Act],rg:&[Mat],roots:&[Act]){
 let den=v.values().map(|&(_,d)|d).fold(1,|a,d| (a/gcd(a,d)).checked_mul(d).unwrap());
 let a:Map<_,_>=v.iter().map(|(&k,&(n,d))|(k,n.checked_mul(den/d).unwrap())).collect();
 let apply=|x:&Map<Atom,i128>,op:&Act,z:i128|{
  let mut out=Map::<Atom,i128>::new();
  for (&k,&c) in x{op.walk(k,|l,y|*out.entry(l).or_insert(0)+=c*y as i128);
   if z!=0{*out.entry(k).or_insert(0)+=z*c;}}
  out.retain(|_,x|*x!=0);out
 };
 for op in acts{assert!(apply(&a,op,2*((g-r)as i128*op.aa as i128+r as i128*op.rr as i128)).is_empty());}
 for (op,raw) in roots.iter().zip(rg){
  let nz=|q:usize,v:usize|(0..16).any(|i|raw[16*i+q]+raw[16*i+v]!=0);
  let degree=(g-r)*usize::from(nz(8,15))+r*usize::from(nz(0,7));let mut b=a.clone();
  for _ in 0..=degree{b=apply(&b,op,0);}
  assert!(b.is_empty(),"literal root cut failed ghost {g} r {r}");
 }
}
fn calc(g:usize,r:usize,d:usize,gs:&[Mat],acts:&[Act],roots:&[Act])->Vec<Vecs>{
 let n=11+r; let mut weights=Set::new();for j in 0..=g-r {for k in 0..=r {
  let weight=std::array::from_fn::<_,4,_>(|i|j as i64*wa(8)[i]+(g-r-j)as i64*wa(15)[i]+k as i64*wa(0)[i]+(r-k)as i64*wa(7)[i]);weights.insert(weight);
 }}
 let h:Vec<_>=(0..4).map(|j|act(&std::array::from_fn(|ij|if ij/16==ij%16{wa(ij/16)[j]}else{0}),0,0)).collect();
 let aw:Vec<[i64;4]>=(0..256).map(|u|std::array::from_fn(|j|{let s=&h[j].s[u];assert!(s.len()<=1&&s.first().is_none_or(|x|x.0==u));-s.first().map_or(0,|x|x.1/2)})).collect();
 let wm:Vec<_>=(0..=u16::MAX).filter(|m|m.count_ones()as usize==n).map(|m|(m,std::array::from_fn::<_,4,_>(|a|(0..16).filter(|i|m>>i&1!=0).map(|i|wa(i)[a]).sum::<i64>()))).collect();
 let mut basis=vec![];for (u,wu)in aw.iter().enumerate() {if (u.count_ones()as usize+n+g)%2==0{for &(m,w)in &wm{if weights.contains(&std::array::from_fn(|i|w[i]-wu[i])){basis.push((u,m));}}}}
 let mut rows=Vec::new();for a in acts{
  let mut rr=Map::<Atom,Row>::new();for (i,&k)in basis.iter().enumerate(){a.walk(k,|l,x|add(rr.entry(l).or_default(),i,x));add(rr.entry(k).or_default(),i,2*((g-r)as i64*a.aa+r as i64*a.rr));}
  rows.extend(rr.into_values());
 }
 rows.sort_by_key(|r|r.len());let stab=echelon(rows.clone());let mut b:Vec<Vecs>=kernel(basis.len(),&stab).into_iter().map(|q|q.into_iter().map(|(i,x)|(basis[i],x)).collect()).collect();
 let mut cuts=vec![];for (a,raw) in roots.iter().zip(gs){if d==b.len(){break}
  let nz=|q:usize,v:usize|(0..16).any(|i|raw[16*i+q]+raw[16*i+v]!=0);
  let degree=(g-r)*usize::from(nz(8,15))+r*usize::from(nz(0,7));
  if degree==0{continue} let mut rr=Map::<Atom,Row>::new();
  for(i,x)in b.iter().enumerate(){let mut v=x.clone();for _ in 0..=degree{v=a.apply(&v);}for(k,x)in v{add(rr.entry(k).or_default(),i,x);}}
  let piv=echelon(rr.into_values());if !piv.is_empty(){b=kernel(b.len(),&piv).iter().map(|q|combine(&b,q)).collect();cuts.push(b.len());}
 }
 eprintln!("ghost {g} r {r}: weight {} stabilizer {} cuts {cuts:?} output {}",basis.len(),basis.len()-stab.len(),b.len());
 assert_eq!(b.len(),d);
 b
}
fn main(){
 if let Ok(p)=std::env::var("PRIME"){PRIME.store(p.parse().unwrap(),std::sync::atomic::Ordering::Relaxed);}
 let mut simple=vec![];
 for k in 0..4{let x=std::array::from_fn(|ij|{let (i,j)=(ij/16,ij%16);i64::from((0..4).all(|z|w(i,z)-w(j,z)==if z==k{2}else if k<3&&z==k+1{-2}else{0}))});simple.push(x);simple.push(std::array::from_fn(|ij|x[16*(ij%16)+ij/16]));}
 let mut gs=vec![];let mut pv=vec![];for &x in &simple{if insert(x,&mut pv){gs.push(x)}}
 let mut i=0;while i<gs.len(){for x in &simple{let y=bracket(x,&gs[i]);if insert(y,&mut pv){gs.push(y)}}i+=1;}
 assert_eq!(gs.len(),36);
 let mut rows=vec![Row::new();32];
 for (k,g)in gs.iter().enumerate(){for i in 0..16 {add(&mut rows[i],k,g[16*i]+g[16*i+7]);add(&mut rows[16+i],k,g[16*i+8]+g[16*i+15]);}}
 for (i,k)in [(0,37),(7,37),(24,36),(31,36)]{add(&mut rows[i],k,1)}
 let piv=echelon(rows);assert_eq!(piv.len(),23);
 let acts:Vec<_>=kernel(38,&piv).iter().map(|v|{let mut g=[0;256];for(&i,&c)in v {if i<36{for(j,&x)in gs[i].iter().enumerate(){g[j]+=signed(c)*x;}}}
 let aa=signed(*v.get(&36).unwrap_or(&0));let rr=signed(*v.get(&37).unwrap_or(&0));
 for i in 0..16{assert_eq!(g[16*i]+g[16*i+7]+rr*i64::from(i==0||i==7),0);assert_eq!(g[16*i+8]+g[16*i+15]+aa*i64::from(i==8||i==15),0);}
 act(&g,aa,rr)
 }).collect();
 let rg:Vec<_>=gs.iter().filter(|g|mult(g,g).iter().all(|&c|c==0)).copied().collect();assert_eq!(rg.len(),32);
 let roots:Vec<_>=rg.iter().map(|g|act(g,0,0)).collect();
 let j=std::env::args().nth(1).unwrap().parse::<usize>().unwrap();
 let dims:&[_]=match j {3=>&[16,31,21,5],4=>&[17,38,34,11,2],_=>panic!()};
 if let Ok(path)=std::env::var("VERIFY_TSV"){
  let mut columns=Map::<(usize,usize),Exact>::new();
  for l in std::fs::read_to_string(path).unwrap().lines(){let [i,r,u,m,n,d]:[i128;6]=l.split_whitespace().map(|x|x.parse().unwrap()).collect::<Vec<_>>().try_into().unwrap();assert!(columns.entry((r as usize,i as usize)).or_default().insert((u as usize,m as u16),(n,d)).is_none());}
  let mut i=0;for (r,&d)in dims.iter().enumerate(){for v in calc(j,r,d,&rg,&acts,&roots){let q=columns.remove(&(r,i)).unwrap();assert_eq!(q.len(),v.len());for (&k,&(n,d))in&q{assert_eq!(v[&k],n.rem_euclid(prime()as i128)as i64*inv(d.rem_euclid(prime()as i128)as i64)%prime());}exact(&q,j,r,&acts,&rg,&roots);i+=1;}}
  assert!(columns.is_empty());println!("verified {i} exact columns against every stabilizer and root-power equation");return;
 }
 let mut total=0;for (r,&d) in dims.iter().enumerate(){for v in calc(j,r,d,&rg,&acts,&roots){
  for ((u,m),x)in v{let (num,den)=if std::env::var_os("MOD_ONLY").is_some(){(x,1)}else{lift(x)};println!("{total}\t{r}\t{u}\t{m}\t{num}\t{den}");}total+=1;
 }}
}
