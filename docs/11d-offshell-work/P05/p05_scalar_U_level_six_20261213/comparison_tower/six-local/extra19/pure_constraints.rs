const P:i64=65521;
type E=(usize,usize,usize);
type L=(usize,usize);
fn canon(a:usize,b:usize,sk:bool)->Option<(L,i64)>{
 if sk&&a==b {None}else if a<=b{Some(((a,b),1))}else{Some(((b,a),if sk{-1}else{1}))}
}
fn act(pair:L,i:usize,j:usize,sk:bool)->Vec<(L,i64)>{
 let(a,b)=pair;let mut out=vec![];
 if a==j{out.extend(canon(i,b,sk));}
 if b==j{out.extend(canon(a,i,sk));}
 out
}
fn dim(w:[i64;5])->i64{
 let (a,b)=(0..5).flat_map(|i|(i+1..5).map(move|j|(w[i]-w[j]+(j-i) as i64,(j-i) as i64)))
 .fold((1,1),|(a,b),(x,y)|(a*x,b*y));assert_eq!(a%b,0);a/b
}
fn cas(w:[i64;5])->i64{w.into_iter().enumerate().map(|(i,c)|c*(c+4-2*i as i64)).sum()}
fn rk(mut a:Vec<Vec<i64>>)->usize{
 let mut r=0;let m=a[0].len();
 for j in 0..m{
  let Some(i)=(r..a.len()).find(|&i|a[i][j].rem_euclid(P)!=0)else{continue;};
  a.swap(i,r);let v=a[r][j].rem_euclid(P);
  for i in r+1..a.len(){let d=a[i][j].rem_euclid(P);if d==0{continue;}for k in j..m{a[i][k]=(v*a[i][k]-d*a[r][k]).rem_euclid(P);}}
  r+=1;
 }
 r
}
use std::collections::BTreeMap as M;
type W=[i8;5];
fn plus(a:W,b:W)->W{std::array::from_fn(|j|a[j]+b[j])}
fn minus(a:W,b:W)->W{std::array::from_fn(|j|a[j]-b[j])}
fn wt(a:usize)->W{std::array::from_fn(|j|if a==j{1}else{0})}
fn gcd(mut a:i128,mut b:i128)->i128{a=a.abs();b=b.abs();while b!=0{(a,b)=(b,a%b);}a}
fn exact(mut a:Vec<Vec<i128>>, m:usize)->(usize,usize){
 let mut r=0;let mut left=0;
 for j in 0..m{
  let Some(i)=(r..a.len()).find(|&i|a[i][j]!=0)else{continue;};
  a.swap(r,i);
  let v=a[r][j];
  for i in r+1..a.len(){let d=a[i][j];if d==0{continue;}
   let g=gcd(v,d);for k in j..m{a[i][k]=(v/g)*a[i][k]-(d/g)*a[r][k];}
   let s=a[i].iter().copied().fold(0,gcd).max(1);for x in &mut a[i]{*x/=s;}
  }
  if j<m-1{left+=1;}
  r+=1;
 }
 (left,r)
}
fn run(){
 let l:Vec<L>=(0..5).flat_map(|a|(a+1..5).map(move|b|(a,b))).collect();
 let t:Vec<E>=(0..5).flat_map(|a|(a+1..5).flat_map(move |b|(0..5).map(move|c|(a,b,c)))).collect();
 let n=t.len();
 let mut trace=[None;5];
 let mut meta=vec![];
 for (i,&(a,b,c)) in t.iter().enumerate(){
  let r=if c==a{Some((b,1i128))}else if c==b{Some((a,-1i128))}else{None};
  if let Some((k,s))=r{if trace[k].is_none(){trace[k]=Some((i,s));}}
  meta.push(r);
 }
 let tracerows:Vec<_>=trace.iter().map(|v|v.unwrap().0).collect();
 let bases:Vec<_>=(0..n).filter(|i|!tracerows.contains(i)).collect();
 let mut old=vec![None;n];for (k,&i) in bases.iter().enumerate(){old[i]=Some(k);}
 let nt=bases.len();assert_eq!(nt,45);
 let m=10*nt;
 let idxl=|x|l.binary_search(&x).unwrap();
 let idxt=|x|t.binary_search(&x).unwrap();
 let mut matrix=vec![M::<usize,i128>::new();m];
 let lw:Vec<_>=l.iter().map(|&(a,b)|plus(wt(a),wt(b))).collect();
 let tw:Vec<_>=bases.iter().map(|&q|{let (a,b,c)=t[q];minus(plus(wt(a),wt(b)),wt(c))}).collect();
 let tensorw=|i|plus(lw[i/nt],tw[i%nt]);
 for (li,&u) in l.iter().enumerate(){for (ti,&oi) in bases.iter().enumerate(){
  let oldbasis=std::iter::once((oi,1i128)).chain(meta[oi].map(|(k,s)|{let(p,r)=trace[k].unwrap();(p,-s*r)}));
  for (k,f) in oldbasis{
   let (a,b,h)=t[k];
   for i in 0..5{for j in 0..5{
    for (v,s) in act(u,i,j,true){
     let v=idxl(v);
     for ((c,d),e) in act((a,b),j,i,true){if let Some(w)=old[idxt((c,d,h))]{*matrix[li*nt+ti].entry(v*nt+w).or_default()+=f*i128::from(s*e);}}
     if h==j{if let Some(w)=old[idxt((a,b,i))]{*matrix[li*nt+ti].entry(v*nt+w).or_default()-=f*i128::from(s);}}
    }
   }}
  }
 }}
 for (a,v) in matrix.iter_mut().enumerate(){v.retain(|_,x|*x!=0);for &i in v.keys(){assert_eq!(tensorw(a),tensorw(i));}}
 let eval=[2,0,-4,-3,-6];
 let mut cols=vec![];
 for j in 0..m {
  let mut lst=vec![];
  for i in 0..5{
   let mut v=M::from([(j,1i128)]);
   for (k,&e) in eval.iter().enumerate(){
    if i==k{continue;}
    let mut u=M::new();
    for (a,c) in v{*u.entry(a).or_default()-=e*c;
     for (&b,&s) in &matrix[a]{*u.entry(b).or_default()+=c*s;}
    }
    u.retain(|_,x|*x!=0);v=u;
   }
   let g=v.values().copied().fold(0,gcd).max(1);
   for a in v.values_mut(){*a/=g;}
   // Exact eigenvector witness for the relation operator.
   let mut a=M::<usize,i128>::new();
   for (&i,&x) in &v{for (&k,&c) in &matrix[i]{*a.entry(k).or_default()+=x*c;}}
   for (&k,&x) in &v{*a.entry(k).or_default()-=eval[i]*x;}
   assert!(a.values().all(|x|*x==0));
   lst.push(v);
  }
  cols.push(lst);
 }
 let pv=|u:usize,v:usize|{
  let (a,b)=l[u];let (c,d)=l[v];let i=[a,b,c,d];
  if i.iter().copied().fold(0,|b,i|b|1<<i)!=15{return 0;}
  (-1i128).pow((0..4).flat_map(|j|(j+1..4).map(move |k|(j,k))).filter(|&(j,k)|i[j]>i[k]).count() as u32)
 };
 let pw=[1,1,1,1,0];
 for (num,rels_in,targ) in [
  (1,vec![(0,0),(4,0)],vec![(1,0),(2,0)]),
  (1,vec![(2,0),(4,0)],vec![(0,0),(1,0)]),
  (2,vec![(0,0),(2,1),(4,2)],vec![(0,1),(2,0),(1,0),(1,1)]),
  (1,vec![(0,0),(3,0)],vec![(1,0),(2,0)]),
  (1,vec![(2,0),(3,0)],vec![(0,0),(1,0)]),
  (2,vec![(0,0),(2,1),(3,2)],vec![(0,1),(2,0),(1,0),(1,1)]),
 ]{
  let n=nt*num;
  let cp=|j:usize,c:usize| (j/nt)*n+j%nt+c*nt;
  let mut rels=M::<W,Vec<M<usize,i128>>>::new();
  for (j,all) in cols.iter().enumerate(){
   for &(s,k) in &rels_in {
    if all[s].is_empty(){continue;}
    let cpys=if k==2{vec![0,1]}else{vec![k]};
    let r=cpys.into_iter().flat_map(|k|all[s].iter().map(move |(&a,&x)|(cp(a,k),x))).collect();
    rels.entry(tensorw(j)).or_default().push(r);
   }
  }
  let mut targets=M::<W,Vec<(usize,usize,usize)>>::new();
  for j in 0..m{for &(s,k) in &targ{if !cols[j][s].is_empty(){targets.entry(tensorw(j)).or_default().push((j,s,k));}}}
  let mut hit=None;
  for (fw,ts) in targets{
   let w=plus(pw,fw);
   let mut ks=M::new();let mut fs=M::new();
   for u in 0..10{for v in u+1..10{for x in v+1..10{for k in 0..n{
    if plus(plus(plus(lw[u],lw[v]),lw[x]),tw[k%nt])==w{let j=ks.len();ks.insert(([u,v,x],k),j);}
   }}}}
   for u in 0..10{for j in 0..n{if plus(lw[u],tw[j%nt])==fw{let k=ks.len()+fs.len();fs.insert((u,j),k);}}}
   let nc=fs.len()+ks.len();let mut rows=vec![];
   for r in rels.get(&fw).into_iter().flatten(){let mut y=vec![0;nc];for (&a,&c) in r{y[fs[&(a/n,a%n)]]+=c;}rows.push(y);}
   for u in 0..10{for v in u+1..10{
    let rw=minus(minus(w,lw[u]),lw[v]);
    for r in rels.get(&rw).into_iter().flatten(){
     let mut y=vec![0;nc];
     for (&a,&c) in r{
      let (x,k)=(a/n,a%n);
      if x!=u&&x!=v{
       let mut a=[u,v,x];a.sort();let sg=if u<x&&x<v{-1}else{1};
       y[ks[&(a,k)]]+=sg*c;
      }
      let z=pv(v,x);if z!=0{y[fs[&(u,k)]]+=z*c;}
      let z=pv(u,x);if z!=0{y[fs[&(v,k)]]-=z*c;}
     }
     if y.iter().any(|x|*x!=0){rows.push(y);}
    }
   }}
   let b=Ech::new(&rows,nc);
   for (j,s,k) in ts{
    let mut y=vec![0;nc];
    for (&a,&x) in &cols[j][s]{let q=cp(a,k);y[fs[&(q/n,q%n)]]+=x;}
    if b.contains(y){
     hit=Some((fw,j,s,k,nc,rows.len(),b.p.len()));break;
    }
   }
   if hit.is_some(){break;}
  }
  println!("pure Tprime {rels_in:?} force guaranteed {targ:?}: {hit:?}");
 }
}
struct Ech{p:M<usize,Vec<i128>>}
impl Ech{
 fn new(rows:&[Vec<i128>],_:usize)->Self{
  let mut s=Self{p:M::new()};
  for r in rows{let a=s.reduce(r.clone());if let Some(i)=a.iter().position(|x|*x!=0){s.p.insert(i,a);}}
  s
 }
 fn reduce(&self,mut a:Vec<i128>)->Vec<i128>{
  for (&i,b) in &self.p{
   let c=a[i];if c==0{continue;}
   let g=gcd(c,b[i]);let p=b[i]/g;let q=c/g;
   for (v,w) in a.iter_mut().zip(b){*v=p* *v-q*w;}
   let s=a.iter().copied().fold(0,gcd).max(1);for x in &mut a{*x/=s;}
  }a
 }
 fn contains(&self,a:Vec<i128>)->bool{self.reduce(a).iter().all(|x|*x==0)}
}
fn main(){run();}
