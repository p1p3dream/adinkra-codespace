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
 let p_val=|u:usize,v:usize|{
  let (a,b)=l[u];let(c,d)=l[v];let i=[a,b,c,d];
  if i.iter().copied().fold(0,|b,i|b|1<<i)!=15{return 0;}
  (-1i128).pow((0..4).flat_map(|j|(j+1..4).map(move|k|(j,k))).filter(|&(j,k)|i[j]>i[k]).count() as u32)
 };
 let pw=[1,1,1,1,0];
 for absent in 1usize..32{
  let mut found=None;
  for f in 0..nt{
   let w=plus(pw,tw[f]);
   let mut keys=M::new();
   for u in 0..10{for v in u+1..10{for k in 0..nt{
    if plus(plus(lw[u],lw[v]),tw[k])==w{let n=keys.len();keys.insert((u,v,k),n);}
   }}}
   let mut rows=vec![];
   for (j,all) in cols.iter().enumerate(){
    for (s,vec) in all.iter().enumerate(){
     if absent>>s&1==0||vec.is_empty(){continue;}
     for u in 0..10{
      if plus(lw[u],tensorw(j))!=w{continue;}
      let mut r=vec![0;keys.len()+1];
      for (&a,&c) in vec{
       let(v,k)=(a/nt,a%nt);
       if u!=v{let (k,sg)=if u<v{((u,v,k),1)}else{((v,u,k),-1)};r[keys[&k]]+=sg*c;}
       if k==f{r[keys.len()]+=p_val(u,v)*c;}
      }
      if r.iter().any(|&x|x!=0){rows.push(r);}
     }
    }
   }
   let (a,b)=exact(rows,keys.len()+1);
   if a!=b{found=Some((t[bases[f]],w,keys.len(),a,b));break;}
  }
  println!("Tprime mask {absent:05b}, exact top defect {found:?}");
 }
}
fn main(){run();}
