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
  let (a,b)=l[u];let(c,d)=l[v];let i=[a,b,c,d];
  if i.iter().copied().fold(0,|b,i|b|1<<i)!=15{return 0;}
  (-1i128).pow((0..4).flat_map(|j|(j+1..4).map(move|k|(j,k))).filter(|&(j,k)|i[j]>i[k]).count() as u32)
 };
 let pw=[1,1,1,1,0];
 let nt=45*2;
 let tweight=|j:usize|tw[j%45];
 let embed=|k:usize,j:usize|(j/45)*nt+j%45+k*45;
 let mut weights=M::new();
 for (j,all) in cols.iter().enumerate(){
  for (slot,copy) in [(0,1),(2,0)]{
   let v=&all[slot];
   if !v.is_empty(){weights.entry(tensorw(j)).or_insert_with(Vec::new).push((j,slot,copy));}
  }
 }
 let mut rels=M::new();
 for (j,all) in cols.iter().enumerate(){
  for (slot,cp) in [(0,&[0][..]),(2,&[1][..]),(1,&[0,1][..])]{
   let v=&all[slot];
   if v.is_empty(){continue;}
   let mut r=vec![];
   for &c in cp{r.extend(v.iter().map(|(&j,&x)|(embed(c,j),x)));}
   rels.entry(tensorw(j)).or_insert_with(Vec::new).push(r);
  }
 }
 fn can_sort3(mut w:[usize;3])->Option<([usize;3],i128)>{
  if w[0]==w[1]||w[0]==w[2]||w[1]==w[2]{return None;}
  let mut s=1;for i in 0..3{for j in i+1..3{if w[i]>w[j]{s=-s;w.swap(i,j);}}}Some((w,s))
 }
 let mut tally=0;
 for (fw,targets) in weights{
  if fw!=[-1,0,0,2,2]{continue;}
  let w=plus(fw,pw);
  let mut ks=M::new();
  for u in 0..10{for v in u+1..10{for x in v+1..10{for k in 0..nt{
   if plus(plus(plus(lw[u],lw[v]),lw[x]),tweight(k))==w{let n=ks.len();ks.insert(([u,v,x],k),n);}
  }}}}
  let mut fs=M::new();
  for u in 0..10{for k in 0..nt{
   if plus(lw[u],tweight(k))==fw{let n=fs.len()+ks.len();fs.insert((u,k),n);}
  }}
  let nc=fs.len()+ks.len();
  let mut rows=Vec::new();
  for r in rels.get(&fw).into_iter().flatten(){
   let mut row=vec![0;nc];for &(u,c) in r{row[fs[&(u/nt,u%nt)]]+=c;}
   rows.push(row);
  }
  for u in 0..10{for v in u+1..10{
   let rw=minus(minus(w,lw[u]),lw[v]);
   for r in rels.get(&rw).into_iter().flatten(){
    let mut row=vec![0;nc];
    for &(a,c) in r{
     let (x,k)=(a/nt,a%nt);
     if let Some((i,s))=can_sort3([u,v,x]){row[ks[&(i,k)]]+=s*c;}
     let p=pv(v,x);if p!=0{row[fs[&(u,k)]]+=p*c;}
     let p=pv(u,x);if p!=0{row[fs[&(v,k)]]-=p*c;}
    }
    if row.iter().any(|&x|x!=0){rows.push(row);}
   }
  }}
  let n=exact(rows.clone(),nc).1;
  for (j,slot,copy) in targets{
   if (j,slot,copy)!=(445,0,1){continue;}
   let mut r=vec![0;nc];
   for (&a,&c) in &cols[j][slot]{
    let a=embed(copy,a);r[fs[&(a/nt,a%nt)]]+=c;
   }
   let mut tmp=rows.clone();tmp.push(r.clone());
   if exact(tmp,nc).1==n{
    println!("forced zero target slot {slot} copy {copy} tensor index {j}, f-weight {fw:?}, columns {nc}, rhs rank {n}");
    verify_comb(&rows,&r);
    return;
   }
  }
  tally+=1;
 }
 println!("no forced exclusive target in {tally} weights");
}
fn verify_comb(rows:&[Vec<i128>],goal:&[i128]){
 let n=goal.len();let m=rows.len();
 let mut piv=M::<usize,Vec<i128>>::new();
 for (i,r) in rows.iter().chain([&goal.to_vec()]).enumerate(){
  let mut a=r.clone();a.resize(n+m+1,0);a[n+i]=1;
  for (&j,v) in &piv{
   if a[j]==0{continue;}
   let d=gcd(v[j],a[j]);let (p,q)=(v[j]/d,a[j]/d);
   for k in 0..a.len(){a[k]=p*a[k]-q*v[k];}
   let d=a.iter().copied().fold(0,gcd).max(1);
   for x in &mut a{*x/=d;}
  }
  if i<m{
   if let Some(j)=a[..n].iter().position(|&x|x!=0){piv.insert(j,a);}
  }else{
   assert!(a[..n].iter().all(|&x|x==0));
   let s=-a[n+m];assert_ne!(s,0);
   let mut terms=vec![];
   for (j,&x) in a[n..n+m].iter().enumerate(){if x!=0{terms.push((j,x));}}
   for i in 0..n{assert_eq!(terms.iter().map(|&(j,x)|x*rows[j][i]).sum::<i128>(),s*goal[i]);}
   println!("literal rows {m}; signed identity: {s} * target = {terms:?}; all {n} columns checked");
  }
 }
}
fn main(){run();}
