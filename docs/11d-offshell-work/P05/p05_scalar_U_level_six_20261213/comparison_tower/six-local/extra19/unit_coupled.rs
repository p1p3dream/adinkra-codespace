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
type R=M<usize,i128>;
fn enter(r:&mut R,k:usize,x:i128){*r.entry(k).or_default()+=x;}
fn clean(r:&mut R){r.retain(|_,x|*x!=0);}
const LSIZE:usize=10;
struct S { nt:usize, ts:Vec<E>, base:Vec<usize>, tracebasis:Vec<(usize,i128)>, trace_meta:Vec<Option<(usize,i128)>>,
 old:Vec<Option<usize>>, tw:Vec<W>, cols:Vec<Vec<R>>, sk:bool }
fn generator(a:R, g:usize,l:&[L],s:&S)->R {
 let mut out=R::new();let idxl=|v|l.binary_search(&v).unwrap();
 let idxt=|v|s.ts.binary_search(&v).unwrap();
 for (j,c) in a{
  let (u,k)=(j/s.nt,j%s.nt);
  for (v,x) in act(l[u],g+1,g,true){enter(&mut out,idxl(v)*s.nt+k,c*i128::from(x));}
  let oi=s.base[k];
  for (k,x) in std::iter::once((oi,1i128)).chain(s.trace_meta[oi].map(|(n,d)|{
   let (p,r)=s.tracebasis[n];(p,-d*r)
  })){
   let (a,b,h)=s.ts[k];
   for ((a,b),y) in act((a,b),g+1,g,s.sk){if let Some(k)=s.old[idxt((a,b,h))]{enter(&mut out,u*s.nt+k,c*x*i128::from(y));}}
   if h==g+1{if let Some(k)=s.old[idxt((a,b,g))]{enter(&mut out,u*s.nt+k,-c*x);}}
  }
 }
 clean(&mut out);out
}
fn spec(sk:bool,l:&[L],lw:&[W])->S{
 let ts:Vec<E>=(0..5).flat_map(|a|(a+usize::from(sk)..5).flat_map(move|b|(0..5).map(move|c|(a,b,c)))).collect();
 let n=ts.len();let mut piv=[None;5];let mut meta=vec![];
 for (j,&(a,b,c)) in ts.iter().enumerate(){
  let r:Option<(usize,i128)>=if a==b&&b==c{Some((a,2))}else if c==a{Some((b,1))}else if c==b{Some((a,if sk{-1}else{1}))}else{None};
  if let Some((i,s))=r{if s.abs()==1&&piv[i].is_none(){piv[i]=Some((j,s));}}meta.push(r);
 }
 let tracebasis:Vec<_>=piv.into_iter().map(|p|p.unwrap()).collect();
 let base:Vec<_>=(0..n).filter(|j|!tracebasis.iter().any(|p|p.0==*j)).collect();
 let nt=base.len();let mut old=vec![None;n];for (j,&i) in base.iter().enumerate(){old[i]=Some(j);}
 let tw:Vec<_>=base.iter().map(|&i|{let(a,b,c)=ts[i];minus(plus(wt(a),wt(b)),wt(c))}).collect();
 let m=10*nt;let idxl=|v|l.binary_search(&v).unwrap();let idxt=|v|ts.binary_search(&v).unwrap();
 let mut matrix=vec![R::new();m];
 for (u,&m0) in l.iter().enumerate(){for (k,&oi) in base.iter().enumerate(){
  for (x,f) in std::iter::once((oi,1i128)).chain(meta[oi].map(|(n,d)|{let (p,r)=tracebasis[n];(p,-d*r)})){
   let (a,b,h)=ts[x];
   for i in 0..5{for j in 0..5{for (v,s) in act(m0,i,j,true){
    let v=idxl(v);
    for ((c,d),e) in act((a,b),j,i,sk){if let Some(w)=old[idxt((c,d,h))]{enter(&mut matrix[u*nt+k],v*nt+w,f*i128::from(s*e));}}
    if h==j{if let Some(w)=old[idxt((a,b,i))]{enter(&mut matrix[u*nt+k],v*nt+w,-f*i128::from(s));}}
   }}}
  }
 }}
 for (a,v) in matrix.iter_mut().enumerate(){clean(v);for &j in v.keys(){assert_eq!(plus(lw[a/nt],tw[a%nt]),plus(lw[j/nt],tw[j%nt]));}}
 let eval:&[i128]=if sk{&[2,0,-4,-3,-6]}else{&[2,-2,-5]};
 let mut cols=vec![];
 for j in 0..m{
  let mut per=vec![];
  for (i,&e) in eval.iter().enumerate(){
   let mut v=M::from([(j,1i128)]);
   for (k,&x) in eval.iter().enumerate(){if k==i{continue;}
    let mut u=R::new();
    for (a,c) in v{
     enter(&mut u,a,-x*c);for (&b,&s) in &matrix[a]{enter(&mut u,b,c*s);}
    }
    clean(&mut u);v=u;
   }
   let g=v.values().copied().fold(0,gcd).max(1);for x in v.values_mut(){*x/=g;}
   let mut r=R::new();
   for (&a,&c) in &v{enter(&mut r,a,-e*c);for (&b,&s) in &matrix[a]{enter(&mut r,b,c*s);}}
   assert!(r.values().all(|&x|x==0));
   per.push(v);
  }
  cols.push(per);
 }
 S{nt,ts,base,tracebasis,trace_meta:meta,old,tw,cols,sk}
}
fn assoc(a:&S,b:&S,l:&[L],lw:&[W])->Vec<(R,R)>{
 let w=[2,1,1,0,-1];
 let get=|s:&S|{
  let (j,v)=s.cols.iter().enumerate().find_map(|(j,r)|
   (plus(lw[j/s.nt],s.tw[j%s.nt])==w&&!r[1].is_empty()).then_some((j,&r[1]))).unwrap();
  println!("175 highest generating slot index {j} spectator {}",s.sk);v.clone()
 };
 let start=(get(a),get(b));
 let mut q=std::collections::VecDeque::from([start]);
 let mut bank=vec![];
 let mut ps=M::<usize,R>::new();
 while let Some((u,v))=q.pop_front(){
  let mut row:R=u.iter().filter_map(|(&k,&x)|(x.rem_euclid(P as i128)!=0).then_some((k,x.rem_euclid(P as i128)))).collect();
  while let Some((&j,&x))=row.first_key_value(){
   if let Some(r)=ps.get(&j){
    let c=r[&j];
    row.values_mut().for_each(|v|*v=*v*c%(P as i128));
    for (&a,&b) in r{let v=row.entry(a).or_default();*v=(*v-x*b).rem_euclid(P as i128);}
    clean(&mut row);
   }else{
    ps.insert(j,row);
    let w=|u:&R,s:&S|{let k=*u.first_key_value().unwrap().0;let w=plus(lw[k/s.nt],s.tw[k%s.nt]);for &k in u.keys(){assert_eq!(plus(lw[k/s.nt],s.tw[k%s.nt]),w);}w};
    assert_eq!(w(&u,a),w(&v,b));
    bank.push((u.clone(),v.clone()));
    for i in 0..4{
     let mut x=generator(u.clone(),i,l,a);let mut y=generator(v.clone(),i,l,b);
     if x.is_empty(){assert!(y.is_empty());continue;}
     let d=x.values().chain(y.values()).copied().fold(0,gcd).max(1);
     for a in x.values_mut().chain(y.values_mut()){*a/=d;}
     q.push_back((x,y));
    }
    break;
   }
  }
 }
 assert_eq!(bank.len(),175);
 bank
}
fn sort3(mut x:[usize;3])->Option<([usize;3],i128)>{
 if x[0]==x[1]||x[1]==x[2]||x[0]==x[2]{return None;}
 let mut s=1;for i in 0..3{for j in i+1..3{if x[i]>x[j]{x.swap(i,j);s=-s;}}}Some((x,s))
}
struct Ech{p:M<usize,Vec<i128>>}
impl Ech{
 fn new()->Self{Self{p:M::new()}}
 fn reduce(&self,mut a:Vec<i128>)->Vec<i128>{
  for (&i,b) in &self.p{
   let c=a[i];if c==0{continue;}
   let g=gcd(c,b[i]);let p=b[i]/g;let q=c/g;
   for (v,w) in a.iter_mut().zip(b){*v=p* *v-q*w;}
   let s=a.iter().copied().fold(0,gcd).max(1);for x in &mut a{*x/=s;}
  }a
 }
 fn put(&mut self,a:Vec<i128>){
  let b=self.reduce(a);
  if let Some(i)=b.iter().position(|x|*x!=0){self.p.insert(i,b);}
 }
}
fn sub35(a:&S,l:&[L],lw:&[W])->Vec<R>{
 let w=[3,0,0,0,0];
 let start=a.cols.iter().enumerate().find_map(|(j,x)|
 (plus(lw[j/a.nt],a.tw[j%a.nt])==w&&!x[1].is_empty()).then_some(x[1].clone())).unwrap();
 let mut q=std::collections::VecDeque::from([start]);
 let mut out=vec![];let mut p=Ech::new();
 while let Some(u)=q.pop_front(){
  let mut v=vec![0;a.cols.len()];for (&j,&x) in &u{v[j]=x;}
  let n=p.p.len();p.put(v);if p.p.len()==n{continue;}
  out.push(u.clone());
  for i in 0..4{
   let x=generator(u.clone(),i,l,a);
   if !x.is_empty(){q.push_back(x);}
  }
 }
 assert_eq!(out.len(),35);out
}
fn test(mode:usize,case:usize,a:&S,b:&S,l:&[L],lw:&[W],bank:&[(R,R)],a35:&[R]){
 let copies=if case==2{2}else{1};
 let mut tw=a.tw.clone();for _ in 0..copies{tw.extend(&b.tw);}
 let nt=tw.len();
 let mut rels=M::<W,Vec<R>>::new();
 let mut targets=M::<W,Vec<R>>::new();
 let key=|j:usize|plus(lw[j/nt],tw[j%nt]);
 let ea=|j:usize|(j/a.nt)*nt+j%a.nt;
 let eb=|j:usize,c| (j/b.nt)*nt+a.nt+c*b.nt+j%b.nt;
 let mut put=|u:R|{if u.is_empty(){return;}let w=key(*u.first_key_value().unwrap().0);assert!(u.keys().all(|&j|key(j)==w));rels.entry(w).or_default().push(u);};
 if mode&1!=0{for u in &a.cols{put(u[0].iter().map(|(&j,&x)|(ea(j),x)).collect());}}
 if mode&2!=0{for u in a35{put(u.iter().map(|(&j,&x)|(ea(j),x)).collect());}}
 for r in &b.cols{
  let ks=if case==2{vec![(0,0),(2,1)]}else{vec![(2*case,0)]};
  for (i,c) in ks{put(r[i].iter().map(|(&j,&x)|(eb(j,c),x)).collect());}
 }
 for (x,y) in bank{
  let mut z:R=x.iter().map(|(&j,&x)|(ea(j),x)).collect();
  for c in 0..copies{for (&j,&x) in y{enter(&mut z,eb(j,c),x);}}
  put(z);
 }
 unit(mode,case,lw,&tw,l,&rels);
 return;
 #[allow(unreachable_code)]
 {
 let mut must=|u:R|{if u.is_empty(){return;}let w=key(*u.first_key_value().unwrap().0);assert!(u.keys().all(|&j|key(j)==w));targets.entry(w).or_default().push(u);};
 // Shared 175 alone: pure B injection is proved for both lines and arbitrary combinations.
 for r in &b.cols{
  for c in 0..copies{must(r[1].iter().map(|(&j,&x)|(eb(j,c),x)).collect());}
  for (i,c) in if case==2{vec![(2,0),(0,1)]}else{vec![(2*(1-case),0)]}{
   must(r[i].iter().map(|(&j,&x)|(eb(j,c),x)).collect());
  }
 }
 if mode&1!=0{
  for u in &a.cols{must(u[2].iter().map(|(&j,&x)|(ea(j),x)).collect());}
 }
 let p=|u:usize,v:usize|{
  let (a,b)=l[u];let (c,d)=l[v];let i=[a,b,c,d];
  if i.iter().copied().fold(0,|b,i|b|1<<i)!=15{return 0;}
  (-1i128).pow((0..4).flat_map(|j|(j+1..4).map(move |k|(j,k))).filter(|&(j,k)|i[j]>i[k]).count() as u32)
 };
 let pw=[1,1,1,1,0];
 for f in 0..nt{
  let w=plus(pw,tw[f]);
  let mut ks=M::new();
  for u in 0..10{for v in u+1..10{for k in 0..nt{if plus(plus(lw[u],lw[v]),tw[k])==w{let n=ks.len();ks.insert((u,v,k),n);}}}}
  let n=ks.len()+1;let mut rows=vec![];
  for u in 0..10{
   for z in rels.get(&minus(w,lw[u])).into_iter().flatten(){
    let mut r=vec![0;n];
    for (&j,&c) in z{
     let (v,k)=(j/nt,j%nt);
     if u<v{r[ks[&(u,v,k)]]+=c;}else if u>v{r[ks[&(v,u,k)]]-=c;}
     if k==f{r[n-1]+=p(u,v)*c;}
    }
    if r.iter().any(|&x|x!=0){rows.push(r);}
   }
  }
  let (x,y)=exact(rows,n);
  if x!=y{println!("mode {mode} case {case}: mixed top defect at functional {f} weight {w:?}, columns {n}, ranks {x}/{y}");return;}
 }
 for (fw,targets) in targets{
  let w=plus(fw,pw);
  let mut ks=M::new();let mut fs=M::new();
  for u in 0..10{for v in u+1..10{for x in v+1..10{for k in 0..nt{
   if plus(plus(plus(lw[u],lw[v]),lw[x]),tw[k])==w{let n=ks.len();ks.insert(([u,v,x],k),n);}
  }}}}
  for u in 0..10{for k in 0..nt{if plus(lw[u],tw[k])==fw{let n=ks.len()+fs.len();fs.insert((u,k),n);}}}
  let nc=fs.len()+ks.len();let mut rows=Ech::new();
  for r in rels.get(&fw).into_iter().flatten(){
   let mut y=vec![0;nc];for (&a,&x) in r{y[fs[&(a/nt,a%nt)]]+=x;}rows.put(y);
  }
  for u in 0..10{for v in u+1..10{
   let rw=minus(minus(w,lw[u]),lw[v]);
   for r in rels.get(&rw).into_iter().flatten(){
    let mut y=vec![0;nc];
    for (&a,&c) in r{
     let (x,k)=(a/nt,a%nt);
     if let Some((w,sg))=sort3([u,v,x]){y[ks[&(w,k)]]+=sg*c;}
     let z=p(v,x);if z!=0{y[fs[&(u,k)]]+=z*c;}
     let z=p(u,x);if z!=0{y[fs[&(v,k)]]-=z*c;}
    }
    if y.iter().any(|&x|x!=0){rows.put(y);}
   }
  }}
  let n=rows.p.len();
  let mut expected=Ech::new();
  for r in targets{
   let mut y=vec![0;nc];for (a,x) in r{y[fs[&(a/nt,a%nt)]]+=x;}
   expected.put(y.clone());rows.put(y);
  }
  if rows.p.len()-n<expected.p.len(){
   println!("mode {mode} case {case}: guaranteed image deficit f-weight {fw:?}, columns {nc}, literal rowrank {n}, expected target dimension {}, remaining {}",expected.p.len(),rows.p.len()-n);return;
  }
 }
 println!("mode {mode} case {case}: no defect on tested guaranteed images");
 }
}
fn unit(mode:usize,case:usize,lw:&[W],tw:&[W],l:&[L],rels:&M<W,Vec<R>>){
 let nt=tw.len();let u0=l.binary_search(&(0,1)).unwrap();let u1=l.binary_search(&(2,3)).unwrap();
 let diff=minus(lw[u0],lw[u1]);assert_eq!(diff,[1,1,-1,-1,0]);
 let coarse=|w:W| -> W {std::array::from_fn(|j|w[j]-diff[j]*w[0])};
 let mut blocks=M::<W,Vec<usize>>::new();
 for (u,&w) in lw.iter().enumerate(){
  for(k,&z)in tw.iter().enumerate(){blocks.entry(coarse(plus(w,z))).or_default().push(u*nt+k);}
 }
 let m=10*nt;let mut idx=vec![0;m];for L in blocks.values(){for (i,&j) in L.iter().enumerate(){idx[j]=i;}}
 let mut rr=M::<W,Vec<&R>>::new();
 for (&w,v) in rels{rr.entry(coarse(w)).or_default().extend(v.iter());}
 let mut qq=M::<W,Vec<usize>>::new();
 for (k,&w) in tw.iter().enumerate(){qq.entry(coarse(plus(lw[u0],w))).or_default().push(k);}
 let mut def=0;let mut rb=0;
 for (w,cs) in blocks{
  let mut p=Ech::new();
  for r in rr.get(&w).into_iter().flatten(){
   let mut v=vec![0;cs.len()];for (&j,&x) in *r{v[idx[j]]+=x;}p.put(v);
  }
  let a=p.p.len();rb+=a;
  let q=qq.get(&w).into_iter().flatten();
  let n=q.clone().count();for &k in q{
   let mut v=vec![0;cs.len()];v[idx[u0*nt+k]]=1;v[idx[u1*nt+k]]=1;p.put(v);
  }
  if p.p.len()-a<n {def+=n-(p.p.len()-a);println!("unit defect coarse {w:?}, ambient {}, relation rank {a}, unit cols {n} rank gain {}",cs.len(),p.p.len()-a);}
 }
 println!("mode {mode} case {case}, literal relation rank {rb}, exact unit kernel dimension {def}");
}
fn main(){
 let l:Vec<L>=(0..5).flat_map(|a|(a+1..5).map(move|b|(a,b))).collect();
 let lw:Vec<_>=l.iter().map(|&(a,b)|plus(wt(a),wt(b))).collect();
 let a=spec(false,&l,&lw);let b=spec(true,&l,&lw);
 let bank=assoc(&a,&b,&l,&lw);
 let a35=sub35(&a,&l,&lw);
 let mode=std::env::args().nth(1).unwrap().parse::<usize>().unwrap();
 for c in 0..3{test(mode,c,&a,&b,&l,&lw,&bank,&a35);}
}
