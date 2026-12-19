use std::collections::BTreeMap as M;
fn gcd(mut x:i128,mut y:i128)->i128{while y!=0{(x,y)=(y,x%y)}x.abs()}
fn bin(n:usize,k:usize)->i128{if k>n{return 0}(1..=k).fold(1,|a,b|a*(n+1-b)as i128/b as i128)}
fn dim(l:&[i64])->i128{
 let n=l.len();let r:Vec<i64>=(0..n).map(|i|(2*(n-i)-1)as i64).collect();let a:Vec<i64>=l.iter().zip(&r).map(|(x,y)|x+y).collect();
 let (mut p,mut q)=(1i128,1i128);let mut extend=|x:i64,y:i64|{
  let mut x=x as i128;let mut y=y as i128;let d=gcd(x,y);x/=d;y/=d;
  let d=gcd(x,q);x/=d;q/=d;let d=gcd(y,p);y/=d;p/=d;p*=x;q*=y;
 };
 for i in 0..n{extend(a[i],r[i]);for j in i+1..n{extend(a[i]*a[i]-a[j]*a[j],r[i]*r[i]-r[j]*r[j]);}}
 assert_eq!(q,1);p
}
fn tensor(beta:[i64;4],k:usize)->M<[i64;4],i64>{
 let e:Vec<[i64;4]>=[[-2,0,0,0],[0,-2,0,0],[0,0,-2,0],[0,0,0,-2],[0;4],[2,0,0,0],[0,2,0,0],[0,0,2,0],[0,0,0,2]].into();
 let rho=[7,5,3,1];let mut t=M::new();
 for m in 0..512u16{if m.count_ones()as usize!=k{continue}
  let w:[i64;4]=std::array::from_fn(|i|beta[i]+rho[i]+e.iter().enumerate().filter(|(j,_)|m>>j&1==1).map(|(_,v)|v[i]).sum::<i64>());
  if w.contains(&0)||(0..4).any(|i|(i+1..4).any(|j|w[i].abs()==w[j].abs())){continue}
  let sign=(w.iter().filter(|&&x|x<0).count()+(0..4).map(|i|(i+1..4).filter(|&j|w[i].abs()<w[j].abs()).count()).sum::<usize>())%2;
  let mut u=w.map(i64::abs);u.sort_unstable_by_key(|x|-x);
  let mu=std::array::from_fn(|j|u[j]-rho[j]);assert!(mu.windows(2).all(|w|w[0]>=w[1])&&mu[3]>=0);
  *t.entry(mu).or_insert(0)+=if sign==0{1}else{-1};
 }
 t.retain(|_,n|*n!=0);assert!(t.values().all(|&x|x>0));
 assert_eq!(t.iter().map(|(mu,&x)|dim(mu)*x as i128).sum::<i128>(),dim(&beta)*bin(9,k));t
}
fn cas4(l:&[i64;5])->i64 {l.iter().enumerate().map(|(i,x)|x*(x+2*(9-2*i as i64))).sum()}
fn vector_tensor(beta:[i64;5])->M<[i64;5],i64>{
 let rho=[9,7,5,3,1];
 let mut out=M::new();
 let weights=std::iter::once([0;5]).chain((0..5).flat_map(|i|[-2,2].map(move |x|std::array::from_fn(|j|if i==j{x}else{0}))));
 for e in weights{
  let w:[i64;5]=std::array::from_fn(|i|beta[i]+rho[i]+e[i]);
  if w.contains(&0)||(0..5).any(|i|(i+1..5).any(|j|w[i].abs()==w[j].abs())){continue}
  let sign=(w.iter().filter(|&&x|x<0).count()+(0..5).map(|i|(i+1..5).filter(|&j|w[i].abs()<w[j].abs()).count()).sum::<usize>())%2;
  let mut v=w.map(i64::abs);v.sort_unstable_by_key(|x|-x);
  *out.entry(std::array::from_fn(|i|v[i]-rho[i])).or_insert(0)+=if sign==0{1}else{-1};
 }
 out.retain(|_,v|*v!=0);
 out
}
fn main(){
 let ord=[[0;5],[4,0,0,0,0],[2,2,2,0,0],[3,1,1,1,1],[1;5]];
 assert_eq!(ord.iter().map(|a|dim(a)).sum::<i128>(),583);
 let mut seen=M::new();let mut sum=0;
 println!(r#"{{"schema":"p05-vertex-kernel-union-and-casimir-v1","representations":"doubled B5 highest weights","ordinary_583":{:?},"towers":["#,ord);
 for (j,(t,a,e)) in [("44",10,[4,0,0,0]),("128",11,[3,1,1,1]),("84",10,[2,2,2,0])].into_iter().enumerate(){
  if j>0{print!(",");}
  let head=[a,e[0],e[1],e[2],e[3]];let top=[a+2,e[0],e[1],e[2],e[3]];
  let mut weights:Vec<_>=tensor(e,1).into_iter().map(|(v,m)|{assert_eq!(m,1);[a,v[0],v[1],v[2],v[3]]}).collect();
  weights.push([a-2,e[0],e[1],e[2],e[3]]);weights.sort_unstable();
  let full=vector_tensor(head);
  let from_syzygies:M<_,_>=weights.iter().copied().chain([top]).map(|w|(w,1)).collect();
  assert_eq!(full,from_syzygies);
  let factor=cas4(&top);let mut spectrum=M::from([(factor,top)]);let n=weights.iter().map(|a|dim(a)).sum::<i128>();
  assert_eq!(n+dim(&top),11*dim(&head));sum+=n;
  print!(r#"{{"tower":"{t}","generator":{:?},"cartan_top":[{:?},{factor}],"linear_relations":["#,head,top);
  for (i,w) in weights.into_iter().enumerate(){
   if i>0{print!(",");}let c=cas4(&w);assert!(!ord.contains(&w));assert!(seen.insert(w,t).is_none());
   assert!(spectrum.insert(c,w).is_none(),"within-tower Casimir collision");
   let d=dim(&w);print!("[{:?},{d},{c}]",w);
  }
  print!("]}}");
 }
 assert_eq!(seen.len(),13);assert_eq!(sum,6128529);
 println!(r#"],"casimir_scale":4,"distinct_relations":{},"upper_dimension":{sum},"physical_reads":0}}"#,seen.len());
}
