use std::collections::BTreeMap;
type V=[i32;5];
fn dim(v:V,b:bool)->i128{
 let r=if b{[9,7,5,3,1]}else{[8,6,4,2,0]};
 let mut a=1i128;let mut d=1i128;
 for i in 0..5{if b{a*=i128::from(v[i]+r[i]);d*=i128::from(r[i]);}
  for j in i+1..5{let x=v[i]+r[i];let y=v[j]+r[j];
   a*=i128::from(x*x-y*y);d*=i128::from(r[i]*r[i]-r[j]*r[j]);
  }}
 assert_eq!(a%d,0);a/d
}
fn permutations(x:&mut [usize;5],i:usize,z:&mut Vec<([usize;5],i64)>){
 if i==5{let n=(0..5).flat_map(|i|(i+1..5).map(move|j|(i,j))).filter(|&(i,j)|x[i]>x[j]).count();z.push((*x,if n%2==0{1}else{-1}));return;}
 for j in i..5{x.swap(i,j);permutations(x,i+1,z);x.swap(i,j);}
}
fn fock(par:u32)->Vec<BTreeMap<V,i64>>{
 let w=(0u32..32).filter(|i|i.count_ones()%2==par).map(|i|std::array::from_fn(|j|if i>>j&1==0{1}else{-1})).collect::<Vec<V>>();
 let mut f=vec![BTreeMap::new();17];f[0].insert([0;5],1);
 for i in 0..16 {for j in (0..=i).rev(){
  let c=f[j].iter().map(|(x,&n)|(std::array::from_fn(|k|x[k]+w[i][k]),n)).collect::<Vec<_>>();
  for (x,n) in c{*f[j+1].entry(x).or_default()+=n;}
 }}
 assert_eq!(f.iter().map(|x|x.values().sum::<i64>()).sum::<i64>(),65536);f
}
fn mult(nu:V,lambda:V, f:&[BTreeMap<V,i64>],p:&[([usize;5],i64)])->Vec<i64>{
 let rho=[8,6,4,2,0];let mut a=vec![0;17];
 for (perm,s) in p{for flips in 0u32..32{
  if flips.count_ones()%2!=0{continue;}
  let delta=std::array::from_fn(|i|{
   let n=perm[i];(if flips>>i&1==0{1}else{-1})*(nu[n]+rho[n])-lambda[i]-rho[i]
  });
  for (j,t) in f.iter().enumerate(){a[j]+=s*t.get(&delta).copied().unwrap_or(0);}
 }}
 assert!(a.iter().all(|&x|x>=0));a
}
fn main(){
 let mut perm=vec![];permutations(&mut [0,1,2,3,4],0,&mut perm);assert_eq!(perm.len(),120);
 let cases=[
  ("330",[2,2,2,2,0],vec![[2,2,2,2,0],[2,2,2,0,0]]),
  ("1144",[4,4,0,0,0],vec![[4,4,0,0,0],[4,2,0,0,0],[4,0,0,0,0]]),
  ("1408",[3,3,1,1,1],vec![[3,3,1,1,1],[3,3,1,1,-1],[3,1,1,1,1],[3,1,1,1,-1]])];
 for (name,b,ts) in cases{
  assert_eq!(dim(b,true),name.parse::<i128>().unwrap());
  assert_eq!(ts.iter().map(|&x|dim(x,false)).sum::<i128>(),dim(b,true));
  let mut totals=[0;2];
  for par in 0..2 {
   let f=fock(par as u32);
   for s in 0..2{let l=[3,3,1,1,if s==0{1}else{-1}];assert_eq!(dim(l,false),560);
    for &n in &ts{let m=mult(n,l,&f,&perm);let sum=m.iter().sum::<i64>();totals[par]+=sum;
     println!("{name} Fock{par}/geom{s} {:?} dim {} sum {sum} grades {:?}",n,dim(n,false),m);}}
  }
  println!("{name} total for Fock+/- {totals:?}");
 }
}
