use std::collections::BTreeMap as M;
type W=[i32;3];
fn wt(i:usize)->W{std::array::from_fn(|j|if i>>j&1==1{1}else{-1})}
fn plus(a:W,b:W)->W{std::array::from_fn(|j|a[j]+b[j])}
fn mult(t:W,a:&M<W,i64>)->i64{
 let r=[5,3,1];let mut n=0;
 for p in [[0,1,2],[1,2,0],[2,0,1],[1,0,2],[0,2,1],[2,1,0]]{
  let sp=if p[1]==(p[0]+1)%3{1}else{-1};
  for m in 0..8{
   let s=wt(m);let u=std::array::from_fn(|j|t[j]+r[j]-s[j]*r[p[j]]);
   n+=i64::from(sp*s.iter().product::<i32>())*a.get(&u).copied().unwrap_or(0);
  }
 } n
}
fn main(){
 let mut a=M::new();
 for mask in 0..256u32{
  if mask.count_ones()!=5{continue;}
  let z=(0..8).filter(|&i|mask>>i&1!=0).map(wt).fold([0;3],plus);
  for i in 0..8 {for j in i..8{for k in j..8{
   *a.entry(plus(z,plus(wt(i),plus(wt(j),wt(k))))).or_insert(0)+=1;
  }}}
 }
 assert_eq!(a.values().sum::<i64>(),6720);
 println!("new length-five Spin7 target 442 multiplicity {}",mult([4,4,2],&a));
}
