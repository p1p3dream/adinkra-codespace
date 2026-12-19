use std::collections::BTreeMap as Map;
type W=[i64;4];
const RHO:W=[7,5,3,1];
fn dim(w:W)->i128{
 let z:W=std::array::from_fn(|i|w[i]+RHO[i]);
 let mut a=1i128;let mut b=1i128;
 for i in 0..4{
  a*=i128::from(z[i]);b*=i128::from(RHO[i]);
  for j in i+1..4{
   a*=i128::from(z[i]*z[i]-z[j]*z[j]);b*=i128::from(RHO[i]*RHO[i]-RHO[j]*RHO[j]);
  }
 }
 assert_eq!(a%b,0);a/b
}
fn main(){
 let ws:[W;16]=std::array::from_fn(|q|std::array::from_fn(|i|if q&(1<<i)==0{1}else{-1}));
 let mut chars:[Map<W,i64>;9]=std::array::from_fn(|_|Map::new());
 for s in 0..(1u32<<16){
  let k=s.count_ones()as usize;if k>8{continue}
  let mut w=[0;4];
  for i in 0..16{if s&(1<<i)!=0{for j in 0..4{w[j]+=ws[i][j];}}}
  *chars[k].entry(w).or_default()+=1;
 }
 let mut orbit=Vec::new();
 for a in 0..4 {for b in 0..4 {for c in 0..4 {for d in 0..4 {
  let p=[a,b,c,d];
  if (0..4).any(|i|(i+1..4).any(|j|p[i]==p[j])){continue}
  let parity=(0..4).map(|i|(i+1..4).filter(|&j|p[i]>p[j]).count()).sum::<usize>();
  for f in 0..16u32{
   let v:W=std::array::from_fn(|i|RHO[p[i]]*if f&(1<<i)==0 {1}else{-1});
   orbit.push((v,if (parity+f.count_ones()as usize)%2==0 {1}else{-1}));
  }
 }}}}
 assert_eq!(orbit.len(),384);
 for (k,ch) in chars.iter().enumerate(){
  let mut rw=Map::<W,i64>::new();
  for (&v,&mult) in ch{
   let u:W=std::array::from_fn(|i|v[i]+RHO[i]);
   if u.contains(&0)||(0..4).any(|i|(i+1..4).any(|j|u[i].abs()==u[j].abs())){continue}
   let flips=u.iter().filter(|&&a|a<0).count()+(0..4).map(|i|(i+1..4).filter(|&j|u[i].abs()<u[j].abs()).count()).sum::<usize>();
   let mut w=u.map(i64::abs);w.sort_unstable_by(|x,y|y.cmp(x));
   for i in 0..4{w[i]-=RHO[i]}
   *rw.entry(w).or_default()+=if flips%2==0{mult}else{-mult};
  }
  rw.retain(|_,m|*m!=0);assert!(rw.values().all(|&m|m>0));
  assert_eq!(rw.iter().map(|(&w,&m)|dim(w)*i128::from(m)).sum::<i128>(),[1,16,120,560,1820,4368,8008,11440,12870][k]);
  let mult=|w:W|orbit.iter().map(|(v,s)|s*ch.get(&std::array::from_fn(|i|w[i]+RHO[i]-v[i])).copied().unwrap_or(0)).sum::<i64>();
  let test=[[0,0,0,0],[4,0,0,0],[8,0,0,0],[12,0,0,0],[16,0,0,0]];
  for w in test.into_iter().chain(rw.keys().copied()){assert_eq!(mult(w),*rw.get(&w).unwrap_or(&0));}
  println!("k={k} (1,44,Sym4_0,Sym6_0,Sym8_0): {:?}; complete (doubled weight,dimension,mult): {:?}",test.map(mult),rw.iter().map(|(&w,&m)|(w,dim(w),m)).collect::<Vec<_>>());
 }
}
