type M=[[i128;2];2];
const Z:M=[[0;2];2];const I:M=[[1,0],[0,1]];
fn m(f:impl Fn(usize,usize)->i128)->M{std::array::from_fn(|i|std::array::from_fn(|j|f(i,j)))}
fn add(a:M,b:M)->M{m(|i,j|a[i][j]+b[i][j])}
fn scale(a:M,s:i128)->M{m(|i,j|s*a[i][j])}
fn mul(a:M,b:M)->M{m(|i,j|(0..2).map(|k|a[i][k]*b[k][j]).sum())}
fn main(){
 let mut count=0;
 for t in -3..=3i128 {for b in -2..=2i128 {for e in -2..=2i128{
  let a=[1,9,47,t,-3*b,11-e,285];
  let t3=[[0,b],[e,0]];let t4=[[4,e],[0,-4]];let t5=[[0,-5],[2,0]];let t6=[[e,b+1],[3,-e]];
  let tt=[Z,Z,Z,t3,t4,t5,t6];
  let aa:[M;7]=std::array::from_fn(|j|add(scale(I,a[j]),tt[j]));
  let gg=[1,18,2*a[2]+81,7+b,4,e,31];
  let mut mm=[Z;7];mm[0]=I;
  for i in 1..7{for j in 1..=i{mm[i]=add(mm[i],scale(mul(aa[j],mm[i-j]),-1));}}
  let v=(0..7).fold(aa[6],|r,j|add(r,scale(mm[6-j],-gg[j])));
  let d=|i:usize|(0..=i).map(|j|a[j]*a[i-j]).sum::<i128>()-gg[i];
  let scalar=d(6)-9*d(5)+(81-a[2])*d(4)+(-729+18*a[2]-a[3])*d(3);
  let rr=add(add(scale(I,scalar),scale(t6,2)), add(scale(t3,gg[3]-18*a[2]-2*a[3]),scale(mul(t3,t3),-1)));
  assert_eq!(v,rr);
  if mul(t3,t3)!=Z{assert_ne!(v,add(rr,scale(mul(t3,t3),2)));} // K² sign mutation
  count+=1;
 }}}
 println!("PASS {count} exact noncommuting truncated-series controls; m6 doubled, g3-through-g6 lower terms reconciled; sign-flipped K² rejected");
}
