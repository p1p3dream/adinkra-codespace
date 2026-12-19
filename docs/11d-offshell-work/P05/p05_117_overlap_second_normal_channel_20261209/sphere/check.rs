type V=[i64;9];
const Q:V=[1,-2,2,-2,2,-2,2,-2,2];
fn axis(i:usize,n:i64)->V {std::array::from_fn(|j|if i==j{n}else{0})}
fn add(x:V,y:V)->V{std::array::from_fn(|i|x[i]+y[i])}
fn eval(e:[u32;9],v:V)->i64{(0..9).map(|i|v[i].pow(e[i])).product()}
fn test(e:[u32;9]){
 // Global evenization is done in eval through E(v)=f(v)+f(−v), to avoid fractions.
 let even=|v:V|eval(e,v)+eval(e,v.map(|a|-a));
 let c=even([0;9])/2;
 let (mut a,mut b,mut z) = ([0;9],[0;9],0);
 for i in 0..9{
  let f1=even(axis(i,1));let f2=even(axis(i,2));
  let n=f2-4*f1+6*c;let m=16*f1-f2-30*c;
  assert_eq!(n%24,0);assert_eq!(m%24,0);b[i]=n/24;a[i]=m/24;
  z+=(-22/Q[i])*a[i]+(12/(Q[i]*Q[i]))*b[i]; // result scaled by 99
 }
 for i in 0..9{for j in i+1..9{
  let p=even(add(axis(i,1),axis(j,1)))+even(add(axis(i,1),axis(j,-1)));
  assert_eq!(p%4,0);
  let k=p/4-c-a[i]-b[i]-a[j]-b[j];
  z+=(4/(Q[i]*Q[j]))*k;
 }}
 z+=99*c;
 let deg=e.iter().sum::<u32>();
 let positive:Vec<_>=(0..9).filter(|&i|e[i]>0).collect();
 let expected=if e.iter().any(|&a|a%2==1){0}else{match deg{
  0=>99,2=> -22/Q[positive[0]],
  4 if positive.len()==1=>12/Q[positive[0]].pow(2),
  4=>4/(Q[positive[0]]*Q[positive[1]]),_=>unreachable!()
 }};
 assert_eq!(z,expected,"{e:?}");
}
fn run(i:usize,k:u32,e:&mut [u32;9])->usize{
 if i==9{test(*e);return 1}
 let mut n=0;for d in 0..=k{e[i]=d;n+=run(i+1,k-d,e);}n
}
fn main(){let n=run(0,4,&mut [0;9]);assert_eq!(n,715);println!("PASS {n} signed-metric monomials through degree four, including all odd and mixed sign mutations handled by evenization");}
