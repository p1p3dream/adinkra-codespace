use serde_json::{Value,json};use sha2::{Sha256,Digest};
const Q:i64=65521;const C:i64=41224;
fn md(x:i64)->i64{x.rem_euclid(Q)}
fn sg(x:usize)->i64{if x%2==0{1}else{-1}}
fn powc(n:u32)->i64{[1,Q-C,Q-1,C][(n%4)as usize]}
fn phase(t:usize,u:usize)->i64 {md(powc(t.count_ones()+u.count_ones())*sg((t.count_ones()*u.count_ones())as usize))}
fn pull(x:&[Vec<(usize,i64)>],r:usize,t:usize,u:usize,w:usize)->((usize,usize,usize,usize),i64){
 let (t1,a)=x[1][u];let (u1,b)=x[2][t];let(w1,c)=x[3][w];
 ((4-r,t1,u1,w1),md(md(md(sg(r)*phase(t,u)*a)*b)*c))
}
fn main(){
 let p=std::env::args().nth(1).unwrap();let b=std::fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),"7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1");
 let v:Value=serde_json::from_slice(&b).unwrap();let a:Vec<Vec<(usize,i64)>>=serde_json::from_value(v["center"].clone()).unwrap();assert_eq!(a.iter().map(Vec::len).collect::<Vec<_>>(),[16,256,256,256]);
 for w in 0..256{let (w1,c)=a[3][w];let(w2,d)=a[3][w1];assert_eq!(w,w2);assert_eq!(md(c*d),1);assert_eq!(w.count_ones()%2,w1.count_ones()%2);}
 for t in 0..256usize{for u in 0..256usize{for r in 0..5{
  let ((r1,t1,u1,w1),x)=pull(&a,r,t,u,128);let (y,z)=pull(&a,r1,t1,u1,w1);
  assert_eq!(y,(r,t,u,128));assert_eq!(md(x*z),md(sg((t.count_ones()+u.count_ones())as usize)), "t {t} u {u} first {x} second {z}");
 }}}
 let right_checks=right_clifford_signs();let ((r,t,u,w),x)=pull(&a,3,22,0,128);
 let ((r2,t2,u2,w2),x2)=pull(&a,3,24,1,128);println!("{}",json!({"prime":Q,"center_odd_square":Q-1,"checks":5*256*256,"left_checks":256,"right_clifford_sign_checks":right_checks,"right_intertwining":"Z L_i=-A_i Z, Z A_i=L_i Z","target":[3,22,0,128],"second_target":[3,24,1,128],"second_pullback":[r2,t2,u2,w2],"second_phase":x2,"pullback":[r,t,u,w],"phase":x,"geometric_plus_factor":[1,Q-C],"geometric_minus_factor":[1,C],"scope":"vacuum row0 center, no physical read"}));
}
fn action(i:usize,v:usize,l:bool)->Option<(usize,i64)>{
 let j=i.min(15-i);let bit=1<<j;if ((v&bit)!=0)!=(i<8){return None}
 let mut a=sg((v&(bit-1)).count_ones()as usize);
 if i<8{a*=2*sg((j&5).count_ones()as usize)*if l{1}else{-1};}
 Some((v^bit,a))
}
fn right_clifford_signs()->usize{
 let mut n=0;
 for t in 0..256usize{for u in 0..256usize{for i in 0..16{
  let phase0=phase(t,u);
  // Z L_i = -A_i Z. The left Clifford sign is opposite on i<8.
  let lhs=action(i,t,true).map(|(v,x)|(u,v,md(-C*x*phase(v,u))));
  let rhs=action(i,t,false).map(|(v,x)|(u,v,md(-phase0*sg(u.count_ones()as usize)*x)));
  assert_eq!(lhs,rhs);
  // Z A_i = L_i Z; the input left parity supplies the Koszul sign.
  let lhs=action(i,u,false).map(|(v,x)|(v,t,md(sg(t.count_ones()as usize)*x*phase(t,v))));
  let rhs=action(i,u,true).map(|(v,x)|(v,t,md(-C*phase0*x)));assert_eq!(lhs,rhs);
  n+=2;
 }}}n
}
