// Gaussian monomial phases encoded as powers of i on the 256 basis masks.
type V=(u8,u8);
fn q(j:usize,(x,p):V)->V{
 let b=1<<(j/2); let o=x&b!=0;
 let sign=((x&(b-1)).count_ones() as u8&1)*2;
 (x^b,(p+sign+if j%2==1{1+2*(o as u8)}else{0})%4)
}
fn h(mut x:V)->V{for j in (0..8).rev(){x=q(2*j+1,x);} x}
fn b(x:V,y:V,s:u8)->Option<u8>{
 let z=h(y); if x.0!=z.0 {return None}
 let par=((x.0.count_ones()&1)as u8)^s;
 Some((z.1+x.1+3*par)%4)
}
fn main(){
 let mut n=0;
 for s in 0..2 { for x in 0..=255u8{for y in 0..=255u8{
  let x=(x,0);let y=(y,0);
  assert_eq!(b(x,y,s),b(y,x,s));
  if (((x.0 ^ y.0).count_ones())&1)!=0 {assert!(b(x,y,s).is_none());}
  for j in 0..16{
   let bx=b(q(j,x),y,s);
   let rhs=b(x,q(j,y),s).map(|z|(z+3+2*((x.0.count_ones() as u8&1)^s))%4);
   assert_eq!(bx,rhs);n+=1;
  }
 }}}
 assert_eq!((0..=255u8).filter(|&x|b((x,0),(x^255,0),0).is_some()).count(),256);
 println!("PASS: 256 unit pivots; symmetric and parity-even; {n} exact twisted Ward checks (both parity conventions)");
}
