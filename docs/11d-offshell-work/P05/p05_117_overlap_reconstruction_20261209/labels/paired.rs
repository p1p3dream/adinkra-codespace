// Gaussian integer coefficients of the cleared active-label polynomials.
use std::fs;
type Z=(i64,i64);
fn imag(x:i64)->Z{(0,x)}
fn main(){
 let j=fs::read_to_string(std::env::args().nth(1).unwrap()).unwrap();
 assert!(j.contains("inverse active label -i and radical +i"));
 let b=fs::read(std::env::args().nth(2).unwrap()).unwrap();
 assert_eq!(&b[..8],b"SQPGATE1");
 let gam=|w:usize,i:usize,j:usize|{let k=72+2*(1024*w+32*i+j);i16::from_le_bytes([b[k],b[k+1]]) as i64};
 let mut mixed=0; let mut active=0;
 for r in 0..16 {for c in 0..32{
   let a=if c<16 {gam(2,r,c)-2*gam(7,r,c)}else{0};
   let p=i64::from(c==16+r);
   let inphase=if c<16 {1}else{-1}; // g^-1 acts by i*inphase.
   // 2s PU: coefficients in 1,s,s², using 2δ=1−s².
   let plus=[2*p+a,0,-a];let minus=[2*p-a,0,a];
   // s(s+1)L: coefficients in 1,s.
   let lplus=[2*p+a,a];let lminus=[2*p-a,-a];
   assert_eq!(minus.map(|x|imag(inphase*x)),plus.map(|x|imag(-x)));
   assert_eq!(lminus.map(|x|imag(inphase*x)),lplus.map(|x|imag(-x)));
   if a!=0 { mixed+=1; assert_ne!(minus.map(|x|imag(-x)),plus.map(|x|imag(-x))); }
   if p!=0 { active+=1; assert_ne!(minus.map(|x|imag(x)),plus.map(|x|imag(-x))); assert_ne!(minus.map(|x|imag(-inphase*x)),plus.map(|x|imag(-x))); }
 }}
 assert_eq!((active,mixed),(16,16));
 println!("PASS: 512 exact projected polynomial entries each for U and L; 16 active and 16 mixed nonzero columns; wrong uniform phases and unpaired overall deck rejected");
}
