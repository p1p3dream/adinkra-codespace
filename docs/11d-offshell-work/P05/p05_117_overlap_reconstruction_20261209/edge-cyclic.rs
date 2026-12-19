// Cyclicity of the new charge homotopies on the noncollinear overlap,
// for the identity representative, not a numerical P_alpha T I_beta.
// Compare coefficients of 1 and s after multiplying by s(s+1).
use std::{env,fs};
fn phase(z:i32)->i32{z.rem_euclid(4)}
fn parity(x:usize)->i32{(x.count_ones()%2) as i32}
fn wedge(x:usize,y:usize,t:i32)->i32{assert_eq!(x^y,255);let inv:u32=(0..8).filter(|i|x>>i&1==1).map(|i|(y&((1<<i)-1)).count_ones()).sum();
  phase(2*inv as i32+2*t+(1+2*t)*x.count_ones() as i32)}
fn q(l:usize,x:usize,c:i32)->(usize,i32){let j=if l<24{l-16}else{31-l};let m=1<<j;
    let w=1-2*parity(x&(m-1)); if l<24{(x^m,if x&m==0 {w}else{0})}else{(x^m,if x&m!=0 {w*c}else{0})}}
fn gaussian(v:i32,p:i32)->(i32,i32){match phase(p){0=>(v,0),1=>(0,v),2=>(-v,0),_=>(0,-v)}}
fn main(){let b=fs::read(env::args().nth(1).unwrap()).unwrap();assert_eq!(&b[..8],b"SQPGATE1");
 let gam=|k:usize,i:usize,j:usize|{let n=72+2*(k*1024+i*32+j);i16::from_le_bytes([b[n],b[n+1]])as i32};
 let mut tested=0;let mut supported=0;let mut neg=0;
 for v in 0..32{let (l,k)=if v<16{
    let a:Vec<_>=(0..16).filter_map(|i|{let c=gam(2,i,v)-2*gam(7,i,v);if c==0{None}else{Some((16+i,c))}}).collect();
    assert_eq!(a.len(),1);a[0]}else{(v,2)};
 let annih=if l>=24{let partner=47-l;2*(1-2*parity(partner&21))*gam(1,31-partner,l)}else{1};
 for power in 0..2{let plus=if power==0||v<16{k}else{0};
 // Native inverse on input: +i radical, -i active; the conjugate U has -A_lower.
 let minus=if v<16{-plus}else{plus};let minus_phase=if v<16{1}else{3};
 for t in 0..2{for x in 0..256{let (u,a)=q(l,x,annih);
    let y=255^u;let(z,d)=q(l,y,annih);
    let left=gaussian(a*plus,wedge(u,y,t));let right=gaussian(d*minus,2*(parity(x)^t)+wedge(x,z,t)+minus_phase);
    assert_eq!((left.0+right.0,left.1+right.1),(0,0)); tested+=1;
    if left!=(0,0){supported+=1;let broken=gaussian(d*minus,2*(parity(x)^t)+wedge(x,z,t)+minus_phase+2);
        if (left.0+broken.0,left.1+broken.1)!=(0,0){neg+=1;}}
 }}}}
 assert_eq!(supported,neg);assert_eq!(tested,32768);assert_eq!(supported,12288);
 println!("PASS: cleared edge L Ward coefficients: {tested} potentially supported entries, {supported} nonzero signed cancellations, opposite-deck mutation rejected on all {neg}; all other entries zero by wedge support. Both parity shifts. Representative M=I only.");
}
