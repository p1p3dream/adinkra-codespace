#![allow(dead_code,unused_imports)]
include!("../primitives.rs");
include!("../reach.rs");
include!("../kernel.rs");
fn main(){
 let mut a:Vec<_>=std::env::args().collect();
 let b=pin(&a.pop().unwrap(),"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
 let g:Vec<M>=(0..11).map(|s|m(|i,j|{let j=72+2*(1024*s+32*i+j);i16::from_le_bytes([b[j],b[j+1]])as i64})).collect();
 let mat=m(|i,j|g[0][i][j]+g[2][i][j]+2*g[7][i][j]+g[5][i][j]-2*g[10][i][j]);
 let lr=Act::new(mul(&g[0],&g[7]));let pr=Act::new(mul(&g[2],&g[5]));
 let ac=[lr,pr];let rb=right_bank(&mat);
 let mut data=Map::new();let mut val=0xa17d1u64;
 for k in 0..6u8{for r in 0..5u8 {for x in 0..100u8 {
   val=val.wrapping_mul(6364136223846793005).wrapping_add(1);
   data.insert((k,r,x,((val>>24)&65535)as u16),zi(1));
 }}}
 let r=Reach::build(&data,&ac,&rb);
 let want=|col:usize,k:u8,rt:u8,u:u8,m0:u16|{
   for &(i,v,_) in &rb[u as usize]{if let Some((m1,_))=rad(m0,i,col==0){if data.contains_key(&(k,rt,v,m1)){return true}}}
   let rs=if col==0{if rt==4{return false}rt+1}else{if rt==0{return false}rt-1};
   if data.contains_key(&(k,rs,u,m0)){return true}
   let a=&ac[col];
   if a.spin[u as usize].iter().any(|&(v,_)|data.contains_key(&(k,rs,v,m0))){return true}
   for i in 0..16{if m0>>i&1==0{continue}
     for &(j,_) in &a.ext[i]{if m0>>j&1==0&&data.contains_key(&(k,rs,u,m0^(1<<i)^(1<<j))){return true}}
   }
   false
 };
 let mut found=[0;2];
 for col in 0..2{
  for (j,&mask) in r.b[col].iter().enumerate(){let mut rest=mask;while rest!=0 {
   let x=64*j+rest.trailing_zeros()as usize;rest&=rest-1;
   let k=x>>24;let r0=k%5;let k=k/5;let u=(x>>16)as u8;let m=x as u16;
   assert!(want(col,k as u8,r0 as u8,u,m));found[col]+=1;
  }}
  assert_eq!(r.counts[col],found[col]);
 }
 for _ in 0..50_000{val=val.wrapping_mul(6364136223846793005).wrapping_add(1);
  let k=((val>>50)%6)as u8;let r0=((val>>39)%5)as u8;let u=(val>>20)as u8;let m=(val>>5)as u16;
  for col in 0..2{assert_eq!(r.has(col,k as usize,r0,u,m),want(col,k,r0,u,m));}
 }
 println!("PASS actual signed generator banks, synthetic data; exact marked support counts {found:?} plus 100000 reverse queries");
}
