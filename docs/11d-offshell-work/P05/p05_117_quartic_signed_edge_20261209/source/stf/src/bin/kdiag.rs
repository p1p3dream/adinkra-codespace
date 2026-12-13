#![allow(dead_code,unused_imports)]
include!("../primitives.rs");
fn left(i:usize,x:u8)->Option<(u8,i64)>{
 let j=i.min(15-i);let b=1u8<<j;
 if (x&b!=0)==(i<8){return None}
 Some((x^b,sign((x&(b-1)).count_ones())*if i>=8{2*h(i)}else{1}))
}
fn alt(m:u8,rem:&[usize],sg:i64,out:&mut [i64;256]){
 if rem.is_empty(){out[m as usize]+=sg;return}
 for i in 0..rem.len(){
   let mut q=rem.to_vec();let v=q.remove(i);
   if let Some((mr,c))=left(v,m){alt(mr,&q,sg*c*sign((rem.len()-1-i) as u32),out);}
 }
}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let b=pin(&a[1],"5554806f8dd5e3c2599bf8dc94ca9fede1de458a4660280fbbb661373203df61");
 let b=std::str::from_utf8(&b).unwrap().lines().skip(1).map(|l|l.split('\t').map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>()).filter(|v|v[..3]==[0,0,0]).collect::<Vec<_>>();
 let mut d=vec![[0i64;256];256];
 for j in 0..256{
  for a in &b{
   let ms=a[4];let ids=(0..16).filter(|i|ms>>i&1!=0).collect::<Vec<_>>();
   alt(j as u8,&ids,a[5],&mut d[j]);
  }
 }
 let den=24*1024;assert_eq!(d[9][6],-2*den);
 assert_eq!((0..256).map(|i|d[i][i]).sum::<i64>(),0);
 assert_eq!((0..256).flat_map(|i|(0..256).map(move |j|(i,j))).map(|(i,j)|d[i][j]*d[j][i]).sum::<i64>(),7*256*den*den);
 println!("offdiag K[6,9]=-2; full signed norm=7; trace=0");
 for i in [255,254,0,1]{println!("{i}\t{}/{}",d[i][i],den);}
}
