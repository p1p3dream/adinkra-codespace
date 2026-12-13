use std::fs;use sha2::{Sha256,Digest};use serde_json::{Value,json};
fn sign(x:u32)->i64{if x%2==0 {1} else {-1}}
fn read(p:&str,w:&str)->String{let x=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&x)),w);String::from_utf8(x).unwrap()}
fn main(){let p:Vec<_>=std::env::args().collect();
let x=read(&p[1],"5554806f8dd5e3c2599bf8dc94ca9fede1de458a4660280fbbb661373203df61");
let b:Value=serde_json::from_str(&read(&p[2],"fd109de1ceeb520e87e45dfc718b3e7101ff8a0d7e2f741efb7e196c23145371")).unwrap();
let g:Value=serde_json::from_str(&read(&p[3],"d26de11fe5ea51748b01813ddc3f1eb3e0946a3299054045edb0edfdcabc7f65")).unwrap();
assert_eq!(b["b5"],"50/7");assert_eq!(b["in_E5"],"100/7"); assert_eq!(g["edge_grade8_M6_zero"],true);
let mut mat=[[0i64;256];256]; let mut words=0;
for l in x.lines().skip(1){let a:Vec<i64>=l.split_whitespace().map(|z|z.parse().unwrap()).collect();if a[0..3]!=[0,0,0]{continue};assert_eq!(a[3],1);
let w=a[4] as u16;assert_eq!(w.count_ones(),4);words+=1;
let mut labels=vec![];for j in 0usize..8 { for i in [j,15-j]{if w>>i&1!=0{labels.push(i);}}}
let inv=labels.iter().enumerate().map(|(i,&u)|labels[i+1..].iter().filter(|&&v|v<u).count()).sum::<usize>();
for c in 0usize..256{let mut out=c;let mut weight=a[5]*sign(inv as u32);
let mut i=labels.len();while i>0{let j=labels[i-1];let k=j.min(15-j);let bit=1usize<<k;let pop=out&bit!=0;
let h=sign((k&5).count_ones());
if i>1&&labels[i-2]==15-j{weight*=if pop{h}else{-h};i-=2;continue;}
if pop==(j<8){weight=0;break;} weight*=sign((out&(bit-1)).count_ones())*if j<8{1}else{2*h};out^=bit;i-=1;
}mat[out][c]+=weight;}
}
let sq=|i:usize,j:usize|(0..256).map(|k|mat[i][k]*mat[k][j]).sum::<i64>()/(1024*1024);
assert_eq!(mat[60][195],0);assert_eq!(sq(60,195),24);
let q=|i:usize,j:usize|if j&1==0 && i==j|1 {1i64}else{0};assert_eq!((q(27,26),q(39,38),q(26,27),q(38,39)),(1,1,0,0));
let comm=|a:&[[i64;256];256],i:usize,j:usize|(0..256).map(|z|q(i,z)*a[z][j]-a[i][z]*q(z,j)).sum::<i64>();
assert_eq!(mat[26][38],-2048);assert_eq!(mat[27][39],-2048);assert_eq!(comm(&mat,27,38),0);assert_eq!(sq(26,38)-sq(27,39),12);
let receipt:Value=serde_json::from_str(&fs::read_to_string(&p[4]).unwrap()).unwrap();
assert_eq!(receipt["E6_native_60_195"],"-24/49");assert_eq!(receipt["divided_delta5_label16_27_38_forward"],"-12/49");assert_eq!(receipt["divided_delta5_label16_27_38_reverse"],"12/49");assert_eq!(receipt["full_numeric_E6"],false);
println!("{}",json!({"native_controlled_words":words,"K_cells":[mat[60][195]/1024,mat[26][38]/1024,mat[27][39]/1024],"K_squared_cells":[sq(60,195),sq(26,38),sq(27,39)],"K_commutator":0,"K_squared_commutator":12,"even_forward":"-24/49","upper_forward":"-12/49","upper_reverse":"12/49","M6_grade8_zero":true,"b5":"50/7","label16":"S0 adds bit 0"}));
}
