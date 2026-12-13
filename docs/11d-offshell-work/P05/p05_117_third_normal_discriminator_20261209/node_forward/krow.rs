use std::{env,fs};
const H:[i64;16]=[1,-1,1,-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1,1];
type V=[i64;256];
type G=[[i64;32];32];
fn q(i:usize,x:usize)->Option<(usize,i64)> {
 let j=i.min(15-i); let b=1<<j;
 if (x&b!=0)==(i<8){return None}
 let h=if (x&(b-1)).count_ones()&1==0{1}else{-1};
 Some((x^b,h*if i>=8{2*H[i]}else{1}))
}
fn lift(a:&G,x:usize)->V {
 let mut y=[0;256];
 for i in 0..16 { if let Some((u,b))=q(15-i,x) {
   for j in 0..16 { if a[j+16][i+16]!=0 {
      if let Some((v,c))=q(j,u){y[v]+=a[j+16][i+16]*H[i]*b*c;}
   }}
 }}
 y
}
fn mul(a:&G,b:&G)->G{
 std::array::from_fn(|i|std::array::from_fn(|j|(0..32).map(|k|a[i][k]*b[k][j]).sum()))
}
fn comm(a:&G,b:&G)->G {let x=mul(a,b);let y=mul(b,a);std::array::from_fn(|i|std::array::from_fn(|j|x[i][j]-y[i][j]))}
fn main(){
 let f=fs::read(env::args().nth(1).unwrap()).unwrap();assert_eq!(&f[..8],b"SQPGATE1");
 let g=|s:usize|->G{std::array::from_fn(|i|std::array::from_fn(|j|{let k=72+2*(s*1024+i*32+j);i16::from_le_bytes([f[k],f[k+1]]) as i64}))};
 let slots=[2,3,4,5,7,8,9,10];let bar=|s:usize|if s<6{s+5}else{s-5};
 let run=|input:usize,out:usize|{let mut v=0i64;let mut hits=0;
 for (i,&a) in slots.iter().enumerate(){for &b in &slots[i+1..]{
 let ca=comm(&g(a),&g(b));let cb=comm(&g(bar(a)),&g(bar(b)));
 for (w,c) in lift(&cb,input).into_iter().enumerate().filter(|(_,v)|*v!=0){
 let e=lift(&ca,w)[out];if e!=0{v-=c*e;hits+=1;}
 }
 }}
 (v,hits)};
 let (x,n)=run(9,6);let (y,o)=run(6,9);
 println!("native low creators C8[6,9]={x}/64 ({n} terms), reverse [9,6]={y}/64 ({o}); scalar subtraction offdiagonal zero");
 assert_ne!(x,0);
}
