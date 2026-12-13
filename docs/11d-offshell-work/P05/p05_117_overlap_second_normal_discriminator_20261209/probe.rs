use std::{env,fs};
const H:[i64;16]=[1,-1,1,-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1,1];
type V=[i64;256];
type G=[[i64;32];32];
fn q(i:usize,x:usize)->Option<(usize,i64)> {
 let j=i.min(15-i); let b=1<<j;
 if (x&b!=0)!=(i<8){return None}
 let h=if (x&(b-1)).count_ones()&1==0{1}else{-1};
 Some((x^b,h*if i<8{2*H[i]}else{1}))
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
 let mut ops=Vec::new();
 let slots=[2,3,4,5,7,8,9,10]; let bar=|s:usize|if s<6{s+5}else{s-5};
 for (a,&p) in slots.iter().enumerate(){for &t in slots.iter().skip(a+1){
   let c=comm(&g(p),&g(t)); let dual=comm(&g(bar(p)),&g(bar(t)));
   for b in [&c,&dual]{
    assert_eq!(comm(&g(0),b),[[0;32];32]);
    for i in 0..16{for j in 0..16{
     assert_eq!(b[31-i][j+16]*H[i]+b[31-j][i+16]*H[j],0);
    }}
   }
   ops.push((c,dual));
 }}
 let out:Vec<V>=(0..256).map(|x|{
   let mut sum=[0;256];
   for (c,d) in &ops {
     let u=lift(d,x);
     for (y,by) in u.into_iter().enumerate().filter(|&(_,v)|v!=0){
       for (z,az) in lift(c,y).into_iter().enumerate().filter(|&(_,v)|v!=0){sum[z]-=az*by;}
     }
   }
   sum
 }).collect();
 assert_eq!(out[0][0],64*16);
 assert_eq!(out[192][192],64*15);
 assert_eq!(out[0].iter().filter(|&&v|v!=0).count(),1);
 assert_eq!(out[192].iter().filter(|&&v|v!=0).count(),1);
 let mut off=Vec::new();
 for i in 0usize..256 {for j in 0usize..256 {if i!=j&&out[i][j]!=0{
   off.push((i.count_ones()+j.count_ones(),j,i,out[i][j]));
 }}}
 off.sort();
 let sum:i64=(0..256).map(|u|out[u][u]).sum();
 println!("C8 diag00={}/64 diag192192={}/64 tr/256={}/16384",out[0][0],out[192][192],sum);
 println!("offdiag_count={} first_by_total_mask_weight=(cost,out,in,64C8) {:?}",off.len(),&off[..off.len().min(12)]);
}
