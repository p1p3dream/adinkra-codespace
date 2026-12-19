#[allow(dead_code)] mod c {
include!("../main.rs");
pub fn control(){
 let args:Vec<_>=std::env::args().collect();
 let raw=pin(&args[1],"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
 let ga=|v:usize|m(|i,j|{let p=72+2*(1024*v+32*i+j);i16::from_le_bytes([raw[p],raw[p+1]])as i64});
 let rr=mul(&ga(0),&ga(7));let pp=m(|i,j|-mul(&ga(0),&ga(2))[i][j]);
 let r=Compact::new(rr);let p=Compact::new(pp);let bad=Compact::new(m(|i,j|rr[j][i]));
 let run=|a:&Compact,b:&Compact,key:K|->V{
  let mut u=V::new();b.around(key,false,|k,c|a.around(k,false,|v,d|put(&mut u,v,c*d)));u.retain(|_,c|*c!=0);u
 };
 let(mut wrong_order,mut wrong_transpose)=(0,0);
 for u in [0,1,3,31,191,255]{for m in [0u16,1,64,32768,65535,0x0ffe,0xf83a]{
  let q=run(&r,&p,(u,m));wrong_order+=usize::from(q!=run(&p,&r,(u,m)));
  wrong_transpose+=usize::from(q!=run(&bad,&p,(u,m)));
 }}
 assert!(wrong_order>0&&wrong_transpose>0);
 let mut count=0;for k in 0..=4{for n in 0..=4-k{
 let (d,u)=(4+k-n,4-k-n);assert_eq!(d-u,2*k);assert_eq!(k+u+n,4);
 println!("raw case k{k} n{n} d{d} u{u}");count+=1;
 }}assert_eq!(count,15);
 println!("synthetic literal compact controls reject reversed R/P on {wrong_order}/42 and transposed R on {wrong_transpose}/42; no physical seed used here");
}
}
fn main(){c::control();}
