use std::{collections::BTreeMap,fs};
type M=[[i64;16];16];
type W=BTreeMap<u16,i64>;
const H:[i64;16]=[1,-1,1,-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1,1];
fn m(f:impl Fn(usize,usize)->i64)->M{std::array::from_fn(|i|std::array::from_fn(|j|f(i,j)))}
fn mm(a:&M,b:&M)->M{m(|i,j|(0..16).map(|k|a[i][k]*b[k][j]).sum())}
fn a(a:&M,b:&M,s:i64)->M{m(|i,j|a[i][j]+s*b[i][j])}
fn s(n:u32)->i64{if n%2==0{1}else{-1}}
fn put(z:&mut W,k:u16,v:i64){if v!=0{*z.entry(k).or_default()+=v;}}
fn wd(x:u16,y:u16)->i64{
 if x&y!=0{return 0}
 s((0..16).filter(|i|x>>i&1!=0).map(|i|(y&((1<<i)-1)).count_ones()).sum())
}
fn wedge(z:&mut W,a:&W,b:&W,w:i64){for (&i,&x) in a{for(&j,&y)in b{put(z,i|j,w*x*y*wd(i,j));}}}
fn leg(v:&M)->M{m(|i,p|v[i][15-p]*H[p])} // twice left down factor.
fn biv(c:&M)->W{
 let mut z=W::new();for i in 0..16{for j in 0..16{
 let (x,y)=(1u16<<j,1u16<<(15-i));put(&mut z,x|y,c[j][i]*H[i]*wd(x,y));}}
 z
}
fn pull(g:&M,f:&W)->W{
 let mut out=W::new();
 for mask in 0u16..=65535{if mask.count_ones()!=4{continue;}
  let mut z=W::from([(0,1)]);
  for i in 0..16{if mask>>i&1==0{continue;}let mut q=W::new();
   for (j,x) in z{for k in 0..16{if g[i][k]!=0{let l=1<<k;put(&mut q,j|l,x*g[i][k]*wd(j,l));}}}z=q;
  }
  let v=z.iter().map(|(k,v)|v*f.get(k).unwrap_or(&0)).sum();put(&mut out,mask,v);
 }
 out
}
fn add(x:&mut W,y:&W,f:i64){for (&k,&v) in y{put(x,k,f*v);}}
fn main(){
 let ar:Vec<_>=std::env::args().collect();let data=fs::read(&ar[1]).unwrap();assert_eq!(&data[..8],b"SQPGATE1");
 let g=|k:usize|m(|i,j|{let p=72+2*(k*1024+i*32+j);i16::from_le_bytes([data[p],data[p+1]])as i64});
 let axes:Vec<M>=std::iter::once(g(0)).chain((2..6).flat_map(|i|[a(&g(i),&g(i+5),-2),a(&g(i),&g(i+5),2)])).collect();
 let qv:Vec<_>=axes.iter().map(|x|mm(x,x)[0][0]).collect();let mut out=String::from("i\tj\tscale\tq\tradical4_mask\tnumerator_over_1024\n");let mut ct=0;let mut nn=0;let mut bad=0;
 for i in 0..9{for j in i..9{for c in if i==j{vec![0]}else{vec![-2,2]}{
 let v=a(&axes[i],&axes[j],c);let q=mm(&v,&v)[0][0];assert_eq!(q,qv[i]+c*c*qv[j]);assert_ne!(q,0);
 let mut w=W::new();
 for t in 0..9{let e=&axes[t];let comm=a(&mm(&v,e),&mm(e,&v),-1);let b=biv(&comm);wedge(&mut w,&b,&b,4/qv[t]);}w.retain(|_,v|*v!=0);
 let dual:W=w.iter().map(|(&t,&x)|{let u=t.reverse_bits();(u,x*(0..16).filter(|i|u>>i&1!=0).map(|i|H[i]).product::<i64>())}).collect();
 let href=leg(&m(|i,j|i64::from(i==j)));let wr=pull(&href,&dual);let literal=pull(&leg(&v),&dual);let want:W=wr.iter().map(|(&k,&x)|(k,q*q*x)).collect();
 assert_eq!(literal,want);if literal!=wr{bad+=1}
 if i==0&&j==0{let native=(1u16<<1)|(1<<2)|(1<<12)|(1<<15);println!("Gamma0 native row [6,9], canonical PBW numerator {}/1024 times word amplitude -4",w[&native]);assert_eq!(-4*w[&native],-2048);}
 for (k,x)in wr{out+=&format!("{i}\t{j}\t{c}\t{q}\t{k}\t{x}\n");nn+=1;}
 ct+=1;
 }}}
 assert_eq!(ct,81);println!("81 single and signed pair nodes on nonisotropic interpolation grid; {nn} nonzero reduced K-hat entries. 81 exact pull-through identities; omitted q² mutation fails {bad} nodes.",);
 fs::write(&ar[2],out).unwrap();
}
