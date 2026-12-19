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
 let b=fs::read(std::env::args().nth(1).unwrap()).unwrap();assert_eq!(&b[..8],b"SQPGATE1");
 let z=|v:usize,o:usize|m(|i,j|{let k=72+2*(1024*v+32*(i+o)+j+o);i16::from_le_bytes([b[k],b[k+1]]) as i64});
 let slots=[0,2,3,4,5,7,8,9,10];let mut mutants=0;
 for p in slots {let v=z(p,0);assert_eq!(z(p,16),m(|i,j|-v[i][j]));let down=leg(&v);
 for i in 0..16{for k in 0..16{assert_eq!(v[k][i],H[i]*down[15-i][k]);if v[k][i]!=0{assert_ne!(-v[k][i],H[i]*down[15-i][k]);mutants+=1;}}}}
 let tt=|a0,b0|{let j=z(a0,16);let k=z(b0,16);a(&mm(&j,&k),&mm(&k,&j),-1)};
 let bar=|p|if p<6{p+5}else{p-5};let mut kform=W::new();
 for (i,&p) in slots[1..].iter().enumerate(){for &q in &slots[1..][i+1..]{
  wedge(&mut kform,&biv(&tt(p,q)),&biv(&tt(bar(p),bar(q))),-1);
 }}
 kform.retain(|_,v|*v!=0);assert!(!kform.is_empty());
 let mut f=W::new();for (&t,&v) in &kform{
  let u=t.reverse_bits();let w=(0..16).filter(|i|u>>i&1!=0).map(|i|H[i]).product::<i64>();
  // reversing four Clifford contractions contributes (-1)^6=+1.
  f.insert(u,v*w);
 }
 let axes:Vec<M>=std::iter::once(z(0,0)).chain((2..6).flat_map(|i|[a(&z(i,0),&z(i+5,0),-2),a(&z(i,0),&z(i+5,0),2)])).collect();
 let sq:Vec<_>=axes.iter().map(|v|mm(v,v)[0][0]).collect();
 let uni:Vec<_>=axes.iter().map(|v|pull(&leg(v),&f)).collect();
 let bad=a(&axes[0],&axes[1],1);let badq=mm(&bad,&bad)[0][0]; assert_ne!(badq,0);
 let badpull=pull(&leg(&bad),&f);let metf=pull(&leg(&m(|i,j|i64::from(i==j))),&f);
 assert_ne!(badpull,metf.iter().map(|(i,v)|(*i,v*badq*badq)).collect());
 println!("mutation rejected: tilted axis with frozen K(0) is not the co-rotating identity");
 let mut avg=W::new();
 for (i,v) in axes.iter().enumerate(){
  assert_eq!(12%(sq[i]*sq[i]),0);add(&mut avg,&uni[i],12/(sq[i]*sq[i]));
  for j in i+1..axes.len(){
   let mut mix=pull(&leg(&a(v,&axes[j],1)),&f);add(&mut mix,&pull(&leg(&a(v,&axes[j],-1)),&f),1);
   add(&mut mix,&uni[i],-2);add(&mut mix,&uni[j],-2);
   for val in mix.values_mut(){assert_eq!(*val%2,0);*val/=2;}
   assert_eq!(4%(sq[i]*sq[j]),0);add(&mut avg,&mix,4/(sq[i]*sq[j]));
  }
 }
 avg.retain(|_,v|*v!=0);
 println!("raw axes common up/down exact; {mutants} nonzero signed positions reject bad up sign");
 println!("K grade4 support {} normalized K denominator 64; fixed raw axis0 nonzero sample {:?}",kform.len(),uni[0].iter().next());
 println!("axis fourth moment support {} first rows {:?}; common denominator 99*64*16",avg.len(),avg.iter().take(6).collect::<Vec<_>>());
 let mut ratios=BTreeMap::new();for (&t,&v) in &avg{let z=uni[0].get(&t).unwrap_or(&0);ratios.entry((*z,v)).or_insert(t);}
 println!("fixed-axis versus averaged signed controls {:?}",ratios.iter().take(10).collect::<Vec<_>>());
 let mut ca=W::new();let mut seal=String::from("axis\tsquare\tK_support\tpulled_support\tfirst_mask\tfirst_pulled\n");
 let met=leg(&m(|i,j|i64::from(i==j)));
 for (axis,v) in axes.iter().enumerate(){let mut kk=W::new();for i in 0..9{if i==axis{continue;}for j in i+1..9{if j==axis{continue;}
 let c=a(&mm(&axes[i],&axes[j]),&mm(&axes[j],&axes[i]),-1);
 wedge(&mut kk,&biv(&c),&biv(&c),-4/(sq[i]*sq[j]));
 }}kk.retain(|_,w|*w!=0);
 if axis==0{assert_eq!(kk,kform.iter().map(|(i,v)|(*i,16*v)).collect());}
 let ff:W=kk.iter().map(|(t,x)|{let u=t.reverse_bits();(u,x*(0..16).filter(|i|u>>i&1!=0).map(|i|H[i]).product::<i64>())}).collect();
 let y=pull(&leg(v),&ff);let yl=pull(&met,&ff);assert_eq!(y,yl.iter().map(|(k,a)|(*k,a*sq[axis]*sq[axis])).collect());
 let (r,x)=y.iter().next().unwrap();seal+=&format!("{axis}\t{}\t{}\t{}\t{r}\t{x}\n",sq[axis],kk.len(),y.len());
 add(&mut ca,&yl,1);
 }ca.retain(|_,w|*w!=0);assert!(ca.is_empty());
 println!("co-rotating K: nine orthogonal axes preserve their four-form up to q^2; all 1820 coefficients of normalized mean zero");
 fs::write(std::env::args().nth(3).unwrap(),seal).unwrap();
 let res=std::env::args().nth(2).unwrap();let mut st=String::from("mask\tfixed_raw0_num\tmean_num\n");
 for mask in 0u16..=65535{if mask.count_ones()==4{st+=&format!("{mask}\t{}\t{}\n",uni[0].get(&mask).unwrap_or(&0),avg.get(&mask).unwrap_or(&0));}}
 fs::write(res,st).unwrap();
}
