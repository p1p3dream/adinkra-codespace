fn kh(a:&M,axs:&[(M,M,M,i64,i64)],qs:&[i64])->std::collections::BTreeMap<u16,i64>{
  fn wedge(a:u16,b:u16)->i64{
    if a&b!=0{return 0}
    sign((0..16).filter(|&i|a>>i&1!=0).map(|i|(b&((1<<i)-1)).count_ones()).sum())
  }
  let mut out=std::collections::BTreeMap::new();
  for ((e,_,_,_,_),q) in axs.iter().zip(qs){
    let ae=mul(a,e);let ea=mul(e,a);
    let mut b=std::collections::BTreeMap::<u16,i64>::new();
    for i in 0..16 {for j in 0..16{
      let u=1<<j;let v=1<<(15-i);
      let c=(ae[j][i]-ea[j][i])*h(i)*wedge(u,v);
      if c!=0{*b.entry(u|v).or_default()+=c;}
    }}
    for (&u,&c) in &b {for (&v,&d) in &b{
      let w=c*d*(4/q)*wedge(u,v);
      if w!=0{*out.entry(u|v).or_default()+=w;}
    }}
  }
  out.retain(|_,x|*x!=0);out
}
