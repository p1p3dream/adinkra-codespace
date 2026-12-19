use std::{collections::BTreeMap,fs};
use num_bigint::BigInt as Z;
use num_rational::BigRational as Q;
use serde_json::Value;
type P=BTreeMap<u16,i64>;
fn s(n:u32)->i64{if n%2==0{1}else{-1}}
fn h(i:usize)->i64{s((i&5).count_ones())}
fn op(p:&P,i:usize,w:bool)->P{
 let t=1u16<<i;
 p.iter().filter(|(&m,_)|(m&t==0)==w).map(|(&m,&v)|(m^t,v*s((m&(t-1)).count_ones()))).collect()
}
fn osc(p:&P,i:usize,right:bool)->P{
 let mut q=op(p,i,false);let c=h(i.min(15-i))*if right{-1}else{1};
 for(m,v) in op(p,15-i,true){*q.entry(m).or_default()+=c*v}
 q.retain(|_,v|*v!=0);q
}
fn emb(b:u8,u:u8)->P{
 let mut v=P::from([(0,1)]);
 for i in 0..8{let w=op(&op(&v,15-i,true),i,true);for(m,c)in w{*v.entry(m).or_default()+=h(i)*c;}}
 for i in (0..8).rev(){if u&(1<<i)!=0{v=osc(&v,15-i,true)}}
 for i in (0..8).rev(){if b&(1<<i)!=0{v=osc(&v,i,false)}}
 assert!(!v.is_empty());v
}
fn psi(mut m:u16)->(u16,i64){
 let mut out=u16::MAX;let mut q=1;
 while m!=0{let i=15-m.leading_zeros();let b=1u16<<i;m^=b;q*=s((out&(b-1)).count_ones());out^=b;}
 (out,q)
}
fn mv(m:u32, rails:&[(usize,usize,i64)])->Vec<(u32,i64)>{
 let mut out=Vec::with_capacity(16);
 for &(from,to,c) in rails{
   let f=1u32<<from;let t=1u32<<to;
   if m&f!=0 && m&t==0{
    let rm=m^f;
    out.push((rm^t,c*s((m&(f-1)).count_ones()+(rm&(t-1)).count_ones())));
   }
 }
 out
}
fn row(x:&Value)->(u64,u8,u16,Q){
 (x[0].as_u64().unwrap(),x[1].as_u64().unwrap() as u8,x[2].as_u64().unwrap() as u16,Q::new(x[3].as_str().unwrap().parse().unwrap(),x[4].as_str().unwrap().parse().unwrap()))
}
fn main(){
 let ar:Vec<_>=std::env::args().collect();
 let gamma=fs::read(&ar[1]).unwrap();let det:Value=serde_json::from_slice(&fs::read(&ar[2]).unwrap()).unwrap();
 let bank:Value=serde_json::from_slice(&fs::read(&ar[3]).unwrap()).unwrap();
 let va=|b:&Value|b.as_array().unwrap().to_vec();
 let det=va(&det["literal_read"]);assert_eq!(det.len(),44);
 let axes=va(&bank["axes"]);
 let g=|v:usize,i:usize,j:usize|{let p=72+2*(1024*v+32*i+j);i16::from_le_bytes([gamma[p],gamma[p+1]])as i64};
 for ai in [0,3]{
  let a=&axes[ai];let aa=&a["source_axis"];
  let c=|i,j|g(aa[0].as_u64().unwrap()as usize,i,j)+aa[2].as_i64().unwrap()*g(aa[1].as_u64().unwrap()as usize,i,j);
  let(mut d,mut u)=(vec![],vec![]);
  for i in 0..16{for j in 0..16{
   let x=c(i,j);if x!=0 {d.push((i,16+j,x));}
   let y=c(j,i);if y!=0 {u.push((16+j,i,-y));}
  }}
  for (mode,name) in ["Dd_theta_theta_half","Du_theta_theta_sym_half"].into_iter().enumerate(){
   let rr=va(&a[name]);
   for i in [0,rr.len()/2,rr.len()-1]{
    let (r,ui,mi,expected)=row(&rr[i]);let (rm,ps)=psi(mi);
    let mut got=Q::from_integer(Z::from(0));let mut ds=vec![];
    for x in &det{let (s,uo,mo,q)=row(x);if s==r{let (rt,pt)=psi(mo);ds.push((uo,rt,pt,q));}}
    for b in 0..=255u8{
     let mut vals=BTreeMap::<u32,i64>::new();
     for (&am,&k) in &emb(b,ui){
      let m=((am as u32)<<16)|rm as u32;
      let c=k*ps*s(am.count_ones()*rm.count_ones());
      let mut scan=|ra:&[_],rb:&[_]|{
       for (q,ca)in mv(m,ra){for (t,cb)in mv(q,rb){
        if ds.iter().any(|&(_,rt,_,_)|t as u16==rt){*vals.entry(t).or_default()+=c*ca*cb;}
       }}
      };
      if mode==0{scan(&d,&d)}else{scan(&d,&u);scan(&u,&d)}
     }
     for (uo,rt,pt,q) in &ds{
      let v=emb(b,*uo);let norm:i64=v.values().map(|a|a*a).sum();
      let num:i64=v.iter().map(|(&am,&c)|{
       c*pt*s(am.count_ones()*rt.count_ones())*vals.get(&(((am as u32)<<16)|*rt as u32)).unwrap_or(&0)
      }).sum();
      got+=q*Q::new(Z::from(num),Z::from(norm*512));
     }
    }
    assert_eq!(got,expected,"axis {ai} {name} ({r},{ui},{mi})");
    assert_ne!(&got*Z::from(2),expected);if mode==1{assert_ne!(-&got,expected);}
    println!("PASS axis={ai} bank={name} address=({r},{ui},{mi}) value={got}");
   }
  }
 }
}
