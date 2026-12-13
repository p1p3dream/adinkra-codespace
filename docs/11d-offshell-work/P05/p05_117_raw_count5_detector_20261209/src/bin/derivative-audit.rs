use serde_json::json;
use sha2::{Digest,Sha256};
use std::collections::BTreeMap as B;
type V=B<usize,i64>;
type Mat=Vec<V>;
const P:i64=65521;
const D:[usize;11]=[0,6,7,8,9,10,1,2,3,4,5];
const E:[usize;9]=[0,2,3,4,5,7,8,9,10];
fn f(x:i64)->i64{x.rem_euclid(P)}
fn h(x:i64)->i64{let x=f(x);if x>P/2{x-P}else{x}}
fn inv(mut q:i64)->i64{let(mut a,mut p)=(1,P-2);while p>0{if p&1==1{a=f(a*q)}q=f(q*q);p>>=1;}a}
fn add(v:&mut V,k:usize,a:i64){let x=f(v.get(&k).copied().unwrap_or(0)+a);if x==0{v.remove(&k);}else{v.insert(k,x);}}
fn plus(v:&mut V,w:&V,x:i64){for (&k,&a) in w{add(v,k,x*a)}}
fn map(n:usize)->Mat{vec![V::new();n]}
fn scaled(a:&Mat,b:&Mat,k:i64)->Mat{a.iter().zip(b).map(|(a,b)|{let mut c=a.clone();plus(&mut c,b,k);c}).collect()}
fn p(a:&Mat,b:&Mat)->Mat{b.iter().map(|x|av(a,x)).collect()}
fn add_exact(w:&mut V,v:&V,x:i64){for (&k,&y)in v{*w.entry(k).or_insert(0)+=x*y;}w.retain(|_,v|*v!=0);}
fn exact_apply(a:&Mat,v:&V)->V{let mut w=V::new();for(&k,&x)in v{add_exact(&mut w,&a[k],x);}w}
fn exact_comm(a:&Mat,b:&Mat)->Mat{
 a.iter().zip(b).map(|(u,v)|{let mut t=exact_apply(a,v);add_exact(&mut t,&exact_apply(b,u),-1);t}).collect()
}
fn exact_combine(w:&mut Mat,v:&Mat,x:i64){for(a,b)in w.iter_mut().zip(v){add_exact(a,b,x);}}
fn comm(a:&Mat,b:&Mat)->Mat{scaled(&p(a,b),&p(b,a),-1)}
fn av(a:&Mat,x:&V)->V{let mut q=V::new();for(&i,&c)in x{plus(&mut q,&a[i],c)}q}
fn spin(gs:&[Mat],a:usize,b:usize)->Mat{comm(&gs[b],&gs[a])}
fn vecm(a:usize,b:usize)->Mat{
 let mut q=map(11);add(&mut q[D[a]],b,4);add(&mut q[D[b]],a,-4);q
}
fn jn(j:fn(usize,usize)->Mat,x:&V,n:&V,k:usize)->Mat{
 let mut out=map(k);for(&a,&t)in x{for(&b,&u)in n{out=scaled(&out,&j(a,b),t*u)}}out
}
fn label(i:usize,k:usize)->i64{1-2*((i>>(3-k))&1)as i64}
fn root(k:usize)->V{
 let delta=|r|if r==k{-2}else if k<3&&r==k+1{2}else{0};
 (0..16).flat_map(|i|(0..16).map(move|j|(j,i))).filter(|&(j,i)|(0..4).all(|r|label(j,r)-label(i,r)==delta(r))).map(|(j,i)|(16*i+j,4)).collect()
}
fn ch(m:&Mat,off:usize)->V{
 let mut q=V::new();for i in 0..16{for j in 0..16{if let Some(&x)=m[off+j].get(&(off+i)){add(&mut q,16*i+j,-x);}}}q
}
fn main(){
 let a=std::env::args().nth(1).unwrap();let b=std::fs::read(a).unwrap();let sha=format!("{:x}",Sha256::digest(&b));
 assert_eq!(sha,"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");assert_eq!(&b[..8],b"SQPGATE1");
 let gs:Vec<Mat>=(0..11).map(|a|(0..32).map(|j|(0..32).filter_map(|i|{let n=72+2*(1024*a+32*j+i);let x=f(i64::from(i16::from_le_bytes([b[n],b[n+1]]))*if (1..=5).contains(&a){2}else{1});(x!=0).then_some((i,x))}).collect()).collect()).collect();
 let pairs:Vec<_>=E.iter().enumerate().flat_map(|(i,&a)|E[i+1..].iter().map(move|&b|(a,b))).collect();
 let mut piv=B::<usize,(V,V)>::new();
 let ss:Vec<_>=pairs.iter().map(|&(a,b)|spin(&gs,a,b)).collect();
 for(i,m)in ss.iter().enumerate(){let mut v=ch(m,16);let mut c=V::from([(i,1)]);
  while let Some((&k,&x))=v.first_key_value(){if let Some((w,q))=piv.get(&k){plus(&mut v,w,-x);plus(&mut c,q,-x)}else{let y=inv(x);for z in v.values_mut().chain(c.values_mut()){*z=f(*z*y)}piv.insert(k,(v,c));break;}}
 }
 assert_eq!(piv.len(),36);
 let axes:Vec<V>=(0..9).map(|i|if i==0{V::from([(0,1)])}else{let t=(i-1)/2;V::from([(t+2,inv(2)),(t+7,if i%2==1{1}else{P-1})])}).collect();
 let axis_inverse=|v:&V| -> V{
  let mut out=V::new();add(&mut out,0,v.get(&0).copied().unwrap_or(0));assert!(v.get(&1).is_none()&&v.get(&6).is_none());
  for t in 0..4{let x=v.get(&(2+t)).copied().unwrap_or(0);let y=v.get(&(7+t)).copied().unwrap_or(0);
   add(&mut out,1+2*t,x+y*inv(2));add(&mut out,2+2*t,x-y*inv(2));}
  out
 };
 let n=V::from([(1,1),(6,2)]);let pvec=V::from([(1,1),(6,P-2)]);
 let gs_exact:Vec<_>=gs.iter().map(|m|m.iter().map(|v|v.iter().map(|(&i,&x)|(i,h(x))).collect()).collect()).collect();
 let mut result=vec![];
 for r in 0..4{let target=root(r);let mut x=target.clone();let mut coef=V::new();while let Some((&k,&v))=x.first_key_value(){let (u,c)=&piv[&k];plus(&mut x,u,-v);plus(&mut coef,c,v);}
  let mut sp=map(32);let mut ve=map(11);
  for (&i,&x)in &coef{sp=scaled(&sp,&ss[i],x);ve=scaled(&ve,&vecm(pairs[i].0,pairs[i].1),x);}
  assert_eq!(ch(&sp,16),target);assert_eq!(ch(&sp,0),target);
  let expected=[(3,7,1),(4,8,1),(5,9,1),(0,10,2)][r];
  assert_eq!(coef.len(),1);
  let (&i,&q)=coef.first_key_value().unwrap();assert_eq!((pairs[i].0,pairs[i].1,q),expected);
  let mut exact_sp=map(32);
  exact_combine(&mut exact_sp,&exact_comm(&gs_exact[expected.1],&gs_exact[expected.0]),q);
  for off in [0,16] {for i in 0..16{for j in 0..16{
    assert_eq!(-exact_sp[off+j].get(&(off+i)).copied().unwrap_or(0),target.get(&(16*i+j)).copied().unwrap_or(0));
  }}}
  assert!(av(&ve,&n).is_empty()&&av(&ve,&pvec).is_empty());
  let mut gamma_p=map(32);for (&i,&c)in&pvec{gamma_p=scaled(&gamma_p,&gs[i],c);}assert!(comm(&sp,&gamma_p).iter().all(V::is_empty));
  let mut exact_gamma_p=map(32);exact_combine(&mut exact_gamma_p,&gs_exact[1],1);exact_combine(&mut exact_gamma_p,&gs_exact[6],-2);
  assert!(exact_comm(&exact_sp,&exact_gamma_p).iter().all(V::is_empty));
  let mut out=vec![];
  for(d,a)in axes.iter().enumerate(){
   let dst=av(&ve,a);let m=axis_inverse(&dst);
   let lhs=comm(&sp,&{
    let mut q=map(32);for (&i,&x)in a{for (&j,&y)in &n{q=scaled(&q,&spin(&gs,i,j),x*y)}}q
   });
   let mut rhs=map(32);for (&i,&x)in &dst{for (&j,&y)in &n{rhs=scaled(&rhs,&spin(&gs,i,j),x*y)}}assert_eq!(lhs,rhs);
   assert_eq!(comm(&ve,&jn(vecm,a,&n,11)),jn(vecm,&dst,&n,11));
   let lhs_src:V=a.iter().map(|(&i,&x)|(i,h(f(2*x)))).collect();
   let rhs_src:V=dst.iter().map(|(&i,&x)|(i,h(f(2*x)))).collect();
   let exact_jn=|a:&V|{let mut k=map(32);for(&i,&x)in a{for(&j,&y)in&n{exact_combine(&mut k,&exact_comm(&gs_exact[j],&gs_exact[i]),x*y);}}k};
   assert_eq!(exact_comm(&exact_sp,&exact_jn(&lhs_src)),exact_jn(&rhs_src));
   let exact_ve:Mat=ve.iter().map(|v|v.iter().map(|(&j,&x)|(j,h(x))).collect()).collect();
   assert_eq!(exact_apply(&exact_ve,&lhs_src),rhs_src);
   out.extend(m.into_iter().map(|(k,c)|[d as i64,k as i64,h(c)]));
  }
  let ambient:Vec<_>=coef.into_iter().map(|(i,u)|{
    let (n,d)=(1..=16).find_map(|d|{let n=h(u*d);(n.abs()<=32).then_some((n,d))}).unwrap();
    json!([pairs[i].0,pairs[i].1,n,d])
  }).collect();
  result.push(json!({"root":r,"ambient_4J_coefficients":ambient,"derivative_moves":out,"compact_sentinel_moves":[],"factor":"4 x standard negative Chevalley generator, same as Schur PBW"}));
 }
 println!("{}",json!({"schema":"p05-181545-formal-derivative-B4-independent-v2","SQPGATE1_sha":sha,"pivot_prime":P,"rows_order":"source ordinal, target ordinal, signed coefficient","derivative_axes":"0=e0, 1+2j=e_(2+j)/2+e_(7+j), 2+2j=e_(2+j)/2−e_(7+j), j=0..3","sentinel":-1,"root_tables":result,"center_epsilon_preserved":true,"exact_inverse_geometry_vector_and_spin_commutators":36,"exact_signed_charge_entries_checked":2048,"physical_reads":0}));
}
