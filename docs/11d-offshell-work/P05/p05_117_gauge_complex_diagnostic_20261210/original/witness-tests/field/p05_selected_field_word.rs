use std::fs;
const N:&str="-4479281783754708302461418822129589757378560";
const D:&str="458961804539403569549767";
fn wedge(m:u16,u:u8,i:usize)->Option<(u16,i32)> {
 let b=1u16<<i;
 if m&b!=0{return None}
 let e=u.count_ones()+(m&(b-1)).count_ones();
 Some((m|b,if e%2==0{1}else{-1}))
}
fn wt(i:usize)->[i32;4]{[3,2,1,0].map(|j|1-2*((i>>j)&1) as i32)}
fn decimal_mod(s:&str,p:i64)->i64 {
 let t=s.trim_start_matches('-').bytes().fold(0i64,|r,c|(10*r+i64::from(c-b'0'))%p);
 (if s.starts_with('-'){-t}else{t}).rem_euclid(p)
}
fn main(){
 let d=fs::read_to_string(std::env::args().nth(1).unwrap()).unwrap();
 assert!(d.contains("\"schema\":\"p05-actual-selected-opposite-frame-local-control-v2\""));
 assert!(d.contains("\"key\":[0,1,15,32655]"));
 assert!(d.contains(&format!("\"plus_equation\":[\"{}\",\"{}\"]",N,D)));
 assert!(d.contains("8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796"));
 let (a,b,m,u)=(4,5,32655,15);
 assert!(a!=b && a+b!=15);
 let (m1,s1)=wedge(m,u,b).unwrap();let (m2,s2)=wedge(m1,u,a).unwrap();
 let (m3,s3)=wedge(m,u,a).unwrap();let (m4,s4)=wedge(m3,u,b).unwrap();
 assert_eq!((m2,s1*s2),(32703,1));assert_eq!((m4,s3*s4),(32703,-1));
 assert_eq!(m2^((1<<a)|(1<<b)),m); // unique inverse on wedge support
 let wa=wt(a);let wb=wt(b);let w=[0,1,2,3].map(|i|wa[i]+wb[i]);
 assert_eq!(w,[2,-2,2,0]);assert_eq!(w.iter().filter(|&&x|x!=0).count(),3);
 let root=[2,-2,0,0];
 let pairs=(0..16).flat_map(|i|(i+1..16).map(move|j|(i,j))).filter(|&(i,j)|{
   let x=wt(i);let y=wt(j);[0,1,2,3].map(|k|x[k]+y[k])==root
 }).collect::<Vec<_>>();
 assert_eq!(pairs,vec![(4,7),(5,6)]);
 for &(i,j) in &pairs {
   let x=wt(15-i); assert_eq!([0,1,2,3].map(|k|x[k]+root[k]),wt(j));
 }
 let (q,sq)=wedge(m,u,6).unwrap();let(q,sr)=wedge(q,u,5).unwrap();
 assert_eq!((q,sq*sr),(32751,1));
 assert_eq!(q&(1<<4),0);
 let p=65521;let n=decimal_mod(N,p);let den=decimal_mod(D,p);
 assert!(n!=0&&den!=0);
 let x=(1..p).find(|&i|i*den%p==n).unwrap();
 println!("pure 36 root {root:?}: (5,6) output (1,{u},{q}) sign +1, (4,7) structurally zero");
 println!("pure 84 source (1,{u},{m}); R{a}R{b} output (1,{u},{m2}), sign +1; doubled weight {w:?}; exact {N}/{D}; mod {p} = {x}");
}
