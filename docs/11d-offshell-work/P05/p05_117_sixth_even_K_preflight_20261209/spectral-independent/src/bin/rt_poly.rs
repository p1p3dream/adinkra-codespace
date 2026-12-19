#![allow(dead_code,unused_imports)]
include!("../g2_primitives.rs");
use num_rational::BigRational as Q;
use std::collections::BTreeMap as B;
fn q(a:i64)->Q{Q::from_integer(zi(a))}
fn ea(a:&Act,u:u8,m:u16,mut cb:impl FnMut(u8,u16,i64)){
 for &(v,c) in &a.spin[u as usize]{cb(v,m,c);}
 for t in 0..16{if m>>t&1==0{continue;}for &(o,c) in &a.ext[t]{if o==t{cb(u,m,4*c);}else if m>>o&1==0{
 let mut m0=m;let mut s=1;for j in [t,o]{s*=sign((m0&((1<<j)-1)).count_ones());m0^=1<<j;}cb(u,m0,4*c*s);
 }}}
}
type KeyD=(u8,u8,u16);
fn act(a:&Act,v:&B<KeyD,Z>)->B<KeyD,Z>{
 let mut o=B::<KeyD,Z>::new();for(&(r,u,m),x)in v{ea(a,u,m,|v,n,c|if c!=0{*o.entry((r,v,n)).or_default()+=x*c;});}
 o.retain(|_,v|!v.is_zero());assert!(o.len()<1_500_000);o
}
fn zero(v:&Q)->bool{v.is_zero()}
fn main(){
 let a:Vec<_>=std::env::args().collect();let pack=pin(&a[1],"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
 let det:Value=serde_json::from_slice(&pin(&a[2],"526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b")).unwrap();
 let g:Vec<M>=(0..11).map(|s|m(|i,j|{let b=72+2*(1024*s+32*i+j);i16::from_le_bytes([pack[b],pack[b+1]]) as i64})).collect();
 let gen:Vec<M>=fs::read_to_string(&a[3]).unwrap().lines().map(|line|{
 let mut op=m(|_,_|0);for v in line.split_whitespace(){
 let x:Vec<i64>=v.split(',').map(|v|v.parse().unwrap()).collect();let aa=mul(&g[x[0]as usize],&g[x[1]as usize]);let bb=mul(&g[x[1]as usize],&g[x[0]as usize]);op=m(|i,j|op[i][j]+(aa[i][j]-bb[i][j])*x[2]);}
 op}).collect();
 let ac:Vec<_>=gen.iter().copied().map(Act::new).collect();assert_eq!(ac.len(),14);
 let mut gram=(0..14).map(|i|(0..28).map(|j|q(if j<14{(0..16).flat_map(|r|(0..16).map(move|s|(r,s))).map(|(r,s)|gen[i][r][s]*gen[j][s][r]).sum()}else{i64::from(i==j-14)})).collect::<Vec<_>>()).collect::<Vec<_>>();
 for i in 0..14{let j=(i..14).find(|&j|!zero(&gram[j][i])).unwrap();gram.swap(i,j);let r=gram[i][i].clone();for x in &mut gram[i]{*x/=&r;}let a=gram[i].clone();for j in 0..14{if j==i{continue;}let d=gram[j][i].clone();for k in i..28{gram[j][k]-=&a[k]*&d;}}}
 let den=gram.iter().flat_map(|g|g[14..].iter()).fold(zi(1),|d,n|d.lcm(n.denom()));
 let inv=gram.iter().map(|r|r[14..].iter().map(|x|(&den*x.numer())/x.denom()).collect::<Vec<_>>()).collect::<Vec<_>>();
 let casimir=|v:&B<KeyD,Z>|{
 let mut z=B::<KeyD,Z>::new();
 for j in 0..14{let t=act(&ac[j],v);if t.is_empty(){continue;}for i in 0..14{
 if inv[i][j].is_zero(){continue;}
 for (b,x) in act(&ac[i],&t){*z.entry(b).or_default()+=x*&inv[i][j];}
 }}
 z.retain(|_,v|!v.is_zero());assert!(z.len()<1_500_000);z};
 let stem=det["literal_read"].as_array().unwrap().iter().map(|x|{
 let r=x[0].as_u64().unwrap()as u8;let u=x[1].as_u64().unwrap()as u8;let m=x[2].as_u64().unwrap()as u16;
 ((r,u,m),Q::new(x[3].as_str().unwrap().parse::<Z>().unwrap(),x[4].as_str().unwrap().parse::<Z>().unwrap()))
 }).collect::<B<_,_>>();
 let dd=stem.values().fold(zi(1),|d,j|d.lcm(j.denom()));
 let selected=a[4].parse::<u8>().unwrap();let root=stem.iter().filter(|(k,_)|k.0==selected).map(|(&key,j)|(key,&dd*j.numer()/j.denom())).collect::<B<_,_>>();
 let mut vecs=vec![root.clone()];
 let mut pivot=B::<KeyD,(B<KeyD,Q>,Vec<Q>)>::new();
 for pow in 0..20{
 let v=&vecs[pow];eprintln!("C^{pow} D support {}",v.len());
 let mut v=v.iter().map(|(&k,x)|(k,Q::from_integer(x.clone()))).collect::<B<_,_>>();let mut rel=vec![q(0);pow+1];rel[pow]=q(1);
 while let Some((&k,x))=v.iter().next(){let x=x.clone();if let Some((p,r))=pivot.get(&k){
 for (&idx,d)in p{*v.entry(idx).or_default()-=&x*d;}v.retain(|_,v|!v.is_zero());for j in 0..r.len(){rel[j]-=&x*&r[j];}
 }else{for x0 in v.values_mut(){*x0/=&x;}for d in &mut rel{*d/=&x;}pivot.insert(k,(v.clone(),rel.clone()));break;}}
 if !v.is_empty(){vecs.push(casimir(&vecs[pow]));continue;}
 assert_eq!(rel[0],q(0));assert!(!zero(&rel[1]));
 // Casimir for compact averaging is semisimple. Minimal polynomial is x times Q(x), normalizing Q(0) to one.
 let mut sol=B::<KeyD,Q>::new();for j in 1..=pow{let c=&rel[j]/&rel[1]/Q::from_integer(dd.clone());for(&k,v)in &vecs[j-1]{*sol.entry(k).or_default()+=&c*v;}}
 sol.retain(|_,v|!v.is_zero());let dn=sol.values().fold(zi(1),|d,j|d.lcm(j.denom()));
 let out=sol.iter().map(|(&k,v)|(k,&dn*v.numer()/v.denom())).collect::<B<_,_>>();
 for t in &ac{assert!(act(t,&out).is_empty());}
 let exported=sol.iter().map(|(&(r,u,m),v)|json!([r,u,m,v.numer().to_string(),v.denom().to_string()])).collect::<Vec<_>>();
 let hist=(0..5).map(|i|sol.keys().filter(|k|k.0==i).count()).collect::<Vec<_>>();
 println!("{}",json!({"literal_read":exported,"projected_detector_count":sol.len(),"by_radical":hist,"casimir_integer_gram_den":den.to_string(),"minimal_poly":rel.iter().map(ToString::to_string).collect::<Vec<_>>(),"exact_all_14_zero":true}));return;
 }
 panic!("source projection degree cap");
}
