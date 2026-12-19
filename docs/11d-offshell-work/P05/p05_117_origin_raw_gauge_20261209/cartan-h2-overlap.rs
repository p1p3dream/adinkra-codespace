use std::collections::{BTreeMap,HashMap};
type W=[i32;5];
const P:i64=65521;
fn visit(mut s:u32,n:u32,k:usize,m:u32,w:W,f:&mut impl FnMut(u32,W)){
 if k==0 {f(m,w);return}
 while s+k as u32<=n {
   let z=std::array::from_fn(|i|w[i]+if s>>(4-i)&1==1 {1} else {-1});
   visit(s+1,n,k-1,m|1<<s,z,f); s+=1;
 }
}
fn pow(mut a:i64,mut k:i64)->i64{let mut z=1;while k>0{if k&1>0{z=z*a%P}a=a*a%P;k>>=1}z}
fn insert(e:&mut BTreeMap<usize,BTreeMap<usize,i64>>,mut v:BTreeMap<usize,i64>){
 while let Some((&i,&x))=v.first_key_value(){if let Some(row)=e.get(&i){for (&j,&c) in row {let z=(v.get(&j).copied().unwrap_or(0)-x*c).rem_euclid(P);if z==0{v.remove(&j);}else{v.insert(j,z);}}} else {let inv=pow(x,P-2);for c in v.values_mut(){*c=*c*inv%P}e.insert(i,v);return}}
}
fn gcd(mut a:i128,mut b:i128)->i128 {a=a.abs();b=b.abs();while b!=0 {let r=a%b;a=b;b=r;} a}
fn exact(e:&mut BTreeMap<usize,BTreeMap<usize,i128>>,mut v:BTreeMap<usize,i128>){
 while let Some((&i,&x))=v.first_key_value(){
   if let Some(r)=e.get(&i){let y=r[&i];let g=gcd(x,y);let (a,b)=(y/g,x/g);
     for c in v.values_mut(){*c=c.checked_mul(a).unwrap();}
     for (&j,&c) in r {let z=v.get(&j).copied().unwrap_or(0).checked_sub(c.checked_mul(b).unwrap()).unwrap();if z==0{v.remove(&j);}else{v.insert(j,z);}}
     let g=v.values().copied().fold(0,gcd);if g>1{for c in v.values_mut(){*c/=g;}}
   }else{e.insert(i,v);return}
 }
}
fn upper(m:u32,i:usize)->Vec<(u32,i64)> {
 let mut o=Vec::new();for s in 0..32 {if m>>s&1==0{continue}
 let t=if i==4 {if s&1==1 {continue}else{s+1}}else{let a=1<<(4-i);let b=a/2;if s&(a|b)!=b {continue}s+a-b};
 if m>>t&1!=0{continue}
 let odd=(m&((1u32<<t).wrapping_sub(2u32<<s))).count_ones()%2;
 o.push((m^(1<<s)^(1<<t),1-2*odd as i64));
 }o
}
fn perms(i:usize,used:u32,v:W,sign:i64,f:&mut impl FnMut(W,i64)){
 if i==5{f(v,sign);return}
 for j in 0..5{if used>>j&1!=0{continue}
 let s=if (used>>(j+1)).count_ones()%2==0{sign}else{-sign};
 for eps in [-1,1]{let mut z=v;z[i]=eps*(j as i32+1);perms(i+1,used|1<<j,z,s*eps as i64,f);}
 }
}
fn check(j:usize,l:i32,mu:W){
 let w:W=std::array::from_fn(|i|mu[i]-l);
 let mut masks=Vec::new();let mut counts=HashMap::<W,i64>::new();
 visit(0,32,j,0,[0;5],&mut |m,v|{ if v==w{masks.push(m)} *counts.entry(v).or_default()+=1;});
 let r=[9,7,5,3,1];let mut mult=0;
 perms(0,0,[0;5],1,&mut |perm,sgn|{
 let x=std::array::from_fn(|i|{let p=perm[i];mu[i]+r[i]-p.signum()*(l+r[p.unsigned_abs() as usize-1])});
 mult+=sgn*counts.get(&x).unwrap_or(&0);
 });
 let mut rows=BTreeMap::<(usize,u32),BTreeMap<usize,i64>>::new();
 for (col,&m) in masks.iter().enumerate(){for i in 0..5 {
 let mut o=BTreeMap::from([(m,1i64)]);
 for _ in 0..if i==4{l+1}else{1}{let mut z=BTreeMap::new();for (a,x) in o {for(b,y)in upper(a,i){*z.entry(b).or_default()+=x*y;}}o=z;}
 for (n,c) in o {if c!=0{rows.entry((i,n)).or_default().insert(col,c.rem_euclid(P));}}
 }}
 let mut rows:Vec<_>=rows.into_values().collect();rows.sort_by_key(|v|v.len());
 let mut e=BTreeMap::new();let mut er=BTreeMap::new();for v in rows {exact(&mut er,v.iter().map(|(&j,&c)|(j,if c>P/2{(c-P) as i128}else{c as i128})).collect());insert(&mut e,v)}
 let a=e.len();assert_eq!(a,er.len());assert_eq!(masks.len()-a,mult as usize);
 for (col,&m) in masks.iter().enumerate(){if m>>31!=0{insert(&mut e,BTreeMap::from([(col,1)]));exact(&mut er,BTreeMap::from([(col,1)]))}}
 assert_eq!(er.len(),e.len());
 println!("mu={mu:?} theta={j} lambda={l} masks={} constraints={} augmented={} multiplicity={} deletion_rank_lower={}",masks.len(),a,e.len(),mult,e.len()-a);
}
fn main(){
 for (mu,n) in [([1,1,1,1,1],5)]{
 for l in 0..=4{check(n-l as usize,l,mu);}
 }
}
