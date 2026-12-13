#![allow(dead_code)]
mod impls{include!("cayley.rs"); pub fn calc(w:&[usize],m:u16)->W{rack(w,m,true)}
 pub fn test_step(m:u16,i:usize,d:bool)->Option<(u16,i64)>{step(m,i,d,true)}
 pub fn grouping(mask:u16)->(Vec<usize>,i64){word(mask)}}
use std::{fs,collections::BTreeMap as B};
fn sign(k:u32)->i64{if k%2==0{1}else{-1}}
fn main(){
 let a:Vec<_>=std::env::args().collect();let g=fs::read(&a[3]).unwrap();assert_eq!(&g[..8],b"SQPGATE1");
 let ours:B<u16,i64>=fs::read_to_string(&a[1]).unwrap().lines().map(|l|{let (v,w)=l.split_once('\t').unwrap();(v.parse().unwrap(),w.parse().unwrap())}).collect();
 let mut ext=B::new();for l in fs::read_to_string(&a[2]).unwrap().lines().skip(1){let f:Vec<i64>=l.split('\t').map(|x|x.parse().unwrap()).collect();let mask=(f[0]as u16).reverse_bits();
 let h=(0..16).filter(|i|mask>>i&1!=0).map(|i|{
  let p=72+2*(32*i+i);i16::from_le_bytes([g[p],g[p+1]])as i64*sign((i&5).count_ones())
 }).product::<i64>();assert_eq!((1024*f[3])%f[4],0);ext.insert(mask,1024*f[3]*h/f[4]);}
 assert_eq!(ours,ext);println!("PASS 198/198 exact moving covector rows compare two constructions after Gamma0/H/reversal");
 let mut count=0;for mask in [0xf00fu16,0x3c3c,0x8f07]{
 assert_eq!(mask.count_ones(),8);
 let labels:Vec<_>=(0..16).filter(|i|mask>>i&1!=0).collect();let (word,sg)=impls::grouping(mask);
 for m in [0x0123,0x5555,0xf0f0]{
 let mut ans=B::new();
 // Build the complete signed antisymmetrization directly, distributing each l_i onto its two terms.
 fn rec(o:&mut B<(u8,u16),i64>,m:u16,d:u8,k:i64,l:&[usize]){
 if l.is_empty(){*o.entry((d,m)).or_default()+=k;return;}
 for i in 0..l.len(){let mut r=l.to_vec();let w=r.remove(i);for down in [false,true]{
 if let Some((u,v))=impls::test_step(m,w,down){rec(o,u,d+u8::from(down),k*v*sign(i as u32),&r);}
 }}
 }
 rec(&mut ans,m,0,1,&labels);ans.retain(|_,v|*v!=0);for v in ans.values_mut(){assert_eq!(*v%40320,0);*v/=40320;}
 let mut local=impls::calc(&word,m);for v in local.values_mut(){*v*=sg;}assert_eq!(ans,local);count+=1;
 }
 }
 println!("PASS {count} signed literal Alt8/8! radical operator controls against paired Wick");
}
