#![allow(dead_code,unused_imports)]
include!("../g2_primitives.rs");
use std::collections::BTreeMap;
const P:i64=65521;
fn f(x:i64)->i64{x.rem_euclid(P)}
fn pow(mut n:i64,mut d:i64)->i64{let mut z=1;while d>0{if d%2==1{z=f(z*n)}n=f(n*n);d/=2;}z}
fn dec(s:&str)->i64{let x=s.trim_start_matches('-').bytes().fold(0,|a,b|f(10*a+i64::from(b-b'0')));if s.starts_with('-'){f(-x)}else{x}}
fn fraction(x:&str,y:&str)->i64{let b=dec(y);assert_ne!(b,0);f(dec(x)*pow(b,P-2))}
fn each(a:&Act,u:u8,m:u16,mut cb:impl FnMut(u8,u16,i64)){
 for &(v,c) in &a.spin[u as usize]{cb(v,m,c);}
 for t in 0..16{if m>>t&1==0{continue;}for &(o,c) in &a.ext[t]{if o==t{cb(u,m,4*c);}else if m>>o&1==0{
 let mut m0=m;let mut s=1;for j in [t,o]{s*=sign((m0&((1<<j)-1)).count_ones());m0^=1<<j;}cb(u,m0,4*c*s);
 }}}
}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let pack=pin(&a[1],"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
 pin(&a[2],"8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796");
 let z=Command::new("gzip").args(["-cd",&a[2]]).output().unwrap();assert!(z.status.success());
 let (_,v)=std::str::from_utf8(&z.stdout).unwrap().split_once("\"entries\":[[").unwrap();
 let mut seed=BTreeMap::new();let mut den=Z::from(1);
 for t in v.strip_suffix("]]}").unwrap().split("],["){let (a,v)=t.split_once(",[").unwrap();let a:Vec<u8>=a.split(',').map(|x|x.parse().unwrap()).collect();
 let(w,v)=v.split_once("],").unwrap();let m=w.split(',').filter(|s|!s.is_empty()).fold(0u16,|b,i|b|1<<i.parse::<usize>().unwrap());
 let(n,d)=v.split_once(',').unwrap();let n=n.parse::<Z>().unwrap();let d=d.parse::<Z>().unwrap();den=den.lcm(&d);assert!(seed.insert((a[0],a[1],a[2],m),(n,d)).is_none());}
 let seed:BTreeMap<_,_>=seed.into_iter().map(|(k,(n,d))|(k,&den*n/d)).collect();
 let mut gcd=[();16].map(|_|zi(0));for (k,v) in &seed{gcd[k.0 as usize]=gcd[k.0 as usize].gcd(v);}
 let seed:BTreeMap<_,_>=seed.into_iter().map(|(k,v)|(k,(v/&gcd[k.0 as usize]).to_i128().unwrap())).collect();
 let det:Value=serde_json::from_slice(&pin(&a[3],"526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b")).unwrap();
 let detector=det["literal_read"].as_array().unwrap().iter().map(|e|((e[0].as_u64().unwrap()as u8,e[1].as_u64().unwrap()as u8,e[2].as_u64().unwrap()as u16),fraction(e[3].as_str().unwrap(),e[4].as_str().unwrap()))).collect::<Vec<_>>();
 let g:Vec<M>=(0..11).map(|s|m(|i,j|{let b=72+2*(1024*s+32*i+j);i16::from_le_bytes([pack[b],pack[b+1]]) as i64})).collect();
 for (id,line) in fs::read_to_string(&a[4]).unwrap().lines().enumerate(){
 let mut op=m(|_,_|0);
 for v in line.split_whitespace(){let x:Vec<i64>=v.split(',').map(|v|v.parse().unwrap()).collect();let aa=mul(&g[x[0] as usize],&g[x[1] as usize]);let bb=mul(&g[x[1]as usize],&g[x[0]as usize]);op=m(|i,j|op[i][j]+(aa[i][j]-bb[i][j])*x[2]);}
 let ac=Act::new(op);
 let mut dd=BTreeMap::new();
 for &((r,u,m),x) in &detector{each(&ac,u,m,|v,n,k|{let p=dd.entry((r,v,n)).or_insert(0);*p=f(*p+x*k);});}
 let d0=dd.iter().find(|(_,x)|**x!=0);
 let mut rev=vec![vec![];256];for (u,w) in ac.spin.iter().enumerate(){for &(v,c) in w{rev[v as usize].push((u as u8,c));}}
 let mut back=ac;back.spin=rev;let mut rev=vec![vec![];16];for (u,w) in back.ext.iter().enumerate(){for &(v,c) in w{rev[v].push((u,c));}}back.ext=rev;
 let mut ds=Map::default();
 for (&(k,r,u,m),&x) in &seed{each(&back,u,m,|v,n,c|if x!=0{let q=ds.entry((k,r,v,n)).or_insert(0i128);*q+=x*i128::from(c);});}
 let n=ds.values().filter(|&&x|x!=0).count();
 let w=ds.iter().filter(|(_,x)|**x!=0).map(|(k,v)|(*k,*v)).min();
 assert_eq!(n,0,"literal exact seed discrepancy {w:?}");println!("{id} detector modular {:?}; exact integer seed all {} rows annihilated",d0,seed.len());
 }
}
