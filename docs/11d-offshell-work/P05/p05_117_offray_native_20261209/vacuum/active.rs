use std::collections::BTreeMap;
type V=BTreeMap<u16,i64>;
fn s(n:u32)->i64 {if n%2==0 {1}else{-1}}
fn h(i:usize)->i64{s((i&5).count_ones())}
fn add(v:&mut V,k:u16,c:i64){let z=v.get(&k).unwrap_or(&0)+c;if z==0{v.remove(&k);}else{v.insert(k,z);}}
fn op(v:&V,i:usize,left:bool)->V{
 let j=15-i; let mut z=V::new();
 for (&m,&a) in v{
  let x=1<<i;let y=1<<j;
  if m&x!=0{ add(&mut z,m^x,a*s((m&(x-1)).count_ones())); }
  if m&y==0{ add(&mut z,m^y,a*h(i)*if left{1}else{-1}*s((m&(y-1)).count_ones())); }
 }z
}
fn fock(b:u8,u:u8,o:&V)->V{
 let mut v=o.clone();
 for i in (0..8).rev(){if u>>i&1!=0{v=op(&v,15-i,false);}}
 for i in (0..8).rev(){if b>>i&1!=0{v=op(&v,i,true);}}
 v
}
fn dual(m:u16)->(u16,i64){let mut v=65535u16; let mut k=1; for i in (0..16).rev(){if m>>i&1!=0 {k*=s((v&((1<<i)-1)).count_ones());v^=1<<i;}}(v,k)}
fn main(){
 for m in [0u16,1,0x8000,0xaaaa,0x5555,0x1907,65535] {let (raw,sg)=dual(m);for i in 0..16{let bit=1<<i;let (out,z)=dual(m^bit);assert_eq!(out,raw^bit);assert_eq!(z*s((m&(bit-1)).count_ones()),sg*s((raw&(bit-1)).count_ones()));}}
 let mut o=V::from([(0,1)]);
 for i in 0..8{for (m,c) in o.clone(){add(&mut o,m|(1<<i)|(1<<(15-i)),h(i)*c);}}
 assert_eq!(o.len(),256);
 for i in 0..8{assert!(op(&o,15-i,true).is_empty());assert!(op(&o,i,false).is_empty());}
 let mut n=0;
 let (rm,rs)=dual(46879);assert_eq!((rm,rs),(0x48e0,-1));
 for u in 0..=255u8 {let v=fock(0,u,&o); let c=v.get(&191).copied().unwrap_or(0)*rs*s(u.count_ones()*rm.count_ones()); assert_eq!(c,if u==191 {128}else{0});}
 println!("raw mask 00bf48e0, left b0 and packed m46879: only u191 contributes, factor +128 in native increasing order");
 for u in [0u8,1,128,192,255]{for b in 0..=255u8{
  let v=fock(b,u,&o);
  // Each pair where both masks are occupied gives constant normal pivot.
  for j in 0..16{
   let i=if j<8{j}else{15-j};let bit=1<<i;
   let ck=|mask:u8|s((mask&(bit-1)).count_ones());
   let l=if (b&bit==0)==(j<8){(ck(b)*if j<8{1}else{2*h(i)},fock(b^bit,u,&o))}else{(0,V::new())};
   let r=if (u&bit!=0)==(j<8){(s(b.count_ones())*ck(u)*if j<8{-2*h(i)}else{1},fock(b,u^bit,&o))}else{(0,V::new())};
   for (expected,actual) in [(l,op(&v,j,true)),(r,op(&v,j,false))]{
     assert_eq!(actual,expected.1.into_iter().map(|(k,v)|(k,v*expected.0)).collect());n+=1;
   }
  }
  let mut p=v;
  // P0=prod(1-S_i S_{15-i}/2h_i) acts literally on the embedded vector.
  for i in 0..8 {for (m,c) in op(&op(&p,15-i,true),i,true){assert_eq!(c%(2*h(i)),0);add(&mut p,m,-c/(2*h(i)));}}
  assert_eq!(p,if b==0{fock(0,u,&o)}else{V::new()});
 }}
 let mut p=fock(192,3,&o);p=op(&op(&p,9,true),8,true);
 assert_eq!(p,fock(0,3,&o).into_iter().map(|(m,c)|(m,-4*c)).collect());
 println!("PASS {n} signed left/right oscillator cells across 256 left masks and 5 right spectators; P0 checked throughout; physical S8 S9 hits −4 at b192,u3");
}
