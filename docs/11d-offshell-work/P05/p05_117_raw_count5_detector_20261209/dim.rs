use std::collections::BTreeMap as M;
type Ch=M<i64,i64>;
fn enc(w:[i64;4])->i64{w.into_iter().rev().fold(0,|a,b|128*a+b)}
fn mul(a:&Ch,b:&Ch)->Ch{let mut o=M::new();for (i,u) in a{for(j,v)in b{*o.entry(i+j).or_insert(0)+=u*v;}}o}
fn power(w:&[i64],d:usize,ext:bool)->Ch{
 fn go(w:&[i64],j:usize,d:usize,e:bool,n:i64,o:&mut Ch){if d==0{*o.entry(n).or_insert(0)+=1;return}for i in j..w.len(){go(w,i+usize::from(e),d-1,e,n+w[i],o);}}
 let mut o=M::new();go(w,0,d,ext,0,&mut o);o
}
fn main(){
 let s:Vec<[i64;4]>=(0..16u32).map(|i|std::array::from_fn(|j|if i>>j&1==1{1}else{-1})).collect();let u:Vec<_>=s.iter().copied().map(enc).collect();
 let mut spin:Ch=[(enc([-4,0,0,0]),1)].into();
 for &w in s.iter().filter(|w|w[0]==1) {spin=mul(&spin,&[(0,1),(enc(w),1)].into());}
 assert_eq!(spin.values().sum::<i64>(),256);
 let v:Vec<_>=std::iter::once(0).chain((0..4).flat_map(|i|[-2,2].map(move |x|enc(std::array::from_fn(|j|if i==j{x}else{0}))))).collect();
 let vec:Vec<_>=[(2,0),(-2,0)].into_iter().chain(v.iter().map(|&x|(0,x))).collect();
 let mut numer=vec![(0,0,0,1)];for &(b,x) in &vec{numer.push((2,b,x,-1));numer.push((4,b,x,1));}
 for (i,&(b,x)) in vec.iter().enumerate(){for &(c,y) in &vec[i+1..]{numer.push((4,b+c,x+y,1));}}
 let rho=[7,5,3,1];let mut weyl=vec![];
 for a in 0..4{for b in 0..4{for c in 0..4{for d in 0..4{
 let q=[a,b,c,d];if (0..4).any(|i|(i+1..4).any(|j|q[i]==q[j])){continue}
 let parity=(0..4).map(|i|(i+1..4).filter(|&j|q[i]>q[j]).count()).sum::<usize>();
 for f in 0..16u32{let k=enc(std::array::from_fn(|j|rho[j]-rho[q[j]]*if f>>j&1==0{1}else{-1}));weyl.push((k,if (parity+f.count_ones()as usize)%2==0{1}else{-1}));}
 }}}}
 let us:Vec<_>=(0..=5).map(|d|power(&u,d,false)).collect();
 for count in [3i64,5]{
  for g in [0i64,1,2,3,4]{
   let mut out=vec![];
   for r in 0..=g.min(count){
    let mut gr=Ch::new();
    for &(d,b,x,s) in &numer{let dr=(d-b)/2;let(a,rr)=(g-r-(d-dr),r-dr);if a<0||rr<0{continue}
      for (k,n) in mul(&us[a as usize],&us[rr as usize]){*gr.entry(k+x).or_insert(0)+=s*n;}
    }
    assert!(gr.values().all(|&x|x>=0));
    let lam:i64=gr.values().sum();
    let p=mul(&mul(&spin,&power(&u,(count-r)as usize,true)),&gr);
    let full=mul(&p,&spin);let mut mults=vec![];for nu in [[0;4],[4,0,0,0],[2,2,2,0]]{
     mults.push(weyl.iter().map(|&(k,s)|s*p.get(&(k+enc(nu))).unwrap_or(&0)).sum::<i64>());
    }
    let f:[i64;2]=[[4,0,0,0],[2,2,2,0]].map(|nu|weyl.iter().map(|&(k,s)|s*full.get(&(k+enc(nu))).unwrap_or(&0)).sum());out.push((lam,mults,f));
   }
   println!("count {count}, ghost {g}: {out:?}");
  }
 }
}
