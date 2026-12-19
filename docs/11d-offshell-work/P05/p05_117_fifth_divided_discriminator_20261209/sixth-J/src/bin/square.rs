use std::fs;
const N:usize=256;
fn s(i:u32)->i64{if i%2==0{1}else{-1}}
fn h(i:usize)->i64{s((i.min(15-i)&5).count_ones())}
fn mul(a:&[i64],b:&[i64])->Vec<i64>{let mut c=vec![0;N*N];for i in 0..N{for j in 0..N{let x=a[i*N+j];if x==0{continue;}for k in 0..N{c[i*N+k]+=x*b[j*N+k];}}}c}
fn tr(a:&[i64],b:&[i64])->i128{(0..N*N).map(|i|i128::from(a[i])*i128::from(b[(i%N)*N+i/N])).sum()}
fn main(){
let a:Vec<_>=std::env::args().collect();let mut j=vec![0i64;N*N];let mut k=vec![0i64;N*N];
for l in fs::read_to_string(&a[1]).unwrap().lines(){
let v:Vec<i64>=l.split_whitespace().map(|x|x.parse().unwrap()).collect();if v[0]!=0{break;}let m=v[4] as u16;let mut w=Vec::new();for b in 0..8{if m>>b&1!=0{w.push(b);}if m>>(15-b)&1!=0{w.push(15-b);}}
let inv=w.iter().enumerate().map(|(i,&v)|w[i+1..].iter().filter(|&&u|u<v).count()).sum::<usize>();
let mut factors=Vec::new();for b in 0..8{let lo=m>>b&1!=0;let hi=m>>(15-b)&1!=0;if lo||hi{factors.push((b,lo,hi));}}
for i in 0..N{let mut x=i;let mut c=v[5]*s(inv as u32);
for &(b,l,h1) in factors.iter().rev(){let mask=1usize<<b;let pop=x&mask!=0;match(l,h1){
 (true,true)=>{c*=if pop{h(b)}else{-h(b)};},
 (true,false) if !pop=>{c*=s((x&(mask-1)).count_ones());x^=mask;},
 (false,true) if pop=>{c*=2*h(b)*s((x&(mask-1)).count_ones());x^=mask;},
 _=>{c=0;break;}
}}
j[x*N+i]+=c;}
}
for l in fs::read_to_string(&a[2]).unwrap().lines().skip(1){let v:Vec<i64>=l.split_whitespace().map(|x|x.parse().unwrap()).collect();k[v[0]as usize*N+v[1]as usize]=v[2];}
let den=2_097_152i128;
assert_eq!(tr(&j,&j),546*N as i128*den*den);assert_eq!(tr(&j,&k),0);
let square=mul(&k,&k);assert_eq!(tr(&j,&square),-105*N as i128*den*4096);
let phase=|x:usize,flip:bool|{let y=x^255;let inv=(0..8).filter(|&i|x>>i&1!=0).map(|i|(y&((1<<i)-1)).count_ones()).sum::<u32>();(s(inv),((if flip{1}else{3})*x.count_ones())%4)};
for f in [false,true]{for x in 0..N{for y in 0..N{let (c,p)=phase(y^255,f);let(d,q)=phase(x,f);let lhs=c*j[(y^255)*N+x];let rhs=d*j[(x^255)*N+y];if p%2!=q%2{assert_eq!((lhs,rhs),(0,0));}else{assert_eq!(lhs*s(p/2),rhs*s(q/2));}}}}
println!("PASS actual K64 integer matrix square: tr_norm(J K²)=-105, J projection -5/26; tr_norm(J²)=546, tr_norm(JK)=0, both opposite graded adjoints entrywise even.");
}
