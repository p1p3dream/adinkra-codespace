use std::collections::BTreeMap as M;
type W=[i8;4];
fn add(a:W,b:W)->W{std::array::from_fn(|i|a[i]+b[i])}
fn w(a:&[W],b:&[W])->M<W,i64>{let mut m=M::new();for x in a{for y in b{*m.entry(add(*x,*y)).or_default()+=1;}}m}
fn expand(a:M<W,i64>)->Vec<W>{a.into_iter().flat_map(|(w,n)|{assert!(n>=0);std::iter::repeat_n(w,n as usize)}).collect()}
fn sub(mut a:M<W,i64>,b:&[W])->Vec<W>{for x in b{*a.entry(*x).or_default()-=1;}expand(a)}
fn inv(m:&M<W,i64>)->i64{let p=[3,1,-1,-3];let mut n=0;for a in 0..4{for b in 0..4{for c in 0..4{for d in 0..4{let s=[a,b,c,d];if s.iter().enumerate().any(|(i,k)|s[..i].contains(k)){continue;}
let e=(0..4).map(|i|(i+1..4).filter(|&j|s[i]>s[j]).count()).sum::<usize>();
let z=std::array::from_fn(|i|p[i]-p[s[i]]);n+=m.get(&z).copied().unwrap_or(0)*if e%2==0{1}else{-1};}}}}n}
fn main(){let s=(0..16).map(|k|std::array::from_fn(|i|if k>>i&1==0{-1}else{1})).collect::<Vec<_>>();let mut vx=vec![[0;4]];
for j in 0..4{for a in [-2,2]{let mut x=[0;4];x[j]=a;vx.push(x);}}
let mut a2=vec![];for i in 0..9{for j in i+1..9{a2.push(add(vx[i],vx[j]));}}
let a=sub(w(&vx,&s),&s);let b=sub(w(&a2,&s),&s);let c=sub(w(&b,&[[0;4]]),&a);
let aa=w(&a,&a);let ab=w(&a,&c);assert_eq!(a.len(),128);assert_eq!(c.len(),432);
println!("Per sheet (and odd deck graph): old 128⊗128 GL4 dimension {}, new 128⊗432 dimension {}, total {}", inv(&aa), inv(&ab), inv(&aa)+inv(&ab));
println!("Before A3 roots: old weight-zero {}, new weight-zero {}",aa[&[0;4]],ab[&[0;4]]);
}
