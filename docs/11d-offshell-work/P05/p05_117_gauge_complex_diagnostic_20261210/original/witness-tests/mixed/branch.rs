use std::collections::BTreeMap as M;
type W=[i8;4];
fn add(a:W,b:W)->W{std::array::from_fn(|i|a[i]+b[i])}
fn w(a:&[W],b:&[W])->M<W,i64>{let mut m=M::new();for x in a{for y in b{*m.entry(add(*x,*y)).or_default()+=1;}}m}
fn expand(a:M<W,i64>)->Vec<W>{a.into_iter().flat_map(|(w,n)|{assert!(n>=0);std::iter::repeat_n(w,n as usize)}).collect()}
fn sub(mut a:M<W,i64>,b:&[W])->Vec<W>{for x in b{*a.entry(*x).or_default()-=1;}expand(a)}
fn highest(weights:&[W])->M<W,i64>{
 let mut chars=M::new();for &x in weights{*chars.entry(x).or_insert(0)+=1}
 let mut out=M::new();let rho=[3,1,-1,-3];
 for x in chars.keys().filter(|x|x.windows(2).all(|z|z[0]>=z[1])){
 let mut v=0;for a in 0..4{for b in 0..4{for c in 0..4{for d in 0..4{let s=[a,b,c,d];if (0..4).any(|i|s[..i].contains(&s[i])){continue}
 let parity=(0..4).flat_map(|i|(i+1..4).map(move|j|(i,j))).filter(|&(i,j)|s[i]>s[j]).count()%2;
 let t=std::array::from_fn(|i|x[i]+rho[i]-rho[s[i]]);
 v+= (if parity==0{1}else{-1})*chars.get(&t).copied().unwrap_or(0);}}}}
 assert!(v>=0);if v!=0{out.insert(*x,v);}
 }out
}
fn dimension(x:W)->i64{let(mut a,mut b)=(1,1);for i in 0..4{for j in i+1..4{let k=(j-i) as i64;assert_eq!((x[i]-x[j])%2,0);a*=i64::from((x[i]-x[j])/2)+k;b*=k;}}assert_eq!(a%b,0);a/b}
fn main(){let s=(0..16).map(|k|std::array::from_fn(|i|if k>>i&1==0{-1}else{1})).collect::<Vec<_>>();let mut v=vec![[0;4]];for j in 0..4{for a in [-2,2]{let mut x=[0;4];x[j]=a;v.push(x)}}
 let a=sub(w(&v,&s),&s);let mut vv=vec![];for i in 0..9{for j in i+1..9{vv.push(add(v[i],v[j]))}}
 let c=sub(w(&sub(w(&vv,&s),&s),&[[0;4]]),&a);
 let a=highest(&a);let c=highest(&c);assert_eq!(a.iter().map(|(x,m)|dimension(*x)*m).sum::<i64>(),128);assert_eq!(c.iter().map(|(x,m)|dimension(*x)*m).sum::<i64>(),432);
 let(mut old,mut all,mut cap,mut gmin)=(0,0,0,0);for(k,m)in a{let n=c.get(&k).copied().unwrap_or(0);
 println!("{k:?} {m} {n}");old+=m*m;all+=m*n;cap+=m*m.min(n);gmin=gmin.max((n+m-1)/m);}
 assert_eq!((old,all),(22,28));println!("old={old} mixed={all} max_one_fixed_map_plus_invariant_precomposition={cap} min_fixed_maps_for_full_mixed={gmin}");}
