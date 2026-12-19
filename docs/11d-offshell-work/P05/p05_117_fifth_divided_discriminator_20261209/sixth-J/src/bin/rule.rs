use num_bigint::BigInt as Z;
use num_rational::BigRational as R;
use num_traits::{Zero,One};
use std::{fs,collections::BTreeSet};
const P:i64=65521;
fn inv(x:i64)->i64{let(mut a,mut b,mut t)=(x,P-2,1);while b!=0{if b%2==1{t=t*a%P}a=a*a%P;b/=2;}t}
fn exps(ix:usize,d:u8,e:&mut[u8;9],all:&mut Vec<[u8;9]>){
 if ix==8{e[ix]=d; let delta=|k:usize|e[1+2*k] as i32-e[2+2*k] as i32;if delta(0)==0 && delta(1)==delta(2)&&delta(1)==delta(3){all.push(*e)}return}
 for k in 0..=d{e[ix]=k;exps(ix+1,d-k,e,all);}
}
fn main(){let a:Vec<_>=std::env::args().collect();let d=a[1].parse::<u8>().unwrap();assert!(d==6);let s=fs::read_to_string(&a[2]).unwrap();
 let old:BTreeSet<usize>=fs::read_to_string(&a[3]).unwrap().split_whitespace().map(|x|x.parse().unwrap()).collect();
 let mut e=vec![];exps(0,d,&mut[0u8;9],&mut e);
 let mut grid=vec![];let mut raw=vec![];
 for t in s.lines().skip(usize::from(d==6)){let t=t.split_whitespace().map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>();let j=usize::from(d==6);
 let v=&t[j..j+9];let mut h=[0i64;9]; h[0]=v[0];for k in 0..4{h[1+2*k]=v[1+2*k]+v[2+2*k];h[2+2*k]=2*(v[2+2*k]-v[1+2*k]);}
 let row=e.iter().map(|f|h.iter().zip(f).map(|(x,z)|x.pow(*z as u32)).product::<i64>()).collect::<Vec<_>>();grid.push(row);
 raw.push((v.to_vec(),if d==8 {R::new(t[9].into(),t[10].into())}else{R::zero()}));}
 let mut order=(0..grid.len()).collect::<Vec<_>>();order.sort_by_key(|&i|(!old.contains(&i),raw[i].0.iter().filter(|&&x|x!=0).count(),i));
 let n=e.len();let mut piv:Vec<Option<Vec<i64>>>=vec![None;n];let mut ids=vec![];
 for i in order{let mut v:Vec<_>=grid[i].iter().map(|&x|x.rem_euclid(P)).collect();
 for c in 0..n{let x=v[c];if x==0{continue}if let Some(p)=&piv[c]{for j in c..n{v[j]=(v[j]-x*p[j]).rem_euclid(P)}}else{let f=inv(x);for j in c..n{v[j]=v[j]*f%P;}piv[c]=Some(v);ids.push(i);break}}}
 let mut aq:Vec<Vec<R>>=grid.iter().map(|v|v.iter().map(|&x|R::from_integer(x.into())).collect()).collect();let mut er=0;for c in 0..n{if let Some(i)=(er..aq.len()).find(|&i|!aq[i][c].is_zero()){aq.swap(er,i);let d=aq[er][c].clone();for x in &mut aq[er][c..]{*x/=&d;}let b=aq[er].clone();for r in er+1..aq.len(){if aq[r][c].is_zero(){continue;}let z=aq[r][c].clone();for t in c..n{aq[r][t]-=&z*&b[t];}}er+=1;}}assert_eq!(er,ids.len());eprintln!("exact rational candidate rank {er}/{}",n);
 let m=ids.len();let mut mom=vec![];
 for (j,t) in e.iter().enumerate(){let mut mu=R::from_integer((-2i64).pow(u32::from(d/2)).into());
 for k in 0..d/2{mu/=Z::from(9+2*k);}
 if t[0]%2!=0{mu=R::zero();}else{for h in 0..t[0]/2{mu*=Z::from(1+2*h)}}
 for k in 0..4{let x=t[1+2*k];if x!=t[2+2*k]{mu=R::zero();break}for h in 1..=x{mu*=Z::from(2*h);}}
 if d==8 {let b:R=raw.iter().enumerate().filter(|(i,_)|grid[*i][j]!=0).map(|(i,x)|&x.1*Z::from(grid[i][j])).sum(); assert_eq!(mu,b,"moment {:?}",t);}
 mom.push(mu);}
 let mut mat:Vec<Vec<R>>=(0..n).map(|r|ids.iter().map(|&i|R::from_integer(grid[i][r].into())).chain(std::iter::once(mom[r].clone())).collect()).collect();
 for k in 0..m{let j=(k..n).find(|&i|!mat[i][k].is_zero()).unwrap();mat.swap(k,j);let x=mat[k][k].clone();for a in &mut mat[k][k..]{*a/=&x;}
 for i in 0..n{if i==k||mat[i][k].is_zero(){continue}let c=mat[i][k].clone();for j in k..=m{let z=&c*&mat[k][j];mat[i][j]-=z;}}}
 let ws=(0..m).map(|i|mat[i][m].clone()).collect::<Vec<_>>();for i in m..n{assert!(mat[i][m].is_zero())}
 for j in 0..n{let got:R=ids.iter().zip(&ws).map(|(&i,w)|w*Z::from(grid[i][j])).sum();assert_eq!(got,mom[j]);}
let id0=ids.iter().position(|&x|x==0).unwrap();let j=e.iter().position(|&x|x==[6,0,0,0,0,0,0,0,0]).unwrap();let c=&ws[id0]*Z::from(grid[0][j]);assert!(!c.is_zero());assert_ne!(&mom[j]-&c,mom[j]);assert_ne!(&mom[j]-c*Z::from(2),mom[j]);eprintln!("node0 weight omission and sign each change analytic e0^6 moment");
 let mut out=String::new();let mut fresh=vec![];for (&i,w) in ids.iter().zip(&ws){if !w.is_zero(){out+=&format!("{}\t{}\t{}\n",i,w.numer(),w.denom());if !old.contains(&i){fresh.push(i);}}}
 fs::write(&a[4],out).unwrap();println!("d={d} nmonomials={n} rank={m} nweights={} nnew={} new={fresh:?} all exact moments verified",ws.iter().filter(|u|!u.is_zero()).count(),fresh.len());let _=R::one();
}
