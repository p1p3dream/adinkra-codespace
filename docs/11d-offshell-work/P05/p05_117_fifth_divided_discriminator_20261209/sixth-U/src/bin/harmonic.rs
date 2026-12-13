use num_bigint::BigInt as Z;
use num_integer::Integer;
use num_traits::Zero;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{array::from_fn, collections::HashMap as Map, fs, process::Command, time::Instant};
const C: i64 = 1572864;
fn pw(x: i64, n: usize) -> i64 {
    x.pow(n as u32)
}
fn fac(n: usize) -> i64 {
    (1..=n as i64).product()
}
fn bin(n: i64, k: usize) -> i64 {
    (0..k).map(|i| n - i as i64).product::<i64>() / fac(k)
}
fn zi(x: i64) -> Z {
    Z::from(x)
}
fn sign(p: u32) -> i64 {
    1 - 2 * (p % 2) as i64
}
fn h(i: usize) -> i64 {
    sign((i & 5).count_ones())
}
type M = [[i64; 16]; 16];
fn m(g: impl Fn(usize, usize) -> i64) -> M {
    from_fn(|i| from_fn(|j| g(i, j)))
}
fn mul(a: &M, b: &M) -> M {
    m(|i, j| (0..16).map(|k| a[i][k] * b[k][j]).sum())
}

fn pin(p:&str,s:&str)->Vec<u8>{let v=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&v)),s);v}
include!("../khat.rs");
fn main(){let ar:Vec<_>=std::env::args().collect();let pack=pin(&ar[1],"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
    let g: Vec<M> = (0..11)
        .map(|s| {
            m(|i, j| {
                let b = 72 + 2 * (1024 * s + 32 * i + j);
                i16::from_le_bytes([pack[b], pack[b + 1]]) as i64
            })
        })
        .collect();
    let op = |i, j| mul(&g[i], &g[j]);
    let zz = m(|_, _| 0);
    let mut axs = vec![(g[0], op(0, 7), m(|i, j| -op(0, 2)[i][j]), 0, 0)];
    for k in 2..=5 {
        for t in [-2, 2] {
            let a = m(|i, j| g[k][i][j] + t * g[k + 5][i][j]);
            let (u, v, c, d) = if k == 2 {
                (zz, zz, 1, t)
            } else {
                let (aa, b, dd, e) = (op(k, 7), op(7, k + 5), op(2, k), op(2, k + 5));
                (
                    m(|i, j| aa[i][j] - t * b[i][j]),
                    m(|i, j| dd[i][j] + t * e[i][j]),
                    0,
                    0,
                )
            };
            axs.push((a, u, v, c, d));
        }
    }
 type F=std::collections::BTreeMap<u16,i64>;
 let qs=axs.iter().map(|v|mul(&v.0,&v.0)[0][0]).collect::<Vec<_>>();
 let w=|v:[i64;9]|->F{
   let a=m(|r,c| (0..9).map(|i|v[i]*axs[i].0[r][c]).sum());
   let k=kh(&a,&axs,&qs);let mut f=F::new();
   for (&x,&b)in &k{for (&y,&c)in k.range(..x){if x&y!=0{continue}
    let mut bits=x;let mut inv=0;while bits!=0{let bit=bits&bits.wrapping_neg();inv+=(y&(bit-1)).count_ones();bits^=bit;}
    *f.entry(y|x).or_default()+=2*b*c*sign(inv);}}f.retain(|_,v|*v!=0);f};
 fn add(x:&mut F,y:&F,c:i64){for (&m,&n)in y{*x.entry(m).or_default()+=c*n;}}
 let single=|i:usize|from_fn(|j|i64::from(i==j));let ws:Vec<_>=(0..9).map(|i|w(single(i))).collect();
 let lap=|v:[i64;9]|{let w0=w(v);let mut l=F::new();for j in 0..9{let f=2/qs[j];let mut z=v;z[j]+=1;add(&mut l,&w(z),f);z[j]-=2;add(&mut l,&w(z),f);add(&mut l,&ws[j],-2*f);add(&mut l,&w0,-2*f);}l};
 // lap(v) is 2*Delta W(v); exact quadratic polarization. l2 is 2*Delta^2 W.
 let ls:Vec<_>=(0..9).map(|i|lap(single(i))).collect();let mut l2=F::new();for i in 0..9{add(&mut l2,&ls[i],2/qs[i]);}
 let mut cross=vec![];for i in 0..9{for j in i+1..9{let mut v=single(i);v[j]=1;let mut l=lap(v);add(&mut l,&ls[i],-1);add(&mut l,&ls[j],-1);cross.push((i,j,l));}}
 let f=pin("grid.tsv","c2f24bd00b1381c6af2a76cb71ce495f530f92a31bf7360eb196260f5cb7e612");
 let grid=String::from_utf8(f).unwrap().lines().map(|l|{let v:Vec<i64>=l.split_whitespace().take(9).map(|x|x.parse().unwrap()).collect();<[i64;9]>::try_from(v).unwrap()}).collect::<Vec<_>>();
 let mut n=0;let mut mutated=0;
 for row in fs::read_to_string("banks.jsonl").unwrap().lines(){let h:Value=serde_json::from_str(row).unwrap();let id=h["node"].as_u64().unwrap()as usize;let v=grid[id];let q=(0..9).map(|i|qs[i]*v[i]*v[i]).sum::<i64>();let mut l=F::new();
 for i in 0..9{add(&mut l,&ls[i],v[i]*v[i]);}for (i,j,z)in &cross{add(&mut l,z,v[*i]*v[*j]);}
 let mut u=F::new();add(&mut u,&w(v),2288);add(&mut u,&l,-44*q);add(&mut u,&l2,q*q);
 // u scaled 2*DS; operator numerator expected DS=286*2^22
 for x in u.values_mut(){assert_eq!(*x%2,0);*x/=2;}
 u.retain(|_,v|*v!=0);let gcd=u.values().fold(0i64,|a,n|a.gcd(n));assert_eq!(Some(gcd),h["gcd"].as_i64());
 let txt=u.iter().map(|(m,z)|format!("{m}\t{}\n",z/gcd)).collect::<String>();assert_eq!(format!("{:x}",Sha256::digest(txt)),h["sha256"].as_str().unwrap());
 fs::write(format!("banks/{id}.tsv"),u.iter().map(|(m,n)|format!("{m}\t{n}\n")).collect::<String>()).unwrap();if q!=0&&l.values().any(|v|*v!=0){mutated+=1}n+=1;}assert_eq!(n,77);assert!(mutated>0);println!("PASS 77 exact coefficient-bank digests by quartic harmonic Laplacian of wedge square; {mutated} non-null probes distinguish omitted Laplacian term.");}
