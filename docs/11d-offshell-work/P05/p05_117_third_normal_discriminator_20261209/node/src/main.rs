use num_bigint::BigInt;
use num_rational::BigRational as Q;
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap as Map, env, fs, process::Command};
type M = [[i64; 32]; 32];
fn q(n: i64) -> Q {
    Q::from_integer(n.into())
}
fn s(n: u32) -> i64 {
    1 - 2 * (n % 2) as i64
}
fn h(i: usize) -> i64 {
    s((i & 5).count_ones())
}
fn mat(f: impl Fn(usize, usize) -> i64) -> M {
    std::array::from_fn(|i| std::array::from_fn(|j| f(i, j)))
}
fn mul(a: &M, b: &M) -> M {
    mat(|i, j| (0..32).map(|k| a[i][k] * b[k][j]).sum())
}
fn pin(f: &str, h: &str) -> Vec<u8> {
    let b = fs::read(f).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), h);
    b
}
fn put<K: Ord + Copy>(r: &mut Map<K, Q>, k: K, x: Q) {
    if x == q(0) {
        return;
    }
    let y = r.entry(k).or_insert_with(|| q(0));
    *y += x;
    if *y == q(0) {
        r.remove(&k);
    }
}
fn g(i: usize, u: u8) -> Option<(u8, i64)> {
    let j = i.min(15 - i);
    let bit = 1 << j;
    if (u & bit != 0) != (i < 8) {
        return None;
    }
    Some((
        u ^ bit,
        s((u & (bit - 1)).count_ones()) * if i < 8 { -2 * h(j) } else { 1 },
    ))
}
fn spin(n: &M, u: u8) -> Map<u8, Q> {
    let mut out = Map::new();
    for i in 0..16 {
        for j in 0..16 {
            let c = n[j][i];
            if c == 0 {
                continue;
            }
            if let Some((v, d)) = g(15 - i, u) {
                if let Some((w, e)) = g(j, v) {
                    put(&mut out, w, q(-c * h(i) * d * e) / q(4));
                }
            }
        }
    }
    out
}
fn sg_between(m: u16, i: usize, j: usize) -> i64 {
    let lo = i.min(j);
    let hi = i.max(j);
    s((m & (((1u16 << hi) - 1) ^ ((1u16 << (lo + 1)) - 1))).count_ones())
}
type K = (u8, u8, u8, u16);
type Row = Map<K, Q>;
struct Act {
    n: M,
    st: Vec<Map<u8, Q>>,
}
impl Act {
    fn new(n: M) -> Self {
        let mut st = vec![Map::new(); 256];
        for v in 0..=255u8 {
            for (u, c) in spin(&n, v) {
                st[u as usize].insert(v, c);
            }
        }
        Self { n, st }
    }
    fn back(&self, x: Row) -> Row {
        let mut y = Row::new();
        for ((p, r, u, m), x) in x {
            for (&v, a) in &self.st[u as usize] {
                put(&mut y, (p, r, v, m), a * &x);
            }
            for i in 0..16 {
                if m >> i & 1 == 0 {
                    continue;
                }
                for j in 0..16 {
                    let c = self.n[i][j];
                    if c == 0 {
                        continue;
                    }
                    if i == j {
                        put(&mut y, (p, r, u, m), q(c) * &x);
                    } else if m >> j & 1 == 0 {
                        put(
                            &mut y,
                            (p, r, u, m ^ (1 << i) ^ (1 << j)),
                            q(c * sg_between(m, i, j)) * &x,
                        );
                    }
                }
            }
        }
        y
    }
}
fn main(){
 let a:Vec<_>=env::args().collect();let raw=pin(&a[1],"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
 let ga=|v:usize|mat(|i,j|{let p=72+2*(1024*v+32*i+j);i16::from_le_bytes([raw[p],raw[p+1]])as i64});let a0=ga(0);let rt=Act::new(mul(&a0,&ga(7)));
 let d:serde_json::Value=serde_json::from_slice(&pin(&a[2],"526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b")).unwrap();
 let mut row=Row::new();let mut eligible=0;for z in d["literal_read"].as_array().unwrap(){let r=z[0].as_u64().unwrap()as u8;let u=z[1].as_u64().unwrap()as u8;let mo=z[2].as_u64().unwrap()as u16;let w=Q::new(z[3].as_str().unwrap().parse().unwrap(),z[4].as_str().unwrap().parse().unwrap());
 let rs=[0usize,3,13,14];let mask=rs.iter().fold(0u16,|m,i|m|(1<<i));if r>2||mo&mask!=mask{continue}eligible+=1;
 let mut m=mo^mask;let mi=m;let mut b=9u8;let mut coeff=1;
 for &i in &rs{let p=15-i;let bit=1u8<<p.min(15-p);assert_eq!(b&bit==0,p<8);let op=if p<8{1}else{2*h(p)};
 coeff*=s((m&((1u16<<i)-1)).count_ones())*s(b.count_ones()+u.count_ones())*s((b&(bit-1)).count_ones())*op*h(i)*a0[i][i];
 b^=bit;m^=1<<i;}assert_eq!(b,6);assert_eq!(m,mo);put(&mut row,(3,r+2,u,mi),w*q(coeff)/q(16));}
 let seeds=rt.back(rt.back(row));pin(&a[3],"8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796");let buf=Command::new("gzip").args(["-dc",&a[3]]).output().unwrap();assert!(buf.status.success());let (_,v)=std::str::from_utf8(&buf.stdout).unwrap().split_once("\"entries\":[[").unwrap();let(mut hits,mut value)=(0,q(0));
 for t in v.strip_suffix("]]}").unwrap().split("],["){if !t.starts_with("3,"){continue}let (a,t)=t.split_once(",[").unwrap();let a:Vec<u8>=a.split(',').map(|x|x.parse().unwrap()).collect();let (m,t)=t.split_once("],").unwrap();let m=m.split(',').filter(|x|!x.is_empty()).fold(0,|m,x|m|(1<<x.parse::<u16>().unwrap()));if let Some(c)=seeds.get(&(3,a[1],a[2],m)){let(n,d)=t.split_once(',').unwrap();hits+=1;value+=c*Q::new(n.parse().unwrap(),d.parse().unwrap());}}
 // x^2 lambda is R^2/2. Six axis insertions at Gamma0 scaled to square -2 supply (-2)^3.
 let scaled=value*q(-4);
 println!("positive raw L44 (pre-Reynolds) [out 6,in 9], k=3 six-down split EXACTLY 4 left theta + 2 lambda. Gamma0 normalized square -2. eligible detector addresses {eligible}, merged signed seed requests {}, nonzero source hits {hits}. Value = {scaled}.",seeds.len());
 println!("This is one contribution at one raw axis, not b3, not a complete node, and not a reciprocal defect.");
}
