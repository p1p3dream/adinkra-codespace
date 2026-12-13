use num_bigint::BigInt as Z;
use num_integer::Integer;
use num_traits::Zero;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{array::from_fn, collections::HashMap, fs, process::Command, time::Instant};

use num_traits::ToPrimitive;
use std::hash::{Hasher,BuildHasherDefault};
#[derive(Default)] struct H(u64);
impl Hasher for H{#[inline] fn finish(&self)->u64{self.0} #[inline] fn write(&mut self,b:&[u8]){for v in b {self.write_u8(*v)}} #[inline] fn write_u64(&mut self,x:u64){self.0=(self.0.rotate_left(7)^x).wrapping_mul(0x517cc1b727220a95)} #[inline] fn write_u8(&mut self,x:u8){self.write_u64(x as u64)} #[inline] fn write_u16(&mut self,x:u16){self.write_u64(x as u64)} #[inline] fn write_usize(&mut self,x:usize){self.write_u64(x as u64)}}
type Map<K,V>=HashMap<K,V,BuildHasherDefault<H>>;
#[derive(Clone,Copy,Default,PartialEq,Eq)] struct Pair(i128,i128);
impl Pair{#[inline] fn ax(&mut self,o:Self,c:i64){self.0+=o.0*(c as i128);self.1+=o.1*(c as i128);} fn to_z(self)->Z { Z::from(self.0)+(Z::from(self.1)<<60usize) } }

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
fn osc(i: usize, u: u8) -> Option<(u8, i64)> {
    let b = 1 << i.min(15 - i);
    if (u & b != 0) != (i < 8) {
        None
    } else {
        Some((
            u ^ b,
            sign((u & (b - 1)).count_ones()) * if i < 8 { -2 * h(i) } else { 1 },
        ))
    }
}
type Adr = (u8, u8, u8, u16);
type Key = (u8, u8, u16, u16, u8);
fn add<K: std::hash::Hash + Eq>(b: &mut Map<K, Z>, k: K, v: Z) {
    *b.entry(k).or_default() += v
}
fn pin(file: &str, sha: &str) -> Vec<u8> {
    let b = fs::read(file).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), sha);
    b
}
struct Act {
    spin: Vec<Vec<(u8, i64)>>,
    ext: Vec<Vec<(usize, i64)>>,
}
impl Act {
    fn new(a: M) -> Self {
        let mut spin = vec![vec![]; 256];
        for u in 0..=255u8 {
            let mut row = Map::default();
            for i in 0..16 {
                for j in 0..16 {
                    if a[j][i] == 0 {
                        continue;
                    }
                    if let Some((v, d)) = osc(15 - i, u) {
                        if let Some((w, e)) = osc(j, v) {
                            *row.entry(w).or_default() += -a[j][i] * h(i) * d * e;
                        }
                    }
                }
            }
            for (w, c) in row {
                if c != 0 {
                    spin[w as usize].push((u, c));
                }
            }
        }
        let ext = (0..16)
            .map(|i| {
                (0..16)
                    .filter_map(|j| {
                        if a[i][j] != 0 {
                            Some((j, a[i][j]))
                        } else {
                            None
                        }
                    })
                    .collect()
            })
            .collect();
        Self { spin, ext }
    }
}

#[derive(Default)] struct Cache {nz:Map<u64,Pair>, zero:std::collections::HashSet<u64,BuildHasherDefault<H>>}
impl Cache{
 fn len(&self)->usize{self.nz.len()+self.zero.len()}
 fn get(&self,k:u64)->Option<Pair>{if self.zero.contains(&k){Some(Pair::default())}else{self.nz.get(&k).copied()}}
 fn put(&mut self,k:u64,v:Pair){if v==Pair::default(){if self.zero.len()>5000000{self.zero.clear();}self.zero.insert(k);}else{if self.nz.len()>1500000{self.nz.clear();}self.nz.insert(k,v);}}
}
fn read(
    k: Adr,
    i: usize,
    j: usize,
    ac: &[Act; 2],
    cache: &mut Cache,
    data: &Map<Adr, Pair>,
) -> Pair {
    if i + j == 0 {
        return data.get(&k).cloned().unwrap_or_default();
    }
    let ck=((((u64::from(k.0)*5+u64::from(k.1))*256+u64::from(k.2))*65536+u64::from(k.3))*5+(i as u64))*5+j as u64; if let Some(a) = cache.get(ck) {
        return a.clone();
    }
    let (n, r, u, m) = k;
    let (a, y, z) = if i > 0 { (0, i - 1, j) } else { (1, 0, j - 1) };
    let mut total = Pair::default();
    for &(v, c) in &ac[a].spin[u as usize] {
        total.ax(read((n,r,v,m),y,z,ac,cache,data),c);
    }
    for t in 0..16 {
        if m >> t & 1 == 0 {
            continue;
        }
        for &(o, c) in &ac[a].ext[t] {
            if t == o {
                total.ax(read(k,y,z,ac,cache,data),4*c);
            } else if m >> o & 1 == 0 {
                let lo = t.min(o);
                let hi = t.max(o);
                let sg = sign((m & (((1u16 << hi) - 1) ^ ((1u16 << (lo + 1)) - 1))).count_ones());
                total.ax(read((n,r,u,m^(1<<t)^(1<<o)),y,z,ac,cache,data),4*c*sg);
            }
        }
    }
    cache.put(ck,total);
    total
}
fn lc(dx: usize, dy: usize, i: usize, j: usize, r: i64, c: i64, d: i64, q: i64) -> i64 {
    if i > dx || j > dy {
        return 0;
    }
    let mut total = 0;
    for n in 0..=(dx - i).min(dy - j) {
        total += bin(4 - r - j as i64, n)
            * pw(q, n)
            * bin(r - i as i64 - n as i64, dx - i - n)
            * pw(c, dx - i - n)
            * bin(4 - r - j as i64 - n as i64, dy - j - n)
            * pw(d, dy - j - n);
    }
    total * sign((dy + j) as u32)
}
