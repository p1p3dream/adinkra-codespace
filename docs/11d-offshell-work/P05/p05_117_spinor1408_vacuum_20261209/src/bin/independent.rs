use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, fs, path::Path, process::Command};
const P: i64 = 65521;
const C: i64 = 41224;
fn md(x: i64) -> i64 {
    x.rem_euclid(P)
}
fn sign(x: usize) -> i64 {
    1 - 2 * (x.count_ones() as i64 % 2)
}
fn pow(mut x: i64, mut n: i64) -> i64 {
    let mut y = 1;
    while n > 0 {
        if n & 1 != 0 {
            y = md(x * y)
        }
        x = md(x * x);
        n /= 2
    }
    y
}
fn inv(x: i64) -> i64 {
    assert_ne!(md(x), 0);
    pow(x, P - 2)
}
fn fold(m: usize) -> usize {
    m % 256 ^ ((m / 256) as u8).reverse_bits() as usize
}
fn hash(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
struct Scan<'a> {
    b: &'a [u8],
    i: usize,
}
impl Scan<'_> {
    fn ch(&self) -> u8 {
        self.b[self.i]
    }
    fn eat(&mut self, c: u8) {
        assert_eq!(self.ch(), c);
        self.i += 1
    }
    fn num(&mut self) -> i64 {
        let s = if self.ch() == b'-' {
            self.i += 1;
            -1
        } else {
            1
        };
        let mut x = 0;
        assert!(self.ch().is_ascii_digit());
        while self.ch().is_ascii_digit() {
            x = md(10 * x + (self.ch() - b'0') as i64);
            self.i += 1
        }
        md(s * x)
    }
}
type Key = (u8, u8, u8, u8);
#[derive(Default)]
struct Bank {
    raw: BTreeMap<(u8, u8, u8), Vec<(u16, i64)>>,
    dp: BTreeMap<(u8, i64), Vec<u16>>,
    cache: BTreeMap<Key, i64>,
    visits: u64,
}
fn weights(t: u8, par: i64) -> Vec<u16> {
    let mut z = vec![0u16; 65536];
    z[0] = inv(65536) as u16;
    assert_eq!(z[0], 61153);
    for mask in 1..65536usize {
        let j = mask.trailing_zeros() as usize;
        let k = 15 - j;
        let b = k.min(j);
        let n = mask ^ (1 << j);
        let w = t as usize ^ fold(mask);
        let p = sign(w) * par;
        let h = sign(b & 5);
        let other = if n >> k & 1 != 0 {
            p * h * sign(n % (1 << k)) * z[n ^ (1 << k)] as i64
        } else {
            0
        };
        let gm = if ((w >> b & 1) != 0) == (j < 8) {
            sign(w % (1 << b)) * if j < 8 { 2 * h } else { 1 }
        } else {
            0
        };
        z[mask] = md(-(other + C * gm * z[n] as i64) * p * sign(n % (1 << j))) as u16;
    }
    z
}
impl Bank {
    fn val(&mut self, k: Key) -> i64 {
        if let Some(&v) = self.cache.get(&k) {
            return v;
        }
        let (r, t, u, w) = k;
        let mut z = 0;
        if let Some(s) = self.raw.get(&(r, u, t ^ w)) {
            let par = sign(u as usize);
            let d = self.dp.entry((t, par)).or_insert_with(|| weights(t, par));
            for &(m, x) in s {
                z += d[m as usize] as i64 * x;
                self.visits += 1
            }
        }
        let z = md(z);
        self.cache.insert(k, z);
        z
    }
}
fn det(a: &[Vec<i64>]) -> i64 {
    let mut a = a.to_owned();
    let n = a.len();
    let mut d = 1;
    for j in 0..n {
        let Some(i) = (j..n).find(|&i| a[i][j] != 0) else {
            return 0;
        };
        if i != j {
            a.swap(i, j);
            d = -d
        }
        d = md(d * a[j][j]);
        let iv = inv(a[j][j]);
        for i in j + 1..n {
            let v = md(a[i][j] * iv);
            for k in j..n {
                a[i][k] = md(a[i][k] - v * a[j][k]);
            }
        }
    }
    d
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    let dir = Path::new(&a[1]);
    let st = dir.join("j2-stencils");
    let man = fs::read(st.join("audit.json")).unwrap();
    assert_eq!(
        hash(&man),
        "b19c0d9b4be77b2813b68173c09556e0668f002584ccfb0ed589a92d6ae18e43"
    );
    let man: Value = serde_json::from_slice(&man).unwrap();
    let seed = hash(&fs::read(&a[2]).unwrap());
    assert_eq!(
        seed,
        "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796"
    );
    let tab = fs::read(&a[3]).unwrap();
    assert_eq!(
        hash(&tab),
        "7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1"
    );
    let z: Value = serde_json::from_slice(&tab).unwrap();
    let tab = &z["center"];
    let cp = Command::new("gzip").args(["-dc", &a[2]]).output().unwrap();
    assert!(cp.status.success());
    let b = cp.stdout;
    let key = b"\"entries\":[";
    let mut s = Scan {
        b: &b,
        i: b.windows(key.len()).position(|w| w == key).unwrap() + key.len(),
    };
    let mut bank = Bank::default();
    let mut total = 0;
    while s.ch() == b'[' {
        s.eat(b'[');
        let o = s.num();
        s.eat(b',');
        let r = s.num();
        s.eat(b',');
        let u = s.num();
        s.eat(b',');
        s.eat(b'[');
        let mut m = 0usize;
        while s.ch() != b']' {
            let i = s.num();
            assert!(i < 16 && m & (1 << i) == 0);
            m |= 1 << i;
            if s.ch() != b',' {
                break;
            }
            s.eat(b',')
        }
        s.eat(b']');
        s.eat(b',');
        let x = s.num();
        s.eat(b',');
        let y = s.num();
        s.eat(b']');
        assert_eq!(md(2 * o), md(r + 11 - m.count_ones() as i64));
        assert!(r <= 4 && u < 256);
        bank.raw
            .entry((r as u8, u as u8, fold(m) as u8))
            .or_default()
            .push((m as u16, md(x * inv(y))));
        total += 1;
        if s.ch() != b',' {
            break;
        }
        s.eat(b',')
    }
    s.eat(b']');
    assert_eq!(total, 216712);
    let mut matrix = vec![];
    let mut length = 0;
    for row in man["results"].as_array().unwrap() {
        let v: Vec<u8> = serde_json::from_value(row["r_t_u"].clone()).unwrap();
        let (r, t, u) = (v[0], v[1], v[2]);
        let y = sign(t as usize);
        let tp = &tab[1][u as usize];
        let up = &tab[2][t as usize];
        let wp = &tab[3][128];
        let centerphase = md(pow(-C, (t.count_ones() + u.count_ones()) as i64)
            * md((if (r as u32 + t.count_ones() * u.count_ones()) % 2 == 0 {
                1
            } else {
                -1
            }) * md(tp[1].as_i64().unwrap() * up[1].as_i64().unwrap()))
            * wp[1].as_i64().unwrap());
        let mut line = vec![
            md(y * bank.val((r, t, u, 128))),
            md(md(y * C * centerphase)
                * bank.val((
                    4 - r,
                    tp[0].as_u64().unwrap() as u8,
                    up[0].as_u64().unwrap() as u8,
                    wp[0].as_u64().unwrap() as u8,
                ))),
        ];
        for i in 0..2 {
            let raw = fs::read(st.join(row["minus_plus_export"][i].as_str().unwrap())).unwrap();
            assert_eq!(hash(&raw), row["minus_plus_hash"][i].as_str().unwrap());
            assert_eq!(
                raw.len(),
                6 * row["minus_plus_lengths"][i].as_u64().unwrap() as usize
            );
            let mut prev = None;
            let mut z = 0;
            for h in raw.chunks_exact(6) {
                let k = (h[0], h[1], h[2], h[3]);
                assert!(prev.is_none_or(|v| v < k));
                prev = Some(k);
                let x = u16::from_le_bytes([h[4], h[5]]) as i64;
                assert!((1..P).contains(&x));
                z += x * bank.val(k);
                length += 1
            }
            line.push(md(z));
        }
        matrix.push(line);
    }
    let prior: Value = serde_json::from_slice(&fs::read(dir.join("rank.json")).unwrap()).unwrap();
    assert_eq!(json!(matrix), prior["matrix"]);
    let d = det(&matrix);
    let mut alt = matrix.clone();
    alt.swap(0, 3);
    assert_eq!(det(&alt), md(-d));
    assert_ne!(d, 0);
    assert_eq!(json!(d), prior["determinant_mod_65521"]);
    println!(
        "{}",
        json!({"method":"P0 C_j annihilator triangular mask recurrence from normalized vacuum unit; independent signed lists; original seed streamed; Gaussian determinant","seed":seed,"seed_entries":total,"rail_entries":length,"seed_summands_visited":bank.visits,"leaf_values":bank.cache.len(),"vacuum_sectors":bank.dp.len(),"matrix":matrix,"prime":P,"determinant":d,"row_swap_control":md(-d),"status":"independent four-column minor only"})
    );
}
