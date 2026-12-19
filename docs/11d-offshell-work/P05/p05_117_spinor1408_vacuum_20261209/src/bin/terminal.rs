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
    let dir = Path::new(&a[1]);
    let base = Path::new(&a[4]);
    let cb = fs::read(dir.join("combined-40.json")).unwrap();
    assert_eq!(
        hash(&cb),
        "e82a167714d97bd0aae1278d549f26fc5f204893aeb9575c62cf4b467e72f34b"
    );
    let prev: Value = serde_json::from_slice(&cb).unwrap();
    let names: Vec<String> = serde_json::from_value(prev["columns"].clone()).unwrap();
    let pts = [[1u8, 82, 30], [1, 140, 114]];
    let mut all = vec![vec![None; 40]; 2];
    let mut ids = vec![];
    let mut visits = 0;
    for (group, want) in [
        (
            "j2",
            "72ea5c222cd8bcf933812179a719019302b0d328cef4da0af9afcf5e5b75b2a6",
        ),
        (
            "j4",
            "574219b507e31d489e3c7d0aae446268263d9afede831b75af9143b84a3bc1a6",
        ),
        (
            "j6",
            "2429bc62ec2193a5745533e11ab7f91bec63b14f3d474a9b7ead1daadda6ae3d",
        ),
        (
            "j8",
            "11970e1e164ec4707b57ab2a4f737043b6bf19ae3f000090c3a7c910a6cd422e",
        ),
    ] {
        let b = fs::read(base.join(format!("{group}.json"))).unwrap();
        assert_eq!(hash(&b), want);
        let d: Value = serde_json::from_slice(&b).unwrap();
        assert_eq!(d["seed_reads"], 0);
        ids.push(want);
        for row in d["results"].as_array().unwrap() {
            let a: Vec<u8> = serde_json::from_value(row["r_t_u"].clone()).unwrap();
            let i = pts.iter().position(|v| v[..] == a[..]).unwrap();
            let nm = format!(
                "{}:{}:{}",
                group,
                d["transport_sha"].as_str().unwrap(),
                row["map_id"].as_str().unwrap()
            );
            let j = names.iter().position(|v| *v == nm).unwrap();
            let mut sum = 0;
            for rail in 0..2 {
                let b = fs::read(
                    base.join(group)
                        .join(row["minus_plus_export"][rail].as_str().unwrap()),
                )
                .unwrap();
                assert_eq!(hash(&b), row["minus_plus_hash"][rail].as_str().unwrap());
                assert_eq!(
                    b.len(),
                    6 * row["minus_plus_lengths"][rail].as_u64().unwrap() as usize
                );
                let mut prior = None;
                for h in b.chunks_exact(6) {
                    let k = (h[0], h[1], h[2], h[3]);
                    assert!(prior.is_none_or(|p| p < k));
                    prior = Some(k);
                    let x = u16::from_le_bytes([h[4], h[5]]) as i64;
                    assert!((1..P).contains(&x));
                    sum += x * bank.val(k);
                    visits += 1;
                }
            }
            assert!(all[i][j].replace(md(sum)).is_none());
        }
    }
    for (i, &[r, t, u]) in pts.iter().enumerate() {
        let y = sign(t as usize);
        let tp = &tab[1][u as usize];
        let up = &tab[2][t as usize];
        let wp = &tab[3][128];
        let phase = md(pow(-C, (t.count_ones() + u.count_ones()) as i64)
            * md((if (r as u32 + t.count_ones() * u.count_ones()) % 2 == 0 {
                1
            } else {
                -1
            }) * md(tp[1].as_i64().unwrap() * up[1].as_i64().unwrap()))
            * wp[1].as_i64().unwrap());
        all[i][0] = Some(md(y * bank.val((r, t, u, 128))));
        all[i][1] = Some(md(md(y * C * phase)
            * bank.val((
                4 - r,
                tp[0].as_u64().unwrap() as u8,
                up[0].as_u64().unwrap() as u8,
                wp[0].as_u64().unwrap() as u8,
            ))));
    }
    let matrix = all
        .into_iter()
        .map(|r| r.into_iter().map(Option::unwrap).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let kb = fs::read(dir.join("frozen-two.json")).unwrap();
    let ks: Vec<Vec<i64>> = serde_json::from_slice::<Value>(&kb).unwrap()["kernel"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| serde_json::from_value(v.clone()).unwrap())
        .collect();
    let proj = matrix
        .iter()
        .map(|r| {
            ks.iter()
                .map(|k| md(k.iter().zip(r).map(|(&x, &y)| x * y).sum()))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let fb = fs::read(dir.join("frozen-full8-audit.json")).unwrap();
    assert_eq!(
        hash(&fb),
        "1972be73c690bc963a90fced4ed523427625b7a2e4f3b93ae7fe0e89de37f6ad"
    );
    let fr: Value = serde_json::from_slice(&fb).unwrap();
    for (i, pt) in pts.iter().enumerate() {
        let at = fr["source_rows"]
            .as_array()
            .unwrap()
            .iter()
            .position(|v| *v == json!(pt))
            .unwrap();
        let row = fr["matrix"][at].as_array().unwrap();
        assert_eq!(json!(proj[i]), json!(row[2..]));
    }
    let d = det(&proj);
    let joined = md(d * prev["determinant"].as_i64().unwrap());
    assert_ne!(joined, 0);
    println!(
        "{}",
        json!({"prime":P,"seed":seed,"seed_entries":total,"source_manifest_sha":ids,"signed_leaf_terms":visits,"distinct_leaf_values":bank.cache.len(),"rows":pts,"full_dual_mask":65535,"columns":names,"matrix":matrix,"kernel_sha":hash(&kb),"frozen_reads":proj,"residual_minor":d,"joined_determinant":joined,"frozen_physical_audit":hash(&fb),"scope":"two literal uneliminated forty-column rows on original selected seed; compressed comparison independently verified"})
    );
}
