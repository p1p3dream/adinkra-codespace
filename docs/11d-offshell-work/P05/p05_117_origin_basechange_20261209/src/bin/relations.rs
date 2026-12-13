// Characteristic-zero relation stencils for the selected module of sections.
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, env, fs, path::Path};
type V = BTreeMap<Key, i128>;
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
struct Key {
    v: u8,
    slots: [u16; 6],
    spin: u8,
}
struct T {
    label: u64,
    w: [i32; 5],
    degs: Vec<u8>,
    spin: bool,
}
impl T {
    fn sort(&self, k: &mut Key) {
        let mut i = 0;
        while i < self.degs.len() {
            let mut j = i + 1;
            while j < self.degs.len() && self.degs[j] == self.degs[i] {
                j += 1
            }
            k.slots[i..j].sort_unstable();
            i = j;
        }
    }
    fn top(&self, v: u8) -> Key {
        let mut k = Key {
            v,
            slots: [0; 6],
            spin: 0,
        };
        for (i, n) in self.degs.iter().enumerate() {
            k.slots[i] = (1u16 << (1 + n)) - 2;
        }
        k
    }
    fn wt(&self, k: Key) -> [i32; 5] {
        let mut z = weight(k.v);
        for &b in &k.slots {
            for a in 0..11 {
                if b >> a & 1 != 0 {
                    for (i, x) in weight(a).iter().enumerate() {
                        z[i] += x;
                    }
                }
            }
        }
        if self.spin {
            for (i, x) in z.iter_mut().enumerate() {
                *x += 1 - 2 * i32::from(k.spin >> i & 1)
            }
        }
        z
    }
    fn put(&self, out: &mut V, mut k: Key, x: i128) {
        self.sort(&mut k);
        let y = out.entry(k).or_default();
        *y += x;
        if *y == 0 {
            out.remove(&k);
        }
    }
    fn rep(&self, k: Key, out: &mut V, h: usize, b: u8, c: u8, a: u8, x: i128) {
        let m = k.slots[h] ^ (1 << b);
        if m >> c & 1 != 0 {
            return;
        }
        let sign = sg((m & ((1 << b) - 1)).count_ones() + (m & ((1 << c) - 1)).count_ones());
        let mut l = k;
        l.v = a;
        l.slots[h] = m | (1 << c);
        self.put(out, l, sign * x);
    }
    fn cas(&self, input: &V) -> V {
        let mut o = V::new();
        for (&k, &x) in input {
            let a = k.v;
            self.put(&mut o, k, x * i128::from(cas4(self.w) + 40));
            for h in 0..self.degs.len() {
                for b in 0..11 {
                    if k.slots[h] >> b & 1 != 0 {
                        self.rep(k, &mut o, h, b, a, b, 8 * x);
                        if dual(a) == b {
                            for c in 0..11 {
                                self.rep(k, &mut o, h, b, dual(c), c, -8 * x)
                            }
                        }
                    }
                }
            }
            if self.spin {
                self.put(&mut o, k, 4 * x);
                if let Some((z, s)) = g(a, k.spin) {
                    for c in 0..11 {
                        if let Some((n, h)) = g(dual(c), z) {
                            let mut l = k;
                            l.v = c;
                            l.spin = n;
                            self.put(&mut o, l, -4 * x * s * h)
                        }
                    }
                }
            }
        }
        o
    }
    fn raise(&self, v: &V, i: u8) -> V {
        let mut o = V::new();
        let y = if i < 5 { dual(i + 1) } else { 0 };
        let vector = |b: u8| {
            if b == dual(y) {
                Some((i, 2))
            } else if b == dual(i) {
                Some((y, -2))
            } else {
                None
            }
        };
        for (&k, &x) in v {
            if let Some((a, z)) = vector(k.v) {
                let mut l = k;
                l.v = a;
                self.put(&mut o, l, x * z);
            }
            for h in 0..self.degs.len() {
                for b in 0..11 {
                    if k.slots[h] >> b & 1 != 0 {
                        if let Some((c, z)) = vector(b) {
                            self.rep(k, &mut o, h, b, c, k.v, x * z)
                        }
                    }
                }
            }
            if self.spin {
                if let Some((z, s)) = g(y, k.spin) {
                    if let Some((n, h)) = g(i, z) {
                        let mut l = k;
                        l.spin = n;
                        self.put(&mut o, l, x * s * h)
                    }
                }
            }
        }
        o
    }
}
fn sg(n: u32) -> i128 {
    if n % 2 == 0 {
        1
    } else {
        -1
    }
}
fn g(i: u8, s: u8) -> Option<(u8, i128)> {
    if i == 0 {
        return Some((s, sg(s.count_ones())));
    }
    let bit = 1 << (if i <= 5 { i - 1 } else { i - 6 });
    let occ = s & bit != 0;
    if occ != (i <= 5) {
        return None;
    }
    Some((
        s ^ bit,
        sg((s & (bit - 1)).count_ones()) * if occ { 2 } else { 1 },
    ))
}
fn dual(a: u8) -> u8 {
    match a {
        0 => 0,
        1..=5 => a + 5,
        _ => a - 5,
    }
}
fn weight(a: u8) -> [i32; 5] {
    let mut z = [0; 5];
    if a != 0 {
        let k = if a <= 5 { a - 1 } else { a - 6 };
        z[k as usize] = if a <= 5 { 2 } else { -2 };
    }
    z
}
fn cas4(w: [i32; 5]) -> i32 {
    w.iter()
        .zip([9, 7, 5, 3, 1])
        .map(|(&x, r)| x * (x + 2 * r))
        .sum()
}
fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a.abs()
}
fn normalize(t: &mut V) {
    if t.is_empty() {
        return;
    }
    let d = t.values().copied().fold(0, gcd) * t.first_key_value().unwrap().1.signum();
    for x in t.values_mut() {
        *x /= d;
    }
}
fn h(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn main() {
    let ar: Vec<_> = env::args().collect();
    let f = fs::read(&ar[1]).unwrap();
    assert_eq!(
        h(&f),
        "d87bc69207a74054e8d840ad172320b316f725c1a4689a4597eb58d761531d48"
    );
    let tor: Value = serde_json::from_slice(&f).unwrap();
    let path = Path::new(&ar[2]);
    let mut receipts = vec![];
    for t in [
        T {
            label: 44,
            w: [10, 4, 0, 0, 0],
            degs: vec![1, 1, 1, 2, 2],
            spin: false,
        },
        T {
            label: 128,
            w: [11, 3, 1, 1, 1],
            degs: vec![1, 1, 1, 1, 2],
            spin: true,
        },
        T {
            label: 84,
            w: [10, 2, 2, 2, 0],
            degs: vec![1, 1, 1, 1, 4],
            spin: false,
        },
    ] {
        let doc = tor["towers"]
            .as_array()
            .unwrap()
            .iter()
            .find(|v| v["tower"].as_str() == Some(&t.label.to_string()))
            .unwrap();
        let syz = &doc["tor"][1]["summands"];
        let mut weights = vec![];
        for v in syz.as_array().unwrap() {
            assert_eq!(v[1], 1);
            weights.push(serde_json::from_value::<[i32; 5]>(v[0].clone()).unwrap());
        }
        let mut top = t.w;
        top[0] += 2;
        let cs: Vec<_> = weights.iter().chain([&top]).map(|&z| cas4(z)).collect();
        assert!((0..cs.len()).all(|i| (0..i).all(|j| cs[i] != cs[j])));
        let ht = V::from([(t.top(1), 1)]);
        assert_eq!(t.wt(t.top(1)), top);
        for i in 1..6 {
            assert!(t.raise(&ht, i).is_empty())
        }
        assert_eq!(t.cas(&ht), V::from([(t.top(1), i128::from(cas4(top)))]));
        for (j, &w) in weights.iter().enumerate() {
            let a = (0..11)
                .find(|&a| std::array::from_fn::<_, 5, _>(|i| t.w[i] + weight(a)[i]) == w)
                .unwrap();
            let mut v = V::from([(t.top(a), 1)]);
            for &e in &cs {
                if e == cs[j] {
                    continue;
                }
                let mut z = t.cas(&v);
                for (&k, &x) in &v {
                    t.put(&mut z, k, -i128::from(e) * x);
                }
                normalize(&mut z);
                v = z;
            }
            assert!(!v.is_empty());
            assert!(v.contains_key(&t.top(a)));
            for k in v.keys() {
                assert_eq!(t.wt(*k), w)
            }
            for i in 1..6 {
                assert!(
                    t.raise(&v, i).is_empty(),
                    "not highest for {} {w:?} root {i}",
                    t.label
                );
            }
            let mut ev = v.clone();
            for x in ev.values_mut() {
                *x *= i128::from(cs[j])
            }
            assert_eq!(t.cas(&v), ev);
            let fname = format!("relation-{}-{}.tsv", t.label, j);
            let mut b = String::from(
                "outer_vector\tsymmetric_exterior_slot_masks\tspin_mask\tcoefficient\n",
            );
            for (k, x) in &v {
                b += &format!(
                    "{}\t{}\t{}\t{}\n",
                    k.v,
                    k.slots[..t.degs.len()]
                        .iter()
                        .map(u16::to_string)
                        .collect::<Vec<_>>()
                        .join(","),
                    k.spin,
                    x
                );
            }
            fs::write(path.join(&fname), &b).unwrap();
            receipts.push(json!({"tower":t.label,"lambda":t.w,"mu":w,"casimir_times_four":cs[j],"terms":v.len(),"file":fname,"sha256":h(b.as_bytes()),"raising_checks":5,"literal_casimir_check":true}));
        }
    }
    assert_eq!(receipts.len(), 13);
    println!(
        "{}",
        json!({"schema":"p05-117-origin-linear-relation-highests-v1","scope":"exact abstract relation stencils to lift to S and test in Y/mY; no raw gauge or residue of any lifted relation has been measured","ambient_tor_sha":h(&f),"relations":receipts})
    );
}
