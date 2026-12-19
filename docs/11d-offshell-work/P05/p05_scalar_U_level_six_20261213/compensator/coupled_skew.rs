#![allow(dead_code)]
include!("../minimal_tower/edge641/algebra.inc");
include!("alternate.inc");
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
struct Atom {
    r: usize,
    a: usize,
    m: u32,
}
impl Atom {
    fn g(self, gs: &[G]) -> G {
        let t = prod(gs, self.m);
        if self.a == 9 {
            t
        } else {
            mul(gs[self.a], t)
        }
    }
    fn shift(self, gs: &[G]) -> usize {
        im(self.g(gs), 0)
    }
    fn key(self, b: Atom) -> [usize; 6] {
        [
            b.r,
            (self.a == b.a) as usize,
            (self.m >> b.a & 1) as usize,
            (b.m >> b.a & 1) as usize,
            (b.m >> self.a & 1) as usize,
            (self.m & b.m).count_ones() as usize,
        ]
    }
}
type Bank = Fmap<Atom, i64>;
fn bank(gs: &[G], v: usize, i: usize, t: usize) -> Bank {
    let mut b = Bank::new();
    let m = mul(gs[8], gs[i]);
    for (a, s, c) in [(i, t, 1), (8, im(m, t), -sg(m, t))] {
        for j in (1u32..512).filter(|j| j.count_ones() <= 4) {
            let g = prod(gs, j);
            if im(g, s) != v {
                continue;
            }
            let r = j.count_ones() as usize;
            let z = c * sg(g, s);
            let w = r as i64 + 1;
            let d = 10 - r as i64;
            *b.entry(Atom { r: r + 3, a, m: j }).or_default() += w * d * z;
            let k = j ^ (1 << a);
            let wedge = j >> a & 1 == 0;
            let x = z * sign(j, a);
            if wedge && r == 3 || !wedge && r >= 2 {
                *b.entry(Atom {
                    r: k.count_ones() as usize - 1,
                    a: 9,
                    m: k,
                })
                .or_default() += x;
            }
            for h in 0..9 {
                if (k >> h & 1 == 1) == wedge {
                    *b.entry(Atom {
                        r: r + 3,
                        a: h,
                        m: k ^ (1 << h),
                    })
                    .or_default() -= x * sign(k, h) * if wedge { d } else { w };
                }
            }
        }
    }
    b.retain(|k, x| {
        assert_eq!(k.shift(gs), v ^ t ^ im(gs[i], 0));
        *x != 0
    });
    b
}
fn trans(g: G) -> G {
    let mut z = [0; 16];
    for i in 0..16 {
        z[im(g, i)] = (i as i32 + 1) * g[i].signum()
    }
    z
}
type Num = i128;
fn gcd(mut a: Num, mut b: Num) -> Num {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a.abs()
}
#[derive(Default)]
struct Space {
    rows: Fmap<usize, Vec<Num>>,
}
impl Space {
    fn add(&mut self, mut a: Vec<Num>) {
        loop {
            let Some(i) = a.iter().position(|&x| x != 0) else {
                return;
            };
            let Some(b) = self.rows.get(&i) else {
                self.rows.insert(i, a);
                return;
            };
            let d = gcd(a[i], b[i]);
            let (u, v) = (b[i] / d, a[i] / d);
            for j in i..a.len() {
                a[j] = u * a[j] - v * b[j]
            }
            let g = a.iter().copied().fold(0, gcd);
            if g > 1 {
                for x in &mut a {
                    *x /= g
                }
            }
        }
    }
    fn works(&self, ids: &[usize], s: u32) -> bool {
        let mut p = Space::default();
        for r in self.rows.values() {
            p.add(
                r.iter()
                    .enumerate()
                    .map(|(i, &x)| {
                        if i == ids.len() || s >> ids[i] & 1 == 1 {
                            x
                        } else {
                            0
                        }
                    })
                    .collect(),
            )
        }
        !p.rows.contains_key(&ids.len())
    }
}
fn main() {
    let gs = alternate();
    for &g in &gs {
        assert!((0..16).all(|i| im(g, i) == i ^ im(g, 0)))
    }
    let data = (0..128)
        .map(|j| {
            (0..16)
                .map(|v| bank(&gs, v, j / 16, j % 16))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let atoms = data
        .iter()
        .flatten()
        .flat_map(|b| b.keys().copied())
        .collect::<std::collections::BTreeSet<_>>();
    let mut possible = (1u32..=255).collect::<Vec<_>>();
    for r in 0..8 {
        let m = (1u32 << (r % 4 + 1)) - 1;
        for a in if r < 4 { vec![9] } else { vec![0, 8] } {
            let out = Atom { r, a, m };
            let mut indices = Fmap::new();
            let mut ids = vec![];
            let mut joins = Fmap::new();
            let f = out.g(&gs);
            for &key in &atoms {
                let h = mul(f, trans(key.g(&gs)));
                if h == trans(h) {
                    continue;
                }
                assert_eq!(trans(h), h.map(|a| -a));
                let tag = out.key(key);
                let n = *indices.entry(tag).or_insert_with(|| {
                    ids.push(key.r);
                    ids.len() - 1
                });
                joins.insert(key, (n, h));
            }
            let mut system = Space::default();
            for (t, z) in data.iter().enumerate() {
                for j in 0..16 {
                    for k in j..16 {
                        let mut row = vec![0; ids.len() + 1];
                        let u = j ^ k ^ (t % 16) ^ im(gs[t / 16], 0) ^ out.shift(&gs);
                        for (v, w) in [(j, k), (k, j)] {
                            for (key, b) in &z[w] {
                                if let Some(&(h, mat)) = joins.get(key) {
                                    assert_eq!(im(mat, v), u);
                                    row[h] += Num::from(b * sg(mat, v));
                                }
                            }
                            if u == v {
                                row[ids.len()] += Num::from(*z[w].get(&out).unwrap_or(&0))
                            }
                            if v == w {
                                row[ids.len()] -= Num::from(*z[u].get(&out).unwrap_or(&0))
                            }
                        }
                        system.add(row)
                    }
                }
            }
            assert!(system.works(&ids, 255));
            possible.retain(|s| s >> r & 1 == 0 || system.works(&ids, *s));
            println!(
                "out {out:?} variables {} span {} remain {}",
                ids.len(),
                system.rows.len(),
                possible.len()
            );
        }
    }
    let mut minimal = vec![];
    for &s in &possible {
        if minimal.iter().all(|k| s & k != *k) {
            minimal.push(s);
            println!(
                "minimal {s} low {:?} hooks {:?}",
                (1..=4)
                    .filter(|i| s >> (i - 1) & 1 == 1)
                    .collect::<Vec<_>>(),
                (1..=4)
                    .filter(|i| s >> (i + 3) & 1 == 1)
                    .collect::<Vec<_>>()
            )
        }
    }
    println!("masks {possible:?}");
}
