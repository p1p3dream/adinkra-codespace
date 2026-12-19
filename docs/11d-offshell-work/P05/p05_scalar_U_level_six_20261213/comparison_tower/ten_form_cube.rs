#![allow(dead_code)]
include!("../minimal_tower/edge641/nucleus.inc");
include!("../compensator/alternate.inc");
const P: i64 = 65521;
fn inv(x: i64) -> i64 {
    let mut y = x;
    let mut u = 1;
    let mut k = P - 2;
    while k > 0 {
        if k & 1 == 1 {
            u = u * y % P
        }
        y = y * y % P;
        k /= 2;
    }
    assert_eq!(u * x % P, 1);
    u
}
#[derive(Default)]
struct Rows {
    p: std::collections::BTreeMap<usize, Vec<(usize, i64)>>,
}
impl Rows {
    fn add(&mut self, mut x: Vec<i64>) {
        for i in 0..x.len() {
            let a = x[i].rem_euclid(P);
            if a == 0 {
                continue;
            }
            if let Some(r) = self.p.get(&i) {
                for &(k, b) in r {
                    x[k] -= a * b
                }
            } else {
                let b = inv(a);
                self.p.insert(
                    i,
                    (i..x.len())
                        .filter_map(|k| {
                            let t = x[k].rem_euclid(P) * b % P;
                            (t != 0).then_some((k, t))
                        })
                        .collect(),
                );
                return;
            }
        }
    }
    fn ker(&self, n: usize) -> Vec<Vec<i64>> {
        (0..n)
            .filter(|j| !self.p.contains_key(j))
            .map(|j| {
                let mut x = vec![0i64; n];
                x[j] = 1;
                for (&k, l) in self.p.iter().rev() {
                    x[k] = (-l.iter().map(|&(a, b)| x[a] * b).sum::<i64>()).rem_euclid(P)
                }
                x
            })
            .collect()
    }
}
fn check(g: &[G], j: u32) {
    let blades: Vec<G> = (0..512u32)
        .map(|m| {
            (0..9)
                .filter(|i| m >> i & 1 == 1)
                .fold(eye(), |a, i| mul(a, g[i]))
        })
        .collect();
    let sets = (0..512usize)
        .filter(|i| i.count_ones() == j)
        .collect::<Vec<_>>();
    let mask = |i: usize| (0..9).map(|k| ((i >> k) & 1) as i64).collect::<Vec<_>>();
    let mut cols = vec![];
    for m in (0..512usize).filter(|m| m.count_ones() <= 4) {
        let mut r = Rows::default();
        for &i in &sets {
            if (i ^ m).count_ones() % 4 < 2 {
                r.add(mask(i));
            }
        }
        for x in r.ker(9) {
            cols.push((m, x));
        }
    }
    let n = cols.len() * 16;
    let mut r = Rows::default();
    for &i in &sets {
        let terms = cols
            .iter()
            .enumerate()
            .filter_map(|(l, (m, x))| {
                let a = x.iter().zip(mask(i)).map(|(&u, v)| u * v).sum::<i64>() % P;
                if a == 0 {
                    return None;
                }
                let h = mul(blades[*m], blades[i]);
                assert_eq!(mul(h, h), eye().map(|x| -x));
                Some((l, a, h))
            })
            .collect::<Vec<_>>();
        for b in 0..16 {
            for c in b..16 {
                for d in 0..16 {
                    let mut v = vec![0; n];
                    for &(l, a, h) in &terms {
                        for (p, q) in [(b, c), (c, b)] {
                            if h[d].unsigned_abs() as usize == q + 1 {
                                v[l * 16 + p] += a * i64::from(h[d].signum())
                            }
                        }
                    }
                    r.add(v);
                }
            }
        }
        if r.p.len() == n {
            break;
        }
    }
    println!(
        "G{j} pair {} triple constraints rank {}/{} remaining {}",
        cols.len(),
        r.p.len(),
        n,
        n - r.p.len()
    );
}
fn main() {
    for g in [gamma(), alternate()] {
        for j in [3, 2] {
            check(&g, j)
        }
    }
}
