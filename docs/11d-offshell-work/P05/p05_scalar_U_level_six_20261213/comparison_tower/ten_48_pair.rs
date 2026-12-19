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
fn kernel(m: u32) -> Vec<Vec<i64>> {
    let mut a = Rows::default();
    let mut trace = vec![0; 81];
    for i in 0..9 {
        trace[10 * i] = 1;
    }
    a.add(trace);
    for i in 0..9 {
        for j in i + 1..9 {
            let mut r = vec![0; 81];
            r[i * 9 + j] = 1;
            r[j * 9 + i] = 1;
            a.add(r)
        }
    }
    for k in 0..9 {
        let h = m ^ (1 << k);
        if matches!(h.count_ones() % 4, 0 | 1) {
            let l = if k == 0 { 1 } else { 0 };
            for i in 0..9 {
                if i == k || i == l {
                    continue;
                }
                let mut r = vec![0; 81];
                r[i * 10] = 1;
                r[i * 9 + k] = 1;
                r[l * 10] = -1;
                r[l * 9 + k] = -1;
                a.add(r)
            }
        }
        for i in 0..k {
            for j in i + 1..k {
                if matches!((h ^ (1 << i) ^ (1 << j)).count_ones() % 4, 0 | 1) {
                    let mut r = vec![0; 81];
                    r[i * 9 + j] = 1;
                    r[i * 9 + k] = 1;
                    a.add(r);
                    let mut r = vec![0; 81];
                    r[i * 9 + j] = 1;
                    r[j * 9 + k] = -1;
                    a.add(r)
                }
            }
        }
    }
    a.ker(81)
}
fn main() {
    let mut n = 0;
    for j in 0..=4 {
        let d = kernel((1 << j) - 1).len();
        let c = (0u32..512).filter(|m| m.count_ones() == j).count();
        n += c * d;
        println!("{j} {c}x{d}");
    }
    println!("pair upper {n}");
}
