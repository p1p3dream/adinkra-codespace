// A rank lower bound from dual occupation-cube evaluations. All entries are integers.
use std::collections::BTreeMap;
fn masks(d: u32) -> Vec<u16> {
    (0..=u16::MAX).filter(|x| x.count_ones() == d).collect()
}
struct Rank {
    p: i32,
    basis: BTreeMap<usize, Vec<i32>>,
    cols: Vec<u16>,
    max: usize,
}
impl Rank {
    fn add(&mut self, b: &[(u16, i32)], tail: u16) {
        if self.basis.len() == self.max {
            return;
        }
        let mut a = vec![0; self.cols.len()];
        for &(term, k) in b {
            if term & tail == tail {
                a[self.cols.binary_search(&(term ^ tail)).unwrap()] = k;
            }
        }
        for j in 0..a.len() {
            if a[j] == 0 {
                continue;
            }
            if let Some(v) = self.basis.get(&j) {
                let n = a[j];
                for i in j..a.len() {
                    a[i] = (a[i] - n * v[i]) % self.p;
                }
            } else {
                let t = (1..self.p)
                    .find(|t| ((a[j] * t - 1) % self.p) == 0)
                    .unwrap();
                for x in &mut a[j..] {
                    *x = (*x * t) % self.p
                }
                self.basis.insert(j, a);
                return;
            }
        }
    }
}
fn walsh(c: &[(u16, i32)], u: u16) -> i32 {
    c.iter()
        .map(|&(x, k)| k * (-1i32).pow((x & u).count_ones()))
        .sum()
}
fn main() {
    let pairs = masks(2);
    let mut cubes = vec![];
    // Standard ballot pairs: each upper endpoint matched to a smaller unused endpoint.
    for b in pairs {
        let mut a = Vec::new();
        let mut used = b;
        for i in 0..16 {
            if b >> i & 1 == 1 {
                if let Some(j) = (0..i).rev().find(|j| used >> j & 1 == 0) {
                    used |= 1 << j;
                    a.push((j, i));
                }
            }
        }
        if a.len() != 2 {
            continue;
        }
        let mut c = vec![(0u16, 1i32)];
        for (i, j) in a {
            c = c
                .into_iter()
                .flat_map(|(x, k)| [(x | (1 << i), k), (x | (1 << j), -k)])
                .collect();
        }
        let mut f = Vec::new();
        for &(pair, k) in &c {
            f.push((pair, -10 * k));
            for i in 0..16 {
                if (used >> i) & 1 == 0 {
                    f.push((pair | (1 << i), k));
                }
            }
        }
        assert_eq!(f.len(), 52);
        let mut sign_err = f.clone();
        sign_err[1].1 *= -1;
        let mut wrong = c.clone();
        wrong.extend(f.clone());
        let low = [masks(1), masks(3)].concat();
        assert!(low.iter().all(|&u| walsh(&f, u) == 0));
        for bad in [&f[1..], &sign_err[..], &wrong[..]] {
            assert!(low.iter().any(|&u| walsh(bad, u) != 0));
        }
        let mut row = vec![];
        for u in masks(5) {
            let k = walsh(&f, u);
            if k != 0 {
                assert_eq!(k.abs(), 16);
                row.push((u, k / 16));
            }
        }
        assert_eq!(row.len(), 880);
        cubes.push(row);
    }
    assert_eq!(cubes.len(), 104);
    for p in [101, 103] {
        let mut cert = vec![];
        for (j, max) in [1, 16, 120, 560, 559, 104].into_iter().enumerate() {
            let mut r = Rank {
                p,
                basis: BTreeMap::new(),
                cols: masks(j as u32),
                max,
            };
            let tails = masks(5 - j as u32);
            'outer: for c in &cubes {
                for &t in &tails {
                    r.add(c, t);
                    if r.basis.len() == max {
                        break 'outer;
                    }
                }
            }
            cert.push(r.basis.len());
        }
        println!(
            "p={p}: degrees 0..5 {cert:?}, total {}",
            cert.iter().sum::<usize>()
        );
        assert_eq!(cert, [1, 16, 120, 560, 559, 104]);
    }
}
