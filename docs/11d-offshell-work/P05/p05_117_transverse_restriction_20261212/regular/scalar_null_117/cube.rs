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
    let triples = masks(3);
    let mut cubes = vec![];
    // Standard ballot pairs: each upper endpoint matched to a smaller unused endpoint.
    for b in triples {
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
        if a.len() != 3 {
            continue;
        }
        let mut c = vec![(0u16, 1i32)];
        for (i, j) in a {
            c = c
                .into_iter()
                .flat_map(|(x, k)| [(x | (1 << i), k), (x | (1 << j), -k)])
                .collect();
        }
        assert_eq!(walsh(&c, 0), 0);
        assert_ne!(walsh(&c[1..], 0), 0);
        for pair in masks(2) {
            assert_eq!(walsh(&c, pair), 0);
        }
        let mut row = vec![];
        for u in masks(4) {
            let k = walsh(&c, u);
            if k != 0 {
                assert_eq!(k.abs(), 8);
                row.push((u, k / 8));
            }
        }
        assert_eq!(row.len(), 80);
        cubes.push(row);
    }
    assert_eq!(cubes.len(), 440);
    for p in [101, 103] {
        let mut cert = vec![];
        for (j, max) in [1, 16, 119, 544, 440].into_iter().enumerate() {
            let mut r = Rank {
                p,
                basis: BTreeMap::new(),
                cols: masks(j as u32),
                max,
            };
            let tails = masks(4 - j as u32);
            'outer: for c in &cubes {
                for &t in &tails {
                    r.add(c, t);
                    if r.basis.len() == max {
                        break 'outer;
                    }
                }
            }
            assert_eq!(r.basis.len(), max);
            cert.push(r.basis.len());
        }
        println!(
            "p={p}: independent top derivatives at degrees 0..4 {cert:?}; sum {}",
            cert.iter().sum::<usize>()
        );
    }
    println!("440 cubes: constant and pair moments vanish, 80 signed four-sets per cube, single point deletions detected");
}
