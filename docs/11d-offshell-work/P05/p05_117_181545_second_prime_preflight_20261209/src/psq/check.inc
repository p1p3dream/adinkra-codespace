use std::collections::BTreeMap;
use std::fs;
type M = [[i128; 32]; 32];
type V = BTreeMap<(usize, usize), i128>;
type T = BTreeMap<(usize, usize, usize), i128>;
const E: [usize; 9] = [0, 2, 3, 4, 5, 7, 8, 9, 10];
const D: [usize; 11] = [0, 6, 7, 8, 9, 10, 1, 2, 3, 4, 5];
fn add<K: Ord + Copy>(m: &mut BTreeMap<K, i128>, k: K, c: i128) {
    if c != 0 {
        let x = m.get(&k).copied().unwrap_or(0) + c;
        if x == 0 {
            m.remove(&k);
        } else {
            m.insert(k, x);
        }
    }
}
fn g(a: usize, b: usize) -> i128 {
    i128::from(D[a] == b)
}
fn col(m: &M, s: usize) -> impl Iterator<Item = (usize, i128)> + '_ {
    m.iter()
        .enumerate()
        .map(move |(i, r)| (i, r[s]))
        .filter(|x| x.1 != 0)
}
fn prod(a: &M, b: &M) -> M {
    let mut m = [[0; 32]; 32];
    for j in 0..32 {
        for (r, c) in col(b, j) {
            for (i, d) in col(a, r) {
                m[i][j] += c * d;
            }
        }
    }
    m
}
fn wedge(m: &mut T, a: usize, b: usize, s: usize, c: i128) {
    if a < b {
        add(m, (a, b, s), c);
    } else if a > b {
        add(m, (b, a, s), -c);
    }
}
fn tau(gs: &[M; 11], t: &T) -> V {
    let mut v = V::new();
    for (&(a, b, s), &c) in t {
        for (j, d) in col(&gs[a], s) {
            add(&mut v, (b, j), c * d);
        }
        for (j, d) in col(&gs[b], s) {
            add(&mut v, (a, j), -c * d);
        }
    }
    v
}
fn det(gs: &[M; 11], t: &T) -> V {
    let mut v = V::new();
    for (&(a, b, s), &c) in t {
        for (j, d) in col(&gs[1], s) {
            if E.contains(&b) {
                add(&mut v, (b, j), c * d * g(1, a));
            }
            if E.contains(&a) {
                add(&mut v, (a, j), -c * d * g(1, b));
            }
        }
    }
    v
}
fn rot(a: usize, b: usize, v: usize) -> [(usize, i128); 2] {
    [(b, g(a, v)), (a, -g(b, v))]
}
fn spin(gs: &[M; 11], a: usize, b: usize) -> M {
    let mut ab = prod(&gs[b], &gs[a]);
    let ba = prod(&gs[a], &gs[b]);
    for i in 0..32 {
        for j in 0..32 {
            ab[i][j] -= ba[i][j];
        }
    }
    ab
}
fn act_t(a: usize, b: usize, m: &M, t: &T) -> T {
    let mut z = T::new();
    for (&(c, d, s), &w) in t {
        for (u, q) in rot(a, b, c) {
            wedge(&mut z, u, d, s, 4 * q * w);
        }
        for (u, q) in rot(a, b, d) {
            wedge(&mut z, c, u, s, 4 * q * w);
        }
        for (j, q) in col(m, s) {
            wedge(&mut z, c, d, j, q * w);
        }
    }
    z
}
fn act_v(a: usize, b: usize, m: &M, v: &V, screen: bool) -> V {
    let mut z = V::new();
    for (&(c, s), &w) in v {
        for (u, q) in rot(a, b, c) {
            if !screen || E.contains(&u) {
                add(&mut z, (u, s), 4 * q * w);
            }
        }
        for (j, q) in col(m, s) {
            add(&mut z, (c, j), q * w);
        }
    }
    z
}
fn dim(l: &[i128]) -> i128 {
    let n = l.len();
    let r: Vec<i128> = (0..n).map(|i| (2 * (n - i) - 1) as i128).collect();
    let (mut a, mut b) = (1, 1);
    for i in 0..n {
        a *= l[i] + r[i];
        b *= r[i];
        for j in i + 1..n {
            a *= (l[i] + r[i]).pow(2) - (l[j] + r[j]).pow(2);
            b *= r[i] * r[i] - r[j] * r[j];
        }
    }
    assert_eq!(a % b, 0);
    a / b
}
fn main() {
    let path = std::env::args().nth(1).expect("archived device path");
    let raw = fs::read(path).unwrap();
    assert_eq!(&raw[..8], b"SQPGATE1");
    let mut gs = [[[0; 32]; 32]; 11];
    for a in 0..11 {
        for j in 0..32 {
            for i in 0..32 {
                let p = 72 + 2 * (a * 1024 + j * 32 + i);
                // Transposed coefficient action; normalize raw word 0 and 6..10 by 1/2.
                gs[a][i][j] = i128::from(i16::from_le_bytes([raw[p], raw[p + 1]]))
                    * if (1..=5).contains(&a) { 2 } else { 1 };
            }
        }
    }
    for a in 0..11 {
        for b in 0..11 {
            let x = prod(&gs[a], &gs[b]);
            let y = prod(&gs[b], &gs[a]);
            for i in 0..32 {
                for j in 0..32 {
                    assert_eq!(x[i][j] + y[i][j], 2 * g(a, b) * i128::from(i == j));
                }
            }
        }
    }
    let tops: Vec<_> = (0..32)
        .filter(|&s| (1..=5).all(|a| col(&gs[a], s).next().is_none()))
        .collect();
    assert_eq!(tops.len(), 1);
    let top = tops[0];
    let highest = T::from([((1, 2, top), 1)]);
    assert!(tau(&gs, &highest).is_empty());
    assert!(det(&gs, &highest).is_empty());
    let mut reference = T::new();
    for (s, c) in col(&gs[6], top) {
        wedge(&mut reference, 6, 2, s, c);
    }
    let image = V::from([((2, top), 1)]);
    assert!(tau(&gs, &reference).is_empty());
    assert_eq!(det(&gs, &reference), V::from([((2, top), 2)]));
    println!("highest raw w1∧w2: {highest:?}; 4× section in raw w2∧w6: {reference:?}; detector: {image:?}");
    for (a, b) in [(1, 7), (2, 8), (3, 9), (4, 10), (5, 0)] {
        let m = spin(&gs, a, b);
        assert!(act_t(a, b, &m, &highest).is_empty());
        if a != 1 {
            assert!(act_t(a, b, &m, &reference).is_empty());
            assert!(act_v(a, b, &m, &image, true).is_empty());
        }
    }
    for a in 1..=5 {
        let b = D[a];
        let m = spin(&gs, b, a);
        let q = if a <= 2 { 6 } else { 2 };
        assert_eq!(act_t(b, a, &m, &highest), T::from([((1, 2, top), q)]));
        if a == 1 {
            assert_eq!(
                act_t(b, a, &m, &reference),
                reference.iter().map(|(&k, &v)| (k, -6 * v)).collect()
            );
        }
    }
    assert_eq!(dim(&[3, 3, 1, 1, 1]), 1408);
    assert_eq!(dim(&[3, 1, 1, 1]), 128);
    assert_eq!(dim(&[3, 3, 1, 1]), 432);
    assert_eq!(dim(&[1, 1, 1, 1]), 16);

    let cols: Vec<_> = (0..11)
        .flat_map(|a| {
            (a + 1..11).flat_map(move |b| (0..32).map(move |s| T::from([((a, b, s), 1)])))
        })
        .collect();
    for t in &cols {
        let d = det(&gs, t);
        let mut lhs = BTreeMap::new();
        let mut rhs = BTreeMap::new();
        for (&(a, s), &c) in &d {
            assert!(col(&gs[1], s).next().is_none()); // raw gamma monomial
            for (i, q) in col(&gs[a], s) {
                add(&mut lhs, i, q * c);
            }
        }
        for (&(a, s), &c) in &tau(&gs, t) {
            for (i, q) in col(&gs[1], s) {
                add(&mut rhs, i, q * c * g(1, a));
            }
        }
        assert_eq!(lhs, rhs);
    }
    let mut count = 0;
    for a in 0..11 {
        for b in a + 1..11 {
            let m = spin(&gs, a, b);
            let k_little = (a == 1 && E.contains(&b))
                || (b == 1 && E.contains(&a))
                || (E.contains(&a) && E.contains(&b));
            for t in &cols {
                let at = act_t(a, b, &m, t);
                assert_eq!(tau(&gs, &at), act_v(a, b, &m, &tau(&gs, t), false));
                if k_little {
                    assert_eq!(det(&gs, &at), act_v(a, b, &m, &det(&gs, t), true));
                    count += 1;
                }
            }
        }
    }
    for a in 0..11 {
        for s in 0..32 {
            // tau J(20 y - gamma#gamma y) = 180 y over dim 11.
            let mut y = V::from([((a, s), 20)]);
            for (z, c) in col(&gs[a], s) {
                for b in 0..11 {
                    for (j, d) in col(&gs[D[b]], z) {
                        add(&mut y, (b, j), -c * d);
                    }
                }
            }
            let mut j = T::new();
            for (&(b, i), &c) in &y {
                for u in 0..11 {
                    for (v, q) in col(&gs[D[u]], i) {
                        wedge(&mut j, u, b, v, c * q);
                    }
                }
            }
            assert_eq!(tau(&gs, &j), V::from([((a, s), 180)]));
        }
    }
    assert_eq!(count, 45 * 1760);
    println!("PASS exact CAR 121 matrices; trace identity 1760 columns; trace equivariance 96800 columns; detector equivariance {count} columns; trace section 352 columns; Weyl dims 1408,128,432,16");
}
