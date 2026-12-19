use std::collections::BTreeMap as M;
type Row = M<usize, i128>;
fn ax(r: &mut Row, i: usize, x: i128) {
    let t = r.get(&i).copied().unwrap_or(0) + x;
    if t == 0 {
        r.remove(&i);
    } else {
        r.insert(i, t);
    }
}
fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a.abs()
}
fn prim(r: &mut Row) {
    if let Some((_, &x)) = r.first_key_value() {
        let g = r.values().copied().fold(0, gcd) * x.signum();
        for a in r.values_mut() {
            *a /= g;
        }
    }
}
#[derive(Default, Clone)]
struct Rank(M<usize, Row>);
impl Rank {
    fn put(&mut self, mut r: Row) -> bool {
        prim(&mut r);
        while let Some((&i, &x)) = r.first_key_value() {
            if let Some(w) = self.0.get(&i) {
                let d = w[&i];
                let z = gcd(d, x);
                for v in r.values_mut() {
                    *v *= d / z;
                }
                for (&j, &v) in w {
                    ax(&mut r, j, -(x / z) * v)
                }
                prim(&mut r)
            } else {
                self.0.insert(i, r);
                return true;
            }
        }
        false
    }
}
fn pair(a: usize, b: usize) -> usize {
    let (i, j) = (a.min(b), a.max(b));
    j * (j - 1) / 2 + i
}
fn om(i: usize, j: usize) -> i128 {
    if i ^ j == 1 {
        if i < j {
            1
        } else {
            -1
        }
    } else {
        0
    }
}
fn bet(i: usize, j: usize) -> i128 {
    match (i / 4, j / 4) {
        (0, 1) => om(i % 4, j % 4),
        (1, 0) => -om(i % 4, j % 4),
        _ => 0,
    }
}
fn kernel() -> Vec<Row> {
    let mut rows = M::new();
    let mut k = Vec::new();
    for i in 0..4 {
        for (h, (a, b)) in [(0, 2), (0, 3), (1, 2), (1, 3), (0, 1)]
            .into_iter()
            .enumerate()
        {
            let mut r = Row::from([(4 + 5 * i + h, 1)]);
            ax(&mut r, b, om(i, a));
            ax(&mut r, a, -om(i, b));
            if h == 4 {
                ax(&mut r, 3, -om(i, 2));
                ax(&mut r, 2, om(i, 3));
            }
            while let Some((&j, &x)) = r.first_key_value() {
                if j >= 4 {
                    k.push(r);
                    break;
                }
                if let Some(w) = rows.get(&j) {
                    let w: &Row = w;
                    assert_eq!(w[&j], 1);
                    for (&l, &y) in w {
                        ax(&mut r, l, -x * y);
                    }
                } else {
                    prim(&mut r);
                    rows.insert(j, r);
                    break;
                }
            }
        }
    }
    assert_eq!(k.len(), 16);
    k
}
// Slots: symmetric cube, alternating cube, symmetric hook, alternating hook, mixed hook.
// All bind the same highest Spin(5) spectator in 4 x 5.
// Exterior quotient on one weight only. Index a top by its missing A-axis.
fn main() {
    let mut first = Rank::default();
    for s in kernel() {
        for i in 0..3 {
            for j in 0..3 {
                let mut r = Row::new();
                for (&k, &x) in &s {
                    let l = (k - 4) / 5;
                    let h = (k - 4) % 5;
                    let key = |i: usize, j: usize| 15 * (4 * i + l) + 5 * j + h;
                    ax(&mut r, key(i, j), x);
                    if i == j {
                        ax(&mut r, key((i + 1) % 3, (i + 1) % 3), -x);
                    }
                }
                first.put(r);
            }
        }
    }
    assert_eq!(first.0.len(), 128);
    for (want, k) in [([9, 5, 5], 3), ([7, 7, 5], 3), ([6, 6, 6], 4)] {
        let mut dim = M::new();
        let mut mat = Rank::default();
        let wt = |s: usize, u: usize| {
            let mut a = [8 - k as i32; 3];
            a[u / 5] -= 2;
            for j in 0..3 {
                a[j] += 2 * ((s >> (4 * j)) & 15).count_ones() as i32;
            }
            a
        };
        for s in 0..4096usize {
            if s.count_ones() == k {
                for u in 0..15 {
                    if wt(s, u) == want {
                        let mut v = [0, 0];
                        let w = [[1, 1], [-1, -1], [1, -1], [-1, 1]];
                        for i in 0..2 {
                            v[i] += [[2, 0], [0, 2], [0, -2], [-2, 0], [0, 0]][u % 5][i];
                            for l in 0..12 {
                                if s >> l & 1 != 0 {
                                    v[i] += w[l % 4][i];
                                }
                            }
                        }
                        dim.insert(15 * s + u, v);
                    }
                }
            }
            if s.count_ones() != k - 1 {
                continue;
            }
            for r in first.0.values() {
                let mut y = Row::new();
                for (&i, &x) in r {
                    let l = i / 15;
                    let u = i % 15;
                    if s >> l & 1 == 0 {
                        ax(
                            &mut y,
                            15 * (s | 1 << l) + u,
                            x * (-1i128).pow((s & ((1 << l) - 1)).count_ones()),
                        );
                    }
                }
                if let Some((&j, _)) = y.first_key_value() {
                    if wt(j / 15, j % 15) == want {
                        assert!(y.keys().all(|q| wt(q / 15, q % 15) == want));
                        mat.put(y);
                    }
                }
            }
        }
        let mut missing = M::new();
        for (i, v) in &dim {
            if !mat.0.contains_key(i) {
                *missing.entry(v).or_insert(0) += 1;
            }
        }
        println!(
            "target {want:?} {} pivots {} missing {missing:?}",
            dim.len(),
            mat.0.len()
        );
    }
}
