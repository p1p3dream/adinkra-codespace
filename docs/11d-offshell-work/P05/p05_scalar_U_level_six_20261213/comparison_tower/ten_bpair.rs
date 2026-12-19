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
// Use the symmetric cube times the gamma-traceless 16 only.
// All bind the same highest Spin(5) spectator in 4 x 5.
fn main() {
    let n = 12;
    let m = 30;
    let mask = 1usize;
    let mut f = Rank::default();
    for j in 0..5 {
        if mask >> j & 1 == 0 {
            continue;
        }
        let mut spins = kernel();
        if j == 1 {
            spins = (0..20).map(|i| Row::from([(i + 4, 1)])).collect();
        }
        for a in 0..3 {
            for b in 0..3 {
                for c in 0..3 {
                    for spin in &spins {
                        let mut r = Row::new();
                        let mut put = |x: usize, y: usize, z: usize, d: i128, e: i128| {
                            let h = y.max(z) * (y.max(z) + 1) / 2 + y.min(z);
                            for (&i, &u) in spin {
                                let base = m * (4 * x + (i - 4) / 5) + (i - 4) % 5;
                                ax(&mut r, base + 5 * h, u * d);
                                if y != z {
                                    ax(
                                        &mut r,
                                        base + 5 * (6 + pair(y, z)),
                                        u * e * if y < z { 1 } else { -1 },
                                    );
                                }
                            }
                        };
                        if j < 2 {
                            for (x, y, z) in [(a, b, c), (b, c, a), (c, a, b)] {
                                put(x, y, z, 1 - j as i128, j as i128);
                            }
                        } else {
                            let d = i128::from(j != 3);
                            let e = i128::from(j != 2);
                            put(a, b, c, 2 * d, 0);
                            put(b, c, a, -d, e);
                            put(c, a, b, -d, -e);
                        }
                        f.put(r);
                    }
                }
            }
        }
    }

    // Restrict to multidegrees hit by two b letters 0 and 2 on a^2, vector 02.
    let b = (1 << 4) | (1 << 6);
    let degree = |x: usize, j: usize| {
        let (k, h) = (0..3)
            .flat_map(|k| (0..=k).map(move |h| (k, h)))
            .nth(j / 5)
            .unwrap();
        std::array::from_fn::<_, 3, _>(|d| {
            usize::from(k == d) + usize::from(h == d) + ((x >> (4 * d)) & 15).count_ones() as usize
        })
    };
    let mut hits = M::new();
    for x in 0..4096usize {
        if x & b == b && x.count_ones() == 5 {
            hits.entry(degree(x, 0)).or_insert(vec![]).push(x);
        }
    }
    for (w, xs) in hits {
        let mut a = Rank::default();
        for p in f.0.values() {
            let i = *p.first_key_value().unwrap().0;
            for h in (0..4096usize).filter(|h| h.count_ones() == 4) {
                let mut g = degree(h, i % m);
                g[i / m / 4] += 1;
                if g != w {
                    continue;
                }
                let mut r = Row::new();
                for (&j, &v) in p {
                    let bit = 1 << (j / m);
                    if h & bit == 0 {
                        assert_eq!(degree(h + bit, j % m), w);
                        ax(
                            &mut r,
                            (h + bit) * m + j % m,
                            if (h & (bit - 1)).count_ones() % 2 == 0 {
                                v
                            } else {
                                -v
                            },
                        );
                    }
                }
                a.put(r);
            }
        }
        let rank = a.0.len();
        let mut ex = vec![];
        for x in &xs {
            if a.put(Row::from([(*x * m, 1)])) {
                ex.push(format!("{:03x}", x));
            }
        }
        println!(
            "{w:?} count {} rel {rank} survivors {} {ex:?}",
            xs.len(),
            ex.len()
        );
    }
}
