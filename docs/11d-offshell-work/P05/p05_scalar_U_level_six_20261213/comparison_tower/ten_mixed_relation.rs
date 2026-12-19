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
fn main() {
    let n = 12;
    let m = 45;
    let val = 100000;
    for mask in [17usize] {
        let mut f = Rank::default();
        for j in 0..5 {
            if mask >> j & 1 == 0 {
                continue;
            }
            let mut spins = kernel();
            if j <= 1 {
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
        let mut skew = Rank::default();
        let mut top = Rank::default();
        for r in f.0.values() {
            skew.put(r.iter().map(|(&i, &x)| (val + i, x)).collect());
        }
        for r in f.0.values() {
            for u in 0..n {
                let mut y = Row::new();
                for (&i, &x) in r {
                    let a = i / m;
                    let j = i % m;
                    if u != a {
                        ax(&mut y, pair(u, a) * m + j, if u < a { x } else { -x });
                    }
                    ax(&mut y, val + j, bet(u, a) * x);
                }
                top.put(y);
                for v in 0..u {
                    let mut z = Row::new();
                    for (&i, &x) in r {
                        let a = i / m;
                        let j = i % m;
                        if u != a && v != a {
                            let mut p = [u, v, a];
                            p.sort();
                            ax(
                                &mut z,
                                ((p[0] * n + p[1]) * n + p[2]) * m + j,
                                if a < v || a > u { -x } else { x },
                            );
                        }
                        ax(&mut z, val + v * m + j, bet(u, a) * x);
                        ax(&mut z, val + u * m + j, -bet(v, a) * x);
                    }
                    skew.put(z);
                }
            }
        }
        let mut extra = Rank::default();
        for r in f.0.values() {
            extra.put(r.clone());
        }
        for r in skew.0.range(val..).map(|(_, r)| r) {
            extra.put(r.iter().map(|(i, x)| (i - val, *x)).collect());
        }
        println!("old {} new {}", f.0.len(), extra.0.len());
        for j in 0..12 {
            for h in 0..6 {
                let mut r = Row::new();
                let i = 45 * j + 5 * h;
                ax(&mut r, i, 1);
                if !f.clone().put(r.clone()) {
                    continue;
                }
                if !extra.clone().put(r) {
                    println!("killed X({j}) Sym {h} v02");
                    return;
                }
            }
        }
        for (&i, r) in extra.0.iter().filter(|(i, _)| **i % 45 < 30).take(6) {
            println!("sample {i} {r:?}");
        }
    }
}
