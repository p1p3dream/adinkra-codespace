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
fn main() {
    for n in [12] {
        let m = 2 * n;
        let val = 100000;
        let omega = |s: usize, t: usize| {
            if s ^ t == 1 {
                if s < t {
                    1
                } else {
                    -1
                }
            } else {
                0
            }
        };
        let a: Vec<_> = (0..32u32).filter(|v| v.count_ones() == 2).collect();
        let sig = |i: usize, j: usize| {
            let x = a[i];
            let y = a[j];
            if x & y != 0 {
                0
            } else {
                (-1i128).pow(
                    (0..5)
                        .filter(|r| x >> r & 1 == 1)
                        .map(|r| (y & ((1 << r) - 1)).count_ones())
                        .sum(),
                )
            }
        };
        let bet = |i: usize, j: usize| {
            if n == 10 {
                if a[i] | a[j] == 15 {
                    sig(i, j)
                } else {
                    0
                }
            } else {
                match (i / 4, j / 4) {
                    (0, 1) => omega(i % 4, j % 4),
                    (1, 0) => -omega(i % 4, j % 4),
                    _ => 0,
                }
            }
        };
        for mask in [29usize, 31] {
            let mut f = Rank::default();
            if n == 10 {
                let mut base = M::<u32, Row>::new();
                let mut wedge = M::<u32, Row>::new();
                for i in 0..n {
                    for j in 0..=i {
                        if mask & 2 > 0 && i != j {
                            f.put(Row::from([(n * i + j, 1), (n * j + i, -1)]));
                        }
                        let mut v = Row::new();
                        ax(&mut v, n * i + j, 1);
                        ax(&mut v, n * j + i, 1);
                        let s = sig(i, j);
                        let q = a[i] | a[j];
                        if s != 0 {
                            for x in v.values_mut() {
                                *x *= s;
                            }
                            for (&p, &x) in &v {
                                ax(wedge.entry(q).or_default(), p, x);
                            }
                            if let Some(w) = base.get(&q) {
                                for (&p, &x) in w {
                                    ax(&mut v, p, -x);
                                }
                            } else {
                                base.insert(q, v);
                                continue;
                            }
                        }
                        if mask & 4 > 0 {
                            f.put(v);
                        }
                    }
                }
                if mask & 1 > 0 {
                    for v in wedge.values() {
                        f.put(v.clone());
                    }
                }
            } else {
                for x in 0..3 {
                    for y in 0..=x {
                        for b in [1, -1] {
                            let fun = |chan: usize, s: usize, t: usize, r: &mut Row, c| {
                                for off in [0usize, 12] {
                                    if ((chan == 3 || chan == 0) && off != 0)
                                        || ((chan == 4 || chan == 1) && off == 0)
                                    {
                                        continue;
                                    }
                                    ax(r, (4 * x + s) * m + 4 * y + t + off, c);
                                    ax(r, (4 * y + s) * m + 4 * x + t + off, c * b);
                                }
                            };
                            let h = if b == 1 { 0 } else { 3 };
                            for s in 0..4 {
                                for t in 0..=s {
                                    let mut v = Row::new();
                                    if mask >> (h + 2) & 1 == 1 {
                                        fun(h + 2, s, t, &mut v, 1);
                                        fun(h + 2, t, s, &mut v, 1);
                                        f.put(v.clone());
                                        v.clear();
                                    }
                                    if mask >> (h + 1) & 1 == 1 && s != t {
                                        fun(h + 1, s, t, &mut v, 1);
                                        fun(h + 1, t, s, &mut v, -1);
                                        if omega(s, t) != 0 {
                                            fun(h + 1, 0, 1, &mut v, 1);
                                            fun(h + 1, 1, 0, &mut v, -1);
                                        }
                                        f.put(v);
                                    }
                                }
                            }
                            if mask >> h & 1 == 1 {
                                let mut v = Row::new();
                                for s in 0..4 {
                                    fun(h, s, s ^ 1, &mut v, omega(s, s ^ 1));
                                }
                                f.put(v);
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
            let mut e = Rank::default();
            for r in f.0.values() {
                e.put(r.clone());
            }
            for r in skew.0.range(val..).map(|(_, r)| r) {
                let y: Row = r.iter().map(|(j, x)| (j - val, *x)).collect();
                if e.put(y.clone()) {
                    println!(
                        "extra {:?}",
                        y.iter()
                            .map(|(i, x)| (i / 24, i % 24, x))
                            .collect::<Vec<_>>()
                    );
                }
            }
            println!(
                "n={n} missing {mask:06b} size {} top {} skew {}",
                f.0.len(),
                top.0.range(val..).count(),
                skew.0.range(val..).count() - f.0.len()
            );
        }
    }
}
