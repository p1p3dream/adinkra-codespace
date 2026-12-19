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
fn t(i: usize, j: usize, k: usize) -> usize {
    (i.min(j) + i.max(j) * (1 + i.max(j)) / 2) * 5 + k
}
fn insert(r: &mut Row, [a, b, i, j, k]: [usize; 5], x: i128) {
    if a != b {
        ax(r, pair(a, b) * 75 + t(i, j, k), if a < b { x } else { -x })
    }
}
fn dec() -> Vec<[usize; 5]> {
    let mut v = vec![[0; 5]; 750];
    for b in 1..5 {
        for a in 0..b {
            for i in 0..5 {
                for j in 0..=i {
                    for k in 0..5 {
                        v[pair(a, b) * 75 + t(i, j, k)] = [a, b, i, j, k];
                    }
                }
            }
        }
    }
    v
}
fn gen(r: &Row, h: usize, l: usize, d: &[[usize; 5]]) -> Row {
    let mut v = Row::new();
    for (&j, &x) in r {
        let a = d[j];
        for u in 0..5 {
            if a[u] == if u == 4 { l } else { h } {
                let mut b = a;
                b[u] = if u == 4 { h } else { l };
                insert(&mut v, b, if u == 4 { -x } else { x });
            }
        }
    }
    v
}
fn main() {
    let d = dec();
    let mut tr = Rank::default();
    for a in 0..10 {
        for i in 0..5 {
            let mut r = Row::new();
            for j in 0..5 {
                ax(&mut r, a * 75 + t(i, j, j), 1)
            }
            assert!(tr.put(r))
        }
    }
    let mut lines = vec![];
    for h in 1..=4 {
        let mut r = Row::new();
        match h {
            1 => insert(&mut r, [0, 1, 0, 0, 4], 1),
            2 => {
                for i in 1..5 {
                    insert(&mut r, [0, i, 0, 0, i], 1)
                }
            }
            3 => {
                for i in 0..3 {
                    insert(&mut r, [i, (i + 1) % 3, (i + 2) % 3, 0, 4], 1)
                }
            }
            _ => {
                for i in 0..5 {
                    insert(&mut r, [0, i, 0, 1, i], 1);
                    insert(&mut r, [1, i, 0, 0, i], -1)
                }
            }
        }
        for i in 0..4 {
            assert!(!tr.clone().put(gen(&r, i + 1, i, &d)))
        }
        let mut e = tr.clone();
        let mut v = vec![r];
        let mut w = vec![];
        while let Some(x) = v.pop() {
            if e.put(x.clone()) {
                for j in 0..4 {
                    v.push(gen(&x, j, j + 1, &d))
                }
                w.push(x)
            }
        }
        println!("type {h}: {}", w.len());
        assert_eq!(w.len(), [450, 35, 175, 40][h - 1]);
        lines.push(w)
    }
    for shared in [false, true] {
        let mut f = Rank::default();
        for j in [0, 750] {
            for r in tr.0.values() {
                assert!(f.put(r.iter().map(|(&k, &x)| (k + j, x)).collect()));
            }
        }
        for (i, rows) in lines.iter().enumerate() {
            for r in rows {
                let mut z = Row::new();
                if i == 0 || i == 3 && shared {
                    z = r.clone()
                }
                if i == 2 || i == 3 && shared {
                    for (&k, &x) in r {
                        ax(&mut z, k + 750, x)
                    }
                }
                if !z.is_empty() {
                    assert!(f.put(z))
                }
            }
        }
        let mut top = Rank::default();
        let mut skew = Rank::default();
        let bet = |i: usize, j: usize| {
            let [a, b, ..] = d[75 * i];
            let [c, g, ..] = d[75 * j];
            if (1 << a | 1 << b | 1 << c | 1 << g) != 15 || a == c || a == g || b == c || b == g {
                0
            } else {
                (-1i128).pow(
                    (usize::from(a > c)
                        + usize::from(a > g)
                        + usize::from(b > c)
                        + usize::from(b > g)) as u32,
                )
            }
        };
        for i in 0..5 {
            let mut r = Row::new();
            for j in 0..5 {
                ax(&mut r, 200000 + t(i, j, j), 1)
            }
            assert!(top.put(r.clone()));
            assert!(top.put(r.iter().map(|(k, x)| (k + 75, *x)).collect()));
        }
        for v in f.0.values() {
            skew.put(v.iter().map(|(&j, &x)| (200000 + j, x)).collect());
        }
        for r in f.0.values() {
            for u in 0..10 {
                let mut y = Row::new();
                for (&i, &x) in r {
                    let off = i / 750;
                    let a = i % 750 / 75;
                    let j = i % 75;
                    if u != a {
                        ax(
                            &mut y,
                            off * 4000 + pair(u, a) * 75 + j,
                            if u < a { x } else { -x },
                        );
                    }
                    ax(&mut y, 200000 + off * 75 + j, bet(u, a) * x);
                }
                top.put(y);
                for v in 0..u {
                    let mut z = Row::new();
                    for (&i, &x) in r {
                        let off = i / 750;
                        let a = i % 750 / 75;
                        let j = i % 75;
                        if u != a && v != a {
                            let mut p = [u, v, a];
                            p.sort();
                            ax(
                                &mut z,
                                off * 75000 + ((p[0] * 10 + p[1]) * 10 + p[2]) * 75 + j,
                                if a < v || a > u { -x } else { x },
                            )
                        }
                        ax(&mut z, 200000 + off * 750 + v * 75 + j, bet(u, a) * x);
                        ax(&mut z, 200000 + off * 750 + u * 75 + j, -bet(v, a) * x);
                    }
                    skew.put(z);
                }
            }
        }
        let topgain = top.0.range(200000..).count() - 10;
        let skewgain = skew.0.range(200000..).count() - f.0.len();
        assert_eq!((topgain, skewgain), (0, if shared { 360 } else { 0 }));
        println!(
            "shared {shared} top {} skew {}",
            top.0.range(200000..).count() - 10,
            skew.0.range(200000..).count() - f.0.len()
        );
    }
}
