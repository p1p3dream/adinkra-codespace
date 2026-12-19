// Independent direct polarization, over integers. Index 0 on A is the first axis.
use std::collections::BTreeMap as Map;
type R = Map<usize, i128>;
fn add(r: &mut R, i: usize, x: i128) {
    if x != 0 {
        let v = r.entry(i).or_default();
        *v += x;
        if *v == 0 {
            r.remove(&i);
        }
    }
}
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
const END: usize = 1_000_000;
#[derive(Default)]
struct Solver {
    rows: Map<usize, R>,
    n: usize,
}
impl Solver {
    fn put(&mut self, mut v: R) -> bool {
        self.n += 1;
        while let Some((&k, &s)) = v.first_key_value() {
            if k == END {
                println!(
                    "integer contradiction at row {} with {} prior pivots, RHS {s}",
                    self.n,
                    self.rows.len()
                );
                return true;
            }
            if let Some(w) = self.rows.get(&k) {
                let t = w[&k];
                let f = gcd(s, t);
                for x in v.values_mut() {
                    *x *= t / f;
                }
                for (&j, &x) in w {
                    add(&mut v, j, -x * (s / f));
                }
                let c = v.values().copied().fold(0, gcd);
                if c > 1 {
                    for x in v.values_mut() {
                        *x /= c;
                    }
                }
            } else {
                self.rows.insert(k, v);
                return false;
            }
        }
        false
    }
}
fn alt(a: usize, b: usize, i: usize, j: usize) -> i128 {
    i128::from((a, b) == (i, j)) - i128::from((a, b) == (j, i))
}
fn om(a: usize, b: usize) -> i128 {
    alt(a, b, 0, 1) + alt(a, b, 2, 3)
}
fn p(a: usize, b: usize) -> i128 {
    alt(a / 4, b / 4, 0, 1) * om(a % 4, b % 4)
}
fn spin(s: usize, t: usize, h: usize) -> R {
    let mut v = R::new();
    match h {
        2 => {
            add(&mut v, 4 * s + t, 1);
            add(&mut v, 4 * t + s, 1);
        }
        1 => {
            add(&mut v, 4 * s + t, 2);
            add(&mut v, 4 * t + s, -2);
            for i in 0..4 {
                for j in 0..4 {
                    add(&mut v, 4 * i + j, -om(i, j) * om(s, t));
                }
            }
        }
        _ => {
            for x in 0..4 {
                add(&mut v, 4 * x + (x ^ 1), om(s, t) * om(x, x ^ 1));
            }
        }
    }
    v
}
fn relation(k: usize, d: usize) -> R {
    let mut r = R::new();
    for (v, c) in [
        (k / 4 * 3 + d % 12 / 4, 1),
        (d % 12 / 4 * 3 + k / 4, if d / 12 == 2 { 1 } else { -1 }),
    ] {
        let h = match d / 12 {
            0 => 0,
            1 => 1,
            _ => 2,
        };
        for (s, b) in spin(k % 4, d % 4, h) {
            for copy in 0..2 {
                if d / 12 != 2 && copy != (d / 12) % 2 {
                    continue;
                }
                let j = (v % 3) * 4 + s % 4 + 12 * copy;
                let u = (v / 3) * 4 + s / 4;
                add(&mut r, 24 * u + j, b * c);
            }
        }
    }
    r
}
fn form(u: usize, z: usize, g: usize) -> i128 {
    let sel = if g == 5 { 1 } else { 0 };
    if z / 12 != sel {
        return 0;
    }
    alt(u / 4, z % 12 / 4, 0, 2)
        * if g == 4 {
            i128::from(u % 4 == 0 && z % 4 == 0)
        } else {
            om(u % 4, z % 4)
        }
}
fn put_d(row: &mut R, u: usize, v: usize, ij: usize, c: i128) {
    if u > v {
        add(row, 288 * (12 * v + u) + ij, -c)
    } else if u < v {
        add(row, 288 * (12 * u + v) + ij, c)
    }
}
fn run(g: usize) {
    let (n, miss) = match g {
        0 => (12, vec![0, 1]),
        6 => (12, vec![0, 3]),
        4 => (12, vec![0, 2]),
        3 => (12, vec![1, 2]),
        5 => (24, vec![0, 1, 2]),
        _ => unreachable!(),
    };
    let mut s = Solver::default();
    println!("test {g} missing {miss:?} top dim {n}");
    // (0,1,2) here denote slot 3 on a, slot 4 on b (or a for a one-line
    // test), and slot 2 on a+b (or a). Include redundant tensor generators.
    for d in miss {
        for i in 0..12 {
            for j in 0..12 {
                let mut r = R::new();
                for (k, x) in relation(i, 12 * d + j) {
                    let h = k / 24;
                    let l = k % 24 % n;
                    add(&mut r, h * 24 + l, x);
                }
                if g == 0 || g == 6 {
                    for u in 0..12 {
                        let mut y = R::new();
                        for (&k, &x) in &r {
                            put_d(&mut y, u, k / 24, k % 24, x);
                            if k % 24 == 8 {
                                add(&mut y, END, p(u, k / 24) * x);
                            }
                        }
                        if s.put(y) {
                            return;
                        }
                    }
                } else {
                    assert_eq!(
                        r.iter()
                            .map(|(&k, &x)| x * form(k / 24, k % 24, g))
                            .sum::<i128>(),
                        0
                    );
                    for u in 0..12 {
                        for v in 0..u {
                            let mut y = R::new();
                            for (&k, &x) in &r {
                                put_d(&mut y, u, v, k, x);
                            }
                            assert!(!s.put(y));
                        }
                    }
                }
            }
        }
    }
    if g != 0 {
        for u in 0..12 {
            for v in 0..12 {
                for w in v..12 {
                    for z in 0..n {
                        let mut y = R::new();
                        put_d(&mut y, u, v, 24 * w + z, 1);
                        put_d(&mut y, u, w, 24 * v + z, 1);
                        add(
                            &mut y,
                            END,
                            -2 * p(v, w) * form(u, z, g)
                                + p(u, v) * form(w, z, g)
                                + p(u, w) * form(v, z, g),
                        );
                        if s.put(y) {
                            return;
                        }
                    }
                }
            }
        }
    }
    panic!("no contradiction {g}");
}
fn main() {
    for g in [0, 6, 4, 3, 5] {
        run(g)
    }
}
