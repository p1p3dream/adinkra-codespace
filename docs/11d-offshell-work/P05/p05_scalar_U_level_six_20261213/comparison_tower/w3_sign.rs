// Independent spin and exterior-symbol controls, integer coefficients.
use std::collections::BTreeMap as M;
fn s(a: usize) -> i64 {
    1 - 2 * (a.count_ones() % 2) as i64
}
type A = (usize, i64);
fn flip((a, b): A, i: usize, up: bool) -> A {
    let k = 1 << i;
    (
        a ^ k,
        if (a & k == 0) == up {
            b * s(a & (k - 1))
        } else {
            0
        },
    )
}
fn short((a, b): A, i: usize) -> A {
    flip((a, s(a) * b), i, true)
}
fn pair((a, b): A, (u, v): A) -> i64 {
    if a ^ u != 31 {
        0
    } else {
        b * v
            * if a.count_ones() % 2 == 1 {
                s(a & 21)
            } else {
                s(u & 21)
            }
    }
}
type Symbol = M<[usize; 6], i64>;
fn term(out: &mut Symbol, mut a: [usize; 6], mut f: i64) {
    a[..3].sort();
    for i in 3..6 {
        for j in i + 1..6 {
            if a[i] == a[j] {
                return;
            }
            if a[i] > a[j] {
                f = -f
            }
        }
    }
    a[3..].sort();
    *out.entry(a).or_default() += f;
    out.retain(|_, x| *x != 0);
}
fn highest(m: i64) -> bool {
    // hole basis X_i X_j x; the last three entries are exterior.
    let mut y = Symbol::new();
    term(&mut y, [0, 0, 0, 16, 24, 0], -m);
    term(&mut y, [0, 0, 16, 16, 8, 0], -3);
    assert_eq!(y.len(), 2);
    (0..5).all(|i| {
        let mut z = Symbol::new();
        for (&a, &b) in &y {
            for j in 0..6 {
                let (k, v) = if i == 4 {
                    flip((a[j], b), i, false)
                } else {
                    flip(flip((a[j], b), i, false), i + 1, true)
                };
                let mut t = a;
                t[j] = k;
                term(&mut z, t, v)
            }
        }
        z.is_empty()
    })
}
fn g(a: A, t: i64) -> [i64; 32] {
    let mut r = [0; 32];
    let b = short(a, 4);
    r[a.0] = a.1;
    r[b.0] -= t * b.1;
    r
}
fn main() {
    assert!(highest(3) && !highest(-3) && !highest(4));
    let mut n = 0;
    for i in 0..4 {
        for b in [false, true] {
            let op = |a| flip(flip((a, 1), 4, b), i, true);
            for a in 0usize..32 {
                let (z, y) = op(a);
                if y != 0 {
                    assert_eq!(z, (a ^ 16) | (1 << i));
                    assert_eq!(y, s((a & 15) ^ (a & ((1 << i) - 1))))
                }
                for k in 0..32 {
                    assert_eq!(pair(op(a), (k, 1)) + pair((a, 1), op(k)), 0);
                    n += 1;
                }
            }
        }
    }
    for t in [-2, -1, 0, 1, 2] {
        let x = g((0, 1), t);
        for i in 0..5 {
            let a = g(short((0, 1), i), t);
            let mut z = [0; 32];
            if i == 4 {
                z[16] = -t
            } else {
                for (h, v) in x.iter().enumerate() {
                    for b in [false, true] {
                        let (k, f) = flip(flip((h, *v), 4, b), i, true);
                        z[k] += if b { t * t * f } else { f };
                    }
                }
            }
            assert_eq!(z, a.map(|v| -t * v));
            for j in 0..5 {
                if i == j {
                    continue;
                }
                let b = g(short(short((0, 1), j), i), t);
                let k = (1 << i) | (1 << j);
                let mut c = [0; 32];
                c[k] = if i < j { -1 } else { 1 };
                if k & 16 == 0 {
                    c[k | 16] = -t * c[k]
                }
                assert_eq!(b, c);
            }
        }
    }
    println!("highest: coefficient 3; sign and 4 rejected; {n} Clifford pair controls; transported first and ordered second flips, five parameter values passed");
}
