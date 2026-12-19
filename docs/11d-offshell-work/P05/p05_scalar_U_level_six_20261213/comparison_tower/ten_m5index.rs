// Flat of all nonzero support rows; columns in [-1,1]. Integer elimination only.
use std::collections::{BTreeMap, BTreeSet};
type W = [i64; 5];
type R = Vec<W>;
fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.abs()
}
fn pivot(a: W) -> usize {
    a.iter().position(|&x| x != 0).unwrap()
}
fn norm(a: W) -> W {
    let mut g = a.iter().copied().fold(0, gcd);
    if g == 0 {
        return a;
    }
    if a[pivot(a)] < 0 {
        g = -g;
    }
    a.map(|x| x / g)
}
fn clear(v: W, b: W) -> W {
    let j = pivot(b);
    if v[j] == 0 {
        return v;
    }
    norm(std::array::from_fn(|k| b[j] * v[k] - v[j] * b[k]))
}
fn push(q: &R, mut a: W) -> R {
    for &b in q {
        a = clear(a, b);
    }
    if a == [0; 5] {
        return q.clone();
    }
    a = norm(a);
    let mut r: R = q.iter().map(|&b| clear(b, a)).collect();
    r.push(a);
    r.sort_by_key(|&b| pivot(b));
    r
}
fn nz(a: W) -> usize {
    a.iter().filter(|&&l| l != 0).count()
}

// Modulo three, detect a second ambient signature with all entries nonzero.
fn main() {
    for m in [[1, 1, 1, 2, 2], [1, 1, 2, 2, 2], [1, 1, 1, 1, 2]] {
        let mut checks = 0;
        let mut max = 0;
        for mask in 0..32 {
            let s: W = std::array::from_fn(|j| if mask >> j & 1 == 1 { 1 } else { -1 });
            let prop = |u: i64| (0..5).all(|j| (u * m[j] - s[j]) % 3 == 0);
            if prop(1) || prop(-1) {
                continue;
            }
            checks += 1;
            let mut q = R::new();
            let mut odd = false;
            for n in 1..243 {
                let mut y = n;
                let r: W = std::array::from_fn(|_| {
                    let z = y % 3;
                    y /= 3;
                    [0, 1, -1][z]
                });
                let dot = |v: W| v.iter().zip(r).map(|(a, b)| a * b).sum::<i64>();
                if dot(m) == 0 && dot(s) % 3 == 0 {
                    q = push(&q, r);
                    odd |= nz(r) % 2 == 1;
                }
            }
            if odd {
                max = max.max(q.len());
            }
        }
        assert_eq!(checks, 30);
        assert!(max < 4);
        println!("{m:?} checked {checks}, max rank with odd row {max}");
    }
}
