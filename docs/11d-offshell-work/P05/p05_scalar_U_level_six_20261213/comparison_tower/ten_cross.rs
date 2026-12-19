// Direct shifted alternants at the actual obstruction rows. No dominant-weight folding.
use std::collections::HashMap;
type W = [i32; 5];
const R: W = [8, 6, 4, 2, 0];
fn plus(u: W, v: W) -> W {
    std::array::from_fn(|i| u[i] + v[i])
}
fn orbit(x: W) -> Vec<(W, i64)> {
    fn rec(j: usize, v: &mut W, z: i64, o: &mut Vec<(W, i64)>) {
        if j < 5 {
            for k in j..5 {
                v.swap(j, k);
                rec(j + 1, v, if j != k { -z } else { z }, o);
                v.swap(j, k);
            }
            return;
        }
        for s in (0..32usize).filter(|s| s.count_ones() % 2 == 0) {
            o.push((
                std::array::from_fn(|i| v[i] * (1 - 2 * ((s >> i) as i32 & 1))),
                z,
            ));
        }
    }
    let mut o = vec![];
    rec(0, &mut plus(x, R), 1, &mut o);
    assert_eq!(o.len(), 1920);
    o
}
fn main() {
    let mut m = HashMap::<W, [i64; 17]>::new();
    m.entry([0; 5]).or_default()[0] = 1;
    for b in (0..32usize).filter(|s| s.count_ones() % 2 == 0) {
        let delta = std::array::from_fn(|i| -1 + 2 * ((b >> i) as i32 & 1));
        for (w, t) in m.clone() {
            let p = m.entry(plus(w, delta)).or_default();
            for i in 0..16 {
                p[i + 1] += t[i];
            }
        }
    }
    let m = &m;
    let alternant = |x: W| {
        let mut o = orbit(x);
        if x[4] != 0 {
            let mut a = x;
            a[4] *= -1;
            o.extend(orbit(a));
        }
        move |w: W| {
            let mut t = [0i64; 17];
            for &(v, s) in &o {
                if let Some(z) = m.get(&std::array::from_fn(|i| w[i] - v[i])) {
                    for j in 0..17 {
                        t[j] += s * z[j];
                    }
                }
            }
            t
        }
    };
    let scale = 1581170716125i128;
    for (a, b, h, want) in [
        (
            [2, 2, 2, 0, 0],
            [2, 2, 0, 0, 0],
            [3, 1, 1, 1, 1],
            3369794400 - 748843200i128,
        ),
        (
            [3, 3, 3, 1, 1],
            [3, 3, 1, 1, 1],
            [7, 7, 3, 3, 3],
            -120126930 + 154448910,
        ),
        (
            [3; 5],
            [3, 3, 3, 3, 1],
            [3, 1, 1, 1, 1],
            -1053060750 + 1006258050,
        ),
        ([5, 3, 3, 3, 1], [5, 3, 3, 1, 1], [5; 5], -60843510),
    ] {
        let (f, g) = (alternant(a), alternant(b));
        let mut z = 0;
        let mut r = 0;
        let mut deleted = None;
        for mask in 0..32usize {
            let w: W = std::array::from_fn(|i| h[i] + R[i] + 2 * ((mask >> i) as i32 & 1));
            let (x, y) = (f(w), g(w));
            let p = w.iter().map(|&i| i as i128).product::<i128>();
            let s = if mask.count_ones() % 2 == 0 { 1 } else { -1 };
            let mut v = 0;
            for j in 0..17 {
                let n = s * (x[j] + y[j]);
                z += n;
                v += n as i128 * (8 - j as i128);
            }
            assert_eq!((v * scale) % p, 0);
            let q = v * scale / p;
            r += q;
            if q != 0 {
                deleted = Some(q);
            }
        }
        assert_eq!((z, r), (0, want));
        assert_ne!(r, 0);
        assert_ne!(r - deleted.unwrap(), want);
        assert_ne!(-r, want);
        println!(
            "{a:?}+{b:?} parent {h:?} ordinary {z} scaled trace {r} sign and omission rejected"
        );
    }
    for x in [
        [1; 5],
        [3, 1, 1, 1, 1],
        [3, 3, 1, 1, 1],
        [3, 3, 3, 1, 1],
        [5, 1, 1, 1, 1],
        [5, 3, 1, 1, 1],
        [2, 2, 0, 0, 0],
        [0; 5],
    ] {
        let z = alternant(x)(R);
        let v: Vec<_> = z
            .iter()
            .enumerate()
            .filter(|(_, n)| **n != 0)
            .map(|(j, n)| (8 - j as i64, *n))
            .collect();
        if x == [1; 5] {
            assert_eq!(v, [(7, 1), (-7, 1)]);
        }
        if x == [3, 1, 1, 1, 1] {
            assert!(v.is_empty());
        }
        println!("axis {x:?} {v:?}");
    }
}
