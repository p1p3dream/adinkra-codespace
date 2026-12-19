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
    fn gcd(x: i128, y: i128) -> i128 {
        if y == 0 {
            x.abs()
        } else {
            gcd(y, x % y)
        }
    }
    let p = |u: W| u.iter().map(|&x| x as i128).product::<i128>();
    for (u, e, keys) in [
        (
            [4; 5],
            3i128,
            vec![
                (7, [3, 1, 1, 1, 1]),
                (1, [1; 5]),
                (0, [0; 5]),
                (3, [2, 2, 0, 0, 0]),
                (27, [5, 1, 1, 1, 1]),
            ],
        ),
        (
            [7, 7, 3, 3, 3],
            2,
            vec![
                (9, [3, 3, 3, 1, 1]),
                (8, [3, 3, 1, 1, 1]),
                (7, [3, 1, 1, 1, 1]),
            ],
        ),
    ] {
        let scale = if e == 3 {
            16605388800i128
        } else {
            1581170716125
        };
        let mut parents = vec![];
        for i in (u[0]..=19).step_by(2) {
            for j in (u[2]..=u[1]).step_by(2) {
                parents.push([i, u[1], j, u[3], u[4]]);
            }
        }
        let names: Vec<_> = keys.iter().map(|(id, _)| *id).collect();
        let fs: Vec<_> = keys.iter().map(|(_, x)| alternant(*x)).collect();
        println!("mu {u:?} slope {e} ids {names:?}");
        for f in &fs {
            let q = f(plus(u, R));
            for (j, &v) in q.iter().enumerate() {
                if v != 0 {
                    assert_eq!(8 - j as i128, e);
                }
            }
        }
        let mut cache = HashMap::new();
        let mut tot = vec![0i128; fs.len()];
        for b in parents {
            let mut ord = vec![0i128; fs.len()];
            let mut delta = ord.clone();
            for mask in 0..32usize {
                let w = std::array::from_fn(|i| b[i] + R[i] + 2 * ((mask >> i) as i32 & 1));
                let t = cache
                    .entry(w)
                    .or_insert_with(|| fs.iter().map(|f| f(w)).collect::<Vec<_>>());
                for (i, v) in t.iter().enumerate() {
                    let mut d = 0;
                    for (j, &n) in v.iter().enumerate() {
                        let z = (if mask.count_ones() % 2 == 0 { 1 } else { -1 }) * (n as i128);
                        ord[i] += z;
                        d += (8 - j as i128) * z;
                    }
                    assert_eq!((d * scale) % p(w), 0);
                    delta[i] += (d * scale / p(w)) * p(plus(u, R));
                }
            }
            for i in 0..fs.len() {
                tot[i] += ord[i];
                delta[i] -= scale * e * ord[i];
            }
            if ord.iter().chain(&delta).any(|&n| n != 0) {
                let common = delta.iter().copied().fold(scale, gcd);
                let q: Vec<_> = delta.iter().map(|n| n / common).collect();
                println!("{b:?} m {ord:?} residual {q:?}/{}", scale / common);
            }
        }
        for (i, f) in fs.iter().enumerate() {
            assert_eq!(tot[i], f(plus(u, R)).iter().sum::<i64>() as i128);
        }
        println!("total {tot:?}");
    }
}
