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
    for (u, v, j, par, types, expected) in [
        (
            [6, 6, 4, 2, 2],
            [6, 6, 2, 2, 2],
            2,
            0,
            [[3, 1, 1, 1, 1], [2, 2, 2, 0, 0], [2, 2, 0, 0, 0], [1; 5]],
            [2, -1, 0, 0],
        ),
        (
            [6, 4, 4, 4, 4],
            [4; 5],
            3,
            1,
            [[5, 1, 1, 1, 1], [3, 3, 1, 1, 1], [3, 1, 1, 1, 1], [1; 5]],
            [1, 2, -1, 0],
        ),
        (
            [5, 5, 5, 5, 3],
            [5, 5, 5, 5, 1],
            2,
            1,
            [
                [5, 3, 1, 1, 1],
                [5, 1, 1, 1, 1],
                [3, 3, 1, 1, 1],
                [3, 1, 1, 1, 1],
            ],
            [3, 1, -1, 0],
        ),
        (
            [7, 7, 3, 3, 3],
            [7, 7, 3, 3, 1],
            2,
            1,
            [
                [5, 3, 1, 1, 1],
                [5, 1, 1, 1, 1],
                [3, 3, 1, 1, 1],
                [3, 1, 1, 1, 1],
            ],
            [7, 1, -1, 0],
        ),
    ] {
        let mut parents = vec![];
        for a in (u[0].max(v[0])..=21).step_by(2) {
            for b in (u[1].max(v[1])..=u[0].min(v[0])).step_by(2) {
                for c in (u[2].max(v[2])..=u[1].min(v[1])).step_by(2) {
                    for d in (u[3].max(v[3])..=u[2].min(v[2])).step_by(2) {
                        for e in (u[4].max(v[4])..=u[3].min(v[3])).step_by(2) {
                            let w = [a, b, c, d, e];
                            if w.iter().sum::<i32>() / 2 % 2 == par {
                                parents.push(w);
                            }
                        }
                    }
                }
            }
        }
        let mut wrong = [0; 4];
        let mut cut = [0; 4];
        for (i, x) in types.into_iter().enumerate() {
            let f = alternant(x);
            for w in [u, v] {
                let z = f(plus(w, R));
                cut[i] += z.iter().sum::<i64>() - z[8 - j];
                wrong[i] += z.iter().sum::<i64>() - z[8 + j];
            }
            let mut cache = HashMap::new();
            for w in &parents {
                for k in 0..32u32 {
                    let shifted = std::array::from_fn(|q| w[q] + R[q] + 2 * ((k >> q) & 1) as i32);
                    let n = *cache
                        .entry(shifted)
                        .or_insert_with(|| f(shifted).iter().sum::<i64>())
                        * if k.count_ones() % 2 == 0 { 1 } else { -1 };
                    cut[i] -= n;
                    wrong[i] -= n;
                }
            }
        }
        assert_eq!(cut, expected);
        assert_ne!(wrong, expected);
        println!("{u:?}/{v:?} {cut:?} reversed sign {wrong:?} rejected");
    }
}
