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
    let u = [5, 5, 5, 5, 3];
    let v = [7, 5, 5, 5, 3];
    let h = [4, 0, 0, 0, 0];
    for (x, m0, m2, n2, weights) in [
        ([5, 3, 1, 1, 1], 1, 0, 1, [1, 0, 1]),
        ([5, 1, 1, 1, 1], 0, 0, 0, [0, 0, 0]),
        ([3, 3, 1, 1, 1], 0, 1, 0, [-2, 1, 0]),
    ] {
        let f = alternant(x);
        let mut a = [0; 17];
        a[8] = m0;
        a[6] = m2;
        let mut b = [0; 17];
        b[6] = n2;
        assert_eq!(f(plus(u, R)), a);
        assert_eq!(f(plus(v, R)), b);
        let mut out = [0; 3];
        for (j, w) in [h, u, v].iter().enumerate() {
            for i in 0..32usize {
                let n: W = std::array::from_fn(|k| w[k] + R[k] + 2 * ((i >> k) as i32 & 1));
                let val = f(n).iter().sum::<i64>();
                out[j] += if i.count_ones() % 2 == 0 { val } else { -val };
            }
        }
        assert_eq!(out, weights);
        println!("{x:?}: mu (0,2)=({m0},{m2}); nu (2)={n2}; H2,mu,nu={out:?}");
    }
    let p = |x: W| plus(x, R).into_iter().map(i64::from).product::<i64>();
    assert_eq!(15 * p(u), 13 * p(v));
    let slope = 2 * 15 * p(u) / p(v);
    assert_eq!(slope, 26);
    assert_ne!(slope * (30 - slope), 0);
    println!(
        "P(mu)={} P(nu)={} slope={slope}/15 product={}/225",
        p(u),
        p(v),
        slope * (30 - slope)
    );
    // An exact two by two boundary model: the rank bound can be saturated when a=c.
    let l = [[slope, 1], [slope * (30 - slope), 30 - slope]];
    let valid = |z: [[i64; 2]; 2]| {
        (0..2).all(|i| (0..2).all(|j| z[i][0] * z[0][j] + z[i][1] * z[1][j] == 30 * z[i][j]))
    };
    assert!(valid(l));
    for i in 0..2 {
        for j in 0..2 {
            for factor in [0, -1] {
                let mut z = l;
                z[i][j] *= factor;
                assert!(!valid(z));
            }
        }
    }
    println!("boundary model: 15 L={l:?}, L^2=2L, rank 1; eight omissions/sign changes rejected");
}
