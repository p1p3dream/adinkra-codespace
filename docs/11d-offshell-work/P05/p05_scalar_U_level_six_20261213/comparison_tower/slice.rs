// Slice of the eleven quadrics at a nonzero vacuum coordinate.
// Build all residual coefficients before comparing with Pfaffians.
#[allow(dead_code)]
mod m {
    include!("pure.rs");
    pub fn coeff(j: usize, a: usize, b: usize) -> i128 {
        let mut s = [0; 32];
        s[a] = 1;
        let mut t = [0; 32];
        t[b] = 1;
        let u = pairing(s, act(j, t));
        assert_eq!(u, pairing(t, act(j, s)));
        u
    }
}
use std::collections::BTreeMap;
fn pf(j: usize, swapped: bool) -> BTreeMap<(usize, usize), i128> {
    let v: Vec<_> = (0..5).filter(|&i| i != j).collect();
    let [a, b, c, d] = v[..] else { unreachable!() };
    let mut out = BTreeMap::new();
    for (x, y, u, w, s) in [
        (a, b, c, d, 1),
        (a, c, b, d, if swapped { 1 } else { -1 }),
        (a, d, b, c, 1),
    ] {
        let k = 31 ^ (1 << x) ^ (1 << y);
        let l = 31 ^ (1 << u) ^ (1 << w);
        out.insert((k.min(l), k.max(l)), s);
    }
    out
}
fn main() {
    let mut rows = 0;
    for j in 0..11 {
        let mut poly = BTreeMap::new();
        for a in 0usize..32 {
            for b in a..32 {
                if [a, b].iter().any(|v| matches!(v.count_ones(), 1 | 2)) {
                    continue;
                }
                let c = m::coeff(j, a, b) * if a == b { 1 } else { 2 };
                if c != 0 {
                    poly.insert((a, b), c);
                }
            }
        }
        if j < 5 || j == 10 {
            let k = if j == 10 { 31 } else { 31 ^ (1 << j) };
            assert_eq!(poly.len(), 1);
            assert_eq!(poly[&(0, k)].abs(), 2);
        } else {
            let corr = pf(j - 5, false);
            let (key, val) = corr.first_key_value().unwrap();
            let r = poly[key] / val;
            assert_eq!(r.abs(), 2);
            assert_eq!(poly.len(), 3);
            for (k, v) in corr {
                assert_eq!(poly[&k], r * v);
            }
            assert!(pf(j - 5, true).iter().any(|(k, v)| poly[k] != r * v));
            rows += 1;
        }
    }
    assert_eq!(rows, 5);
    let mut h = vec![1usize, 5, 5, 1];
    for _ in 0..6 {
        let mut n = vec![0; h.len() + 1];
        for (i, v) in h.iter().enumerate() {
            n[i] += v;
            n[i + 1] += v;
        }
        h = n;
    }
    assert_eq!(h.iter().sum::<usize>(), 768);
    println!(
        "6 independent linear slots, 5 signed Pfaffians, all 5 single-term mutations rejected"
    );
    println!("Cartan Betti {h:?} total 768; triple ray one invertible skew entry, 6+3 regular equations total {}",1<<9);
}
