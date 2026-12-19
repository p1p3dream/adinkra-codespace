// Independent polarization of the vector/two-form quartic. Commuting spinor coordinates.
#[allow(dead_code)]
mod model {
    include!("pure.rs");
    pub fn pair(i: usize, j: Option<usize>, a: usize, b: usize) -> i128 {
        let mut u = [0; 32];
        u[a] = 1;
        let mut v = [0; 32];
        v[b] = 1;
        let w = match j {
            None => act(i, v),
            Some(j) => {
                let l = act(i, act(j, v));
                let r = act(j, act(i, v));
                std::array::from_fn(|m| l[m] - r[m])
            }
        };
        pairing(u, w)
    }
    pub fn c_rank(mask: usize) -> usize {
        let mut c = vec![];
        for i in 0..11 {
            let mut r = [0; 32];
            for j in 0..11 {
                for a in [0, mask] {
                    for b in [0, mask] {
                        r[j] += pair(i, Some(j), a, b);
                    }
                }
            }
            c.push(r);
        }
        rank(c)
    }
}
use std::collections::BTreeMap;
fn poly(i: usize, j: Option<usize>) -> Vec<(usize, usize, i128)> {
    let mut v = vec![];
    for a in 0..32 {
        for b in 0..=a {
            let n = model::pair(i, j, a, b);
            assert_eq!(n, model::pair(i, j, b, a));
            if n != 0 {
                v.push((a, b, if a == b { n } else { 2 * n }));
            }
        }
    }
    v
}
fn main() {
    let mut total = 0;
    let mut altered = 0;
    let b: Vec<_> = (0..11).map(|i| poly(i, None)).collect();
    for i in 0..11 {
        let mut p = BTreeMap::new();
        let mut m = BTreeMap::new();
        for j in 0..11 {
            let dual = if j == 10 { 10 } else { (j + 5) % 10 };
            for (a, c, t) in poly(i, Some(j)) {
                for &(u, v, r) in &b[dual] {
                    let mut w = [a, c, u, v];
                    w.sort();
                    *p.entry(w).or_insert(0) += t * r * if j == 10 { 1 } else { 2 };
                    *m.entry(w).or_insert(0) += t * r;
                }
            }
        }
        assert!(p.values().all(|&n| n == 0));
        total += p.len();
        altered += m.values().filter(|&&n| n != 0).count();
    }
    assert!(altered > 0);
    for m in 0usize..32 {
        if m.count_ones() == 3 {
            assert_eq!(model::c_rank(m), 2);
        }
    }
    assert_eq!(model::c_rank(0), 0);
    println!("all 11 quartic identities, {total} addressed monomials, wrong inverse metric breaks {altered}; two-form rank 0 at x, rank 2 on all ten triples");
}
