use std::collections::{BTreeMap, BTreeSet};
type W = [i32; 4];
fn dot(x: W, y: W) -> i32 {
    (0..4).map(|j| x[j] * y[j]).sum()
}
fn main() {
    // X = (transverse vector - 1) times the spinor, doubled weights.
    let mut x = BTreeMap::new();
    for b in 0..16 {
        for i in 0..4 {
            for s in [-2, 2] {
                let w: W = std::array::from_fn(|j| {
                    (if b >> j & 1 == 0 { 1 } else { -1 }) + if i == j { s } else { 0 }
                });
                *x.entry(w).or_insert(0) += 1;
            }
        }
    }
    let mut roots = vec![];
    for i in 0..4 {
        let mut r = [0; 4];
        r[i] = 1;
        roots.push(r);
        for j in i + 1..4 {
            for s in [-1, 1] {
                r[j] = s;
                roots.push(r);
            }
            r[j] = 0;
        }
    }
    let mut hist = BTreeMap::new();
    for (w, c) in x {
        assert!(w.iter().all(|u| *u % 2 != 0));
        let perp = roots.iter().filter(|&&r| dot(r, w) == 0).count();
        *hist.entry(4 + 2 * perp).or_insert(0) += c;
    }
    assert_eq!(hist, BTreeMap::from([(10, 64), (16, 64)]));
    let extreme = [3, 1, 1, 1];
    let orbit = roots.iter().filter(|&&r| dot(r, extreme) > 0).count();
    assert_eq!(orbit, 13);
    println!("rank-four torus bounds by weight multiplicity {hist:?}; highest projective orbit={orbit} stabilizer={}",36-orbit);
    // Simple-root product triples a_ij*a_ji; a missing node stands for a central direction.
    let mut cases = 0;
    let mut best = 0;
    let mut counts = BTreeSet::new();
    for code in 0..4096 {
        let mut c = [[0i32; 3]; 3];
        let mut seq = code;
        for i in 0..3 {
            for j in 0..3 {
                if i == j {
                    c[i][j] = 2;
                } else {
                    c[i][j] = -(seq % 4);
                    seq /= 4;
                }
            }
        }
        if (0..3).any(|i| (0..i).any(|j| (c[i][j] == 0) != (c[j][i] == 0) || c[i][j] * c[j][i] > 3))
        {
            continue;
        }
        let det = (0..3)
            .map(|i| {
                c[0][i]
                    * (c[1][(i + 1) % 3] * c[2][(i + 2) % 3]
                        - c[1][(i + 2) % 3] * c[2][(i + 1) % 3])
            })
            .sum::<i32>();
        if det <= 0 {
            continue;
        }
        let mut q = vec![[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let mut j = 0;
        while j < q.len() {
            let r = q[j];
            for i in 0..3 {
                let k = (0..3).map(|a| c[i][a] * r[a]).sum::<i32>();
                let mut t = r;
                t[i] -= k;
                if !q.contains(&t) {
                    q.push(t);
                }
            }
            j += 1;
            assert!(q.len() <= 64);
        }
        cases += 1;
        counts.insert(q.len());
        best = best.max(3 + q.len());
    }
    assert_eq!(best, 21);
    println!("rank-three finite Cartan tables={cases} root sizes={counts:?} maximum={best}");
}
