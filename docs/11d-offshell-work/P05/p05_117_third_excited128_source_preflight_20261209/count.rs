use std::collections::BTreeMap;
type V = [i32; 5];
fn dim(v: V, b: bool) -> i128 {
    let r = if b { [9, 7, 5, 3, 1] } else { [8, 6, 4, 2, 0] };
    let mut a = 1i128;
    let mut d = 1i128;
    for i in 0..5 {
        if b {
            a *= i128::from(v[i] + r[i]);
            d *= i128::from(r[i]);
        }
        for j in i + 1..5 {
            let x = v[i] + r[i];
            let y = v[j] + r[j];
            a *= i128::from(x * x - y * y);
            d *= i128::from(r[i] * r[i] - r[j] * r[j]);
        }
    }
    assert_eq!(a % d, 0);
    a / d
}
fn permutations(x: &mut [usize; 5], i: usize, z: &mut Vec<([usize; 5], i64)>) {
    if i == 5 {
        let n = (0..5)
            .flat_map(|i| (i + 1..5).map(move |j| (i, j)))
            .filter(|&(i, j)| x[i] > x[j])
            .count();
        z.push((*x, if n % 2 == 0 { 1 } else { -1 }));
        return;
    }
    for j in i..5 {
        x.swap(i, j);
        permutations(x, i + 1, z);
        x.swap(i, j);
    }
}
fn fock(par: u32) -> Vec<BTreeMap<V, i64>> {
    let w = (0u32..32)
        .filter(|i| i.count_ones() % 2 == par)
        .map(|i| std::array::from_fn(|j| if i >> j & 1 == 0 { 1 } else { -1 }))
        .collect::<Vec<V>>();
    let mut f = vec![BTreeMap::new(); 17];
    f[0].insert([0; 5], 1);
    for i in 0..16 {
        for j in (0..=i).rev() {
            let c = f[j]
                .iter()
                .map(|(x, &n)| (std::array::from_fn(|k| x[k] + w[i][k]), n))
                .collect::<Vec<_>>();
            for (x, n) in c {
                *f[j + 1].entry(x).or_default() += n;
            }
        }
    }
    assert_eq!(
        f.iter().map(|x| x.values().sum::<i64>()).sum::<i64>(),
        65536
    );
    f
}
fn mult(nu: V, lambda: V, f: &[BTreeMap<V, i64>], p: &[([usize; 5], i64)]) -> Vec<i64> {
    let rho = [8, 6, 4, 2, 0];
    let mut a = vec![0; 17];
    for (perm, s) in p {
        for flips in 0u32..32 {
            if flips.count_ones() % 2 != 0 {
                continue;
            }
            let delta = std::array::from_fn(|i| {
                let n = perm[i];
                (if flips >> i & 1 == 0 { 1 } else { -1 }) * (nu[n] + rho[n]) - lambda[i] - rho[i]
            });
            for (j, t) in f.iter().enumerate() {
                a[j] += s * t.get(&delta).copied().unwrap_or(0);
            }
        }
    }
    assert!(a.iter().all(|&x| x >= 0));
    a
}
fn main() {
    let mut perm = vec![];
    permutations(&mut [0, 1, 2, 3, 4], 0, &mut perm);
    assert_eq!(perm.len(), 120);
    let lambda = [9, 3, 1, 1, 1];
    let dim_top = dim(lambda, true);
    assert_eq!(dim_top, 157696);
    let mut branches = Vec::new();
    for a in (lambda[1]..=lambda[0]).step_by(2) {
        for b in (lambda[2]..=lambda[1]).step_by(2) {
            for c in (lambda[3]..=lambda[2]).step_by(2) {
                for d in (lambda[4]..=lambda[3]).step_by(2) {
                    for e in (-lambda[4]..=lambda[4]).step_by(2) {
                        branches.push([a, b, c, d, e]);
                    }
                }
            }
        }
    }
    assert_eq!(branches.len(), 16);
    assert_eq!(
        branches.iter().map(|&x| dim(x, false)).sum::<i128>(),
        dim_top
    );
    println!("B5 doubled {lambda:?} dim {dim_top}");
    for &v in &branches {
        println!("branch doubled {v:?} dim {}", dim(v, false));
    }
    let mut all = [[[0i64; 17]; 2]; 2];
    let mut by = BTreeMap::new();
    for cp in [0, 1] {
        let f = fock(cp as u32);
        for gp in [0, 1] {
            let geom = [3, 3, 1, 1, if gp == 0 { 1 } else { -1 }];
            assert_eq!(dim(geom, false), 560);
            for &w in &branches {
                let m = mult(w, geom, &f, &perm);
                assert!(m.iter().enumerate().all(|(j, &v)| j % 2 == 0 || v == 0));
                for (i, &v) in m.iter().enumerate() {
                    all[cp][gp][i] += v;
                }
                println!(
                    "Fock{cp}/geom{gp} {} {w:?} total {} grades {:?}",
                    dim(w, false),
                    m.iter().sum::<i64>(),
                    m
                );
                by.insert((cp, gp, w), m);
            }
        }
    }
    for cp in 0..2 {
        for gp in 0..2 {
            for &w in &branches {
                let mut d = w;
                d[4] = -d[4];
                for j in 0..17 {
                    assert_eq!(by[&(cp, gp, w)][j], by[&(cp, 1 - gp, d)][16 - j]);
                }
            }
            println!("Fock{cp}/geom{gp} totals {:?}", all[cp][gp]);
        }
    }
    for cp in 0..2 {
        let union: [i64; 17] = std::array::from_fn(|j| all[cp][0][j] + all[cp][1][j]);
        let middle = union[8];
        assert_eq!(all[cp][0][8], all[cp][1][8]);
        assert_eq!(middle % 2, 0);
        let desc = union[..8].iter().sum::<i64>() + middle / 2;
        assert_eq!(union.iter().sum::<i64>(), 2 * desc);
        println!(
            "Fock{cp} both {:?} total {}, paired {}, self-paired middle {}",
            union,
            2 * desc,
            desc,
            middle / 2
        );
    }
}
