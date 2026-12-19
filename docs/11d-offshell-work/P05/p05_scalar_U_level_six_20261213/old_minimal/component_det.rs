// Independent component calculation. Null coordinate pairs 01 and 23;
// field indices lower, momenta (1,t,0,0). Remove every time-index column.
type Z = i128;
type Mat = Vec<Vec<Z>>;
fn det(mut a: Mat) -> Z {
    let mut sign = 1;
    let mut den = 1;
    for i in 0..a.len() - 1 {
        let Some(j) = (i..a.len()).find(|&j| a[j][i] != 0) else {
            return 0;
        };
        if i != j {
            a.swap(i, j);
            sign *= -1
        }
        for l in i + 1..a.len() {
            for k in i + 1..a.len() {
                let z = a[i][i] * a[l][k] - a[i][k] * a[l][i];
                assert_eq!(z % den, 0);
                a[l][k] = z / den;
            }
        }
        den = a[i][i];
    }
    sign * a.last().unwrap().last().unwrap()
}
fn metric(a: usize, b: usize) -> Z {
    Z::from(a ^ b == 1)
}
fn grav(t: Z) -> Mat {
    let p = [1, t, 0, 0];
    let pairs: Vec<_> = (1..4).flat_map(|a| (a..4).map(move |b| (a, b))).collect();
    let mut rows = vec![];
    for &(i, j) in &pairs {
        let h = |a: usize, b: usize| Z::from((a, b) == (i, j) || (b, a) == (i, j));
        let v = |a| (0..4).map(|b| p[b ^ 1] * h(b, a)).sum::<Z>();
        let tr = (0..4).map(|a| h(a, a ^ 1)).sum::<Z>();
        let vv = (0..4).map(|a| p[a ^ 1] * v(a)).sum::<Z>();
        let e = |a: usize, b: usize| {
            2 * t * h(a, b) - p[a] * v(b) - p[b] * v(a)
                + p[a] * p[b] * tr
                + metric(a, b) * (vv - 2 * t * tr)
        };
        for b in 0..4 {
            assert_eq!((0..4).map(|a| p[a ^ 1] * e(a, b)).sum::<Z>(), 0)
        }
        rows.push(
            pairs
                .iter()
                .map(|&(a, b)| e(a ^ 1, b ^ 1) * if a == b { 1 } else { 2 })
                .collect(),
        );
    }
    rows
}
type V = [Z; 4];
fn gamma(i: usize, x: V) -> V {
    let bit = 1usize << (i / 2);
    let mut v = [0; 4];
    for j in 0..4 {
        if (j & bit != 0) == (i % 2 == 1) {
            v[j ^ bit] =
                x[j] * (-1i128).pow((j & (bit - 1)).count_ones()) * if i % 2 == 1 { 2 } else { 1 };
        }
    }
    v
}
fn cube(i: usize, j: usize, k: usize, x: V) -> V {
    let v = gamma(i, gamma(j, gamma(k, x)));
    std::array::from_fn(|a| {
        v[a] - metric(i, j) * gamma(k, x)[a] + metric(i, k) * gamma(j, x)[a]
            - metric(j, k) * gamma(i, x)[a]
    })
}
fn rs(t: Z) -> Mat {
    let mut rows = vec![];
    for k in 1..4 {
        for s in 0..4 {
            let x = std::array::from_fn(|a| Z::from(a == s));
            let col = |i| -> V {
                let v = cube(i, 0, k, x);
                let w = cube(i, 1, k, x);
                std::array::from_fn(|a| v[a] + t * w[a])
            };
            for a in 0..4 {
                assert_eq!(col(0)[a] + t * col(1)[a], 0)
            }
            rows.push((1..4).flat_map(col).collect());
        }
    }
    rows
}
fn main() {
    for (label, build) in [("Einstein", grav as fn(Z) -> Mat), ("Rarita-Schwinger", rs)] {
        let c = det(build(1));
        assert_ne!(c, 0);
        for t in -6..=6 {
            assert_eq!(det(build(t)), c * t * t);
        }
        let m = build(0);
        let n = m.len();
        let mut a = m.clone();
        let mut row: Vec<_> = (0..n).collect();
        let mut piv = vec![];
        for j in 0..n {
            let k = piv.len();
            if let Some(i) = (k..n).find(|&i| a[i][j] != 0) {
                row.swap(k, i);
                a.swap(k, i);
                piv.push(j);
                for l in k + 1..n {
                    let x = a[l][j];
                    if x != 0 {
                        for u in j..n {
                            a[l][u] = a[l][u] * a[k][j] - a[k][u] * x;
                        }
                    }
                }
            }
        }
        assert_eq!(piv.len(), n - 2);
        row.truncate(n - 2);
        let z = det(row
            .iter()
            .map(|&a| piv.iter().map(|&b| m[a][b]).collect())
            .collect());
        assert_ne!(z, 0);
        println!(
            "{label}: dimension {n}, det={c} t^2; null rank {}, minor {z} on {row:?} x {piv:?}",
            n - 2
        );
    }
}
