use std::collections::{BTreeMap as M, BTreeSet as S};
fn nums(s: &str) -> Vec<i128> {
    s.split(|c: char| !c.is_ascii_digit())
        .filter(|x| !x.is_empty())
        .map(|x| x.parse().unwrap())
        .collect()
}
fn cas(w: i128) -> i128 {
    let mut r = 0;
    for j in 0..4 {
        let d = w / 10i128.pow(j) % 10;
        r += d * (d + 2 + 4 * j as i128)
    }
    assert_eq!(r % 4, 0);
    r / 4
}
type Mat = Vec<Vec<i128>>;
const P: i128 = 1009;
fn inv(x: i128) -> i128 {
    (1..P).find(|&a| (x * a).rem_euclid(P) == 1).unwrap()
}
fn op(b: &Mat, cols: &[usize], aff: bool) -> Mat {
    (0..b.len())
        .map(|i| {
            let mut r = vec![];
            for &j in cols {
                r.push(
                    ((0..b.len()).map(|k| b[i][k] * b[k][j]).sum::<i128>()
                        - 2 * b[i][j]
                        - 15 * i128::from(i == j))
                    .rem_euclid(P),
                )
            }
            if aff {
                r.push(48)
            }
            r
        })
        .collect()
}
fn reduce(mut m: Mat) -> Mat {
    let mut k = 0;
    for col in 0..m[0].len() {
        if let Some(j) = (k..m.len()).find(|&j| m[j][col] != 0) {
            m.swap(j, k);
            let z = inv(m[k][col]);
            for x in &mut m[k] {
                *x = (*x * z).rem_euclid(P)
            }
            for i in 0..m.len() {
                if i == k {
                    continue;
                }
                let d = m[i][col];
                for l in col..m[k].len() {
                    m[i][l] = (m[i][l] - d * m[k][l]).rem_euclid(P)
                }
            }
            k += 1;
        }
    }
    m.truncate(k);
    m
}
fn main() {
    let a = nums(include_str!("ten_ladder.log").lines().nth(1).unwrap());
    let b = nums(
        include_str!("ten_grid.log")
            .lines()
            .find(|s| s.starts_with("graph 3311 "))
            .unwrap(),
    );
    let dz = [9, 36, 84, 126, 44, 231, 594, 924];
    let dw = [36, 84, 126, 231, 594, 924, 495, 1650, 2772];
    let build = |t: &[i128], d: &[i128]| -> Mat {
        let n = d.len();
        let x = &t[t.len() - n * n..];
        (0..n)
            .map(|i| {
                assert_eq!(
                    x[i * n..(i + 1) * n].iter().sum::<i128>(),
                    9 * 3628800 * d[i]
                );
                (0..n)
                    .map(|j| x[i * n + j] * inv(3628800 * d[i]) % P)
                    .collect()
            })
            .collect()
    };
    let z = build(&a, &dz);
    let w = build(&b, &dw);
    println!("Z {:?}", reduce(op(&z, &[1, 3, 5, 6, 4, 0], true)));
    println!("W {:?}", reduce(op(&w, &[0, 2, 3, 4, 6], true)));
    let m = [1, 2, 3, 5, 6, 7];
    let mut h = vec![vec![0; 6]; 6];
    for i in 0..6 {
        for j in i..6 {
            let y = z[m[i]][m[j]] * w[i][j] % P;
            let x = (0..P).find(|&x| x * x % P == y).unwrap();
            h[i][j] = x;
            h[j][i] = x * dw[i] * inv(dw[j]) % P;
        }
    }
    for mask in 0..16 {
        let mut u = h.clone();
        for (k, (i, j)) in [(2, 2), (5, 5), (1, 4), (2, 5)].into_iter().enumerate() {
            if (mask >> k) & 1 == 1 {
                u[i][j] = -u[i][j];
                if i != j {
                    u[j][i] = -u[j][i];
                }
            }
        }
        let t = reduce(op(&u, &[0, 2, 3, 4], false));
        if t.len() < 4 {
            let z0 = reduce(op(&z, &[1, 3, 5, 6, 4, 0], true));
            let w0 = reduce(op(&w, &[0, 2, 3, 4, 6], true));
            assert_eq!(t.len(), 3);
            let m: Mat = (0..4)
                .map(|i| {
                    let a = if i == 3 { 1 } else { t[i][3] };
                    let r = &z0[i];
                    let s = w0[i][5];
                    vec![s * r[4] % P, s * r[5] % P, a * a % P, s * r[6] % P]
                })
                .collect();
            println!("{m:?} {:?}", reduce(m.clone()));
            println!("cross {mask} {t:?}")
        }
    }
}
