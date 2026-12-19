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
fn prod(a: &Mat, b: &Mat) -> Mat {
    a.iter()
        .map(|v| {
            (0..v.len())
                .map(|j| v.iter().enumerate().map(|(i, x)| x * b[i][j]).sum::<i128>() % P)
                .collect()
        })
        .collect()
}
fn main() {
    for l in include_str!("ten_grid.log")
        .lines()
        .filter(|s| s.starts_with("graph 3331 "))
    {
        let x = nums(l);
        let top = x[0];
        let j = x.iter().position(|&i| i == 3628800).unwrap();
        let g = &x[1..j];
        let a: Mat = x[(j + 1)..]
            .chunks_exact(g.len())
            .map(|v| v.to_vec())
            .collect();
        let n = g.len();
        assert_eq!(a.len(), n);
        let mut op = a.clone();
        let mut dim = 0;
        for i in 0..n {
            let size = a[i].iter().sum::<i128>() / 9;
            assert_eq!(size % (x[j]), 0);
            dim += size / x[j];
            let z = (1..P).find(|&z| z * size % P == 1).unwrap();
            let mut ch = 0;
            for r in 0..n {
                let dist = (0..4)
                    .map(|p| (g[i] / 10i128.pow(p) % 10 - g[r] / 10i128.pow(p) % 10).abs())
                    .sum::<i128>();
                assert_eq!(a[i][r], a[r][i]);
                assert_eq!(a[i][r] > 0, dist == 2 || r == i && g[i] % 10 != 0);
                op[i][r] = z * a[i][r] % P;
                ch += a[i][r] * cas(g[r]);
            }
            assert_eq!(ch, size * (5 * cas(g[i]) + 4 * (9 + cas(top))));
        }
        assert_eq!(
            dim,
            16 * match top {
                2200 => 36,
                2220 => 84,
                2222 => 126,
                3311 => 432,
                3331 => 768,
                _ => panic!(),
            }
        );
        let b2 = prod(&op, &op);
        let b3 = prod(&b2, &op);
        for i in 0..n {
            for j in 0..n {
                op[i][j] = (b3[i][j] - 11 * b2[i][j] + 3 * op[i][j] + 135 * i128::from(i == j))
                    .rem_euclid(P)
            }
        }
        assert!(op.iter().all(|r| r.iter().sum::<i128>() % P == 0));

        let sizes = a
            .iter()
            .map(|v| v.iter().sum::<i128>() / 9 / x[j])
            .collect::<Vec<_>>();
        for m in 0..64 {
            let idx = (0..n)
                .filter(|&i| i < 2 || m >> (i - 2) & 1 == 1)
                .collect::<Vec<_>>();
            let mut b = op
                .iter()
                .map(|r| idx.iter().map(|&i| r[i]).collect::<Vec<_>>())
                .collect::<Mat>();
            let mut k = 0;
            let mut ranks = vec![];
            for it in 0..=1 {
                k = 0;
                if it == 1 {
                    b.push(idx.iter().map(|&j| sizes[j] % P).collect());
                }
                for col in 0..idx.len() {
                    let Some(y) = (k..b.len()).find(|&i| b[i][col] != 0) else {
                        continue;
                    };
                    b.swap(y, k);
                    let inv = (1..P).find(|&z| z * b[k][col] % P == 1).unwrap();
                    for x in &mut b[k] {
                        *x = *x * inv % P
                    }
                    for y in 0..b.len() {
                        if y == k {
                            continue;
                        }
                        let h = b[y][col];
                        for i in 0..idx.len() {
                            b[y][i] = (b[y][i] - h * b[k][i]).rem_euclid(P);
                        }
                    }
                    k += 1;
                }
                ranks.push(k);
            }
            println!(
                "{m:06b} {:?} rank {ranks:?} n {}",
                idx.iter()
                    .filter(|&&i| i >= 2)
                    .map(|&i| g[i])
                    .collect::<Vec<_>>(),
                idx.len()
            );
        }
    }
}
