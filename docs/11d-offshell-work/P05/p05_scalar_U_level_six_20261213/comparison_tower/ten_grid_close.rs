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
    let orig: S<_> = include_str!("ten_six_verify.log")
        .lines()
        .filter(|s| s.starts_with("pending ["))
        .map(nums)
        .collect();
    let mut seen = S::new();
    let mut tab = M::new();
    let mut cnt = [0; 3];
    let mut wiped = 0;
    for l in include_str!("ten_grid.log").lines() {
        let x = nums(l);
        if l.starts_with("graph") {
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
            tab.insert(top, (g.to_vec(), op));
            continue;
        }
        let ids = x[..6].to_vec();
        assert!(seen.insert(ids.clone()));
        if l.starts_with("pending") {
            cnt[0] += 1;
            continue;
        }
        if l.starts_with("pair") {
            cnt[1] += 1;
            continue;
        }
        assert!(l.starts_with("profile"));
        cnt[2] += 1;
        let (g, op) = &tab[&x[6]];
        let left: Vec<_> = x[7..x.len() - 1]
            .iter()
            .map(|w| g.iter().position(|i| i == w).unwrap())
            .collect();
        assert_eq!(left.len(), *x.last().unwrap() as usize);
        let m = match left.as_slice() {
            [] => 1,
            &[j] => op.iter().map(|r| r[j]).find(|&x| x != 0).unwrap(),
            &[j, k] => op
                .iter()
                .flat_map(|u| {
                    op.iter()
                        .map(move |v| (u[j] * v[k] - u[k] * v[j]).rem_euclid(P))
                })
                .find(|&x| x != 0)
                .unwrap(),
            _ => panic!(),
        };
        if !left.is_empty() {
            wiped += 1
        }
        println!("profile {ids:?} residual {left:?} nonzero minor {m} mod {P}");
    }
    assert_eq!(orig, seen);
    assert_eq!(cnt, [45, 7, 10]);
    println!(
        "{} graph controls, {} lists, {} nonempty minors; pending pair profile {cnt:?}",
        tab.len(),
        seen.len(),
        wiped
    );
}
