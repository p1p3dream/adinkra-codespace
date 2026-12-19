#![allow(dead_code)]
include!("../minimal_tower/edge641/nucleus.inc");
fn det(a: [[i64; 3]; 3]) -> i64 {
    (0..3)
        .map(|j| {
            a[0][j]
                * (a[1][(j + 1) % 3] * a[2][(j + 2) % 3] - a[2][(j + 1) % 3] * a[1][(j + 2) % 3])
        })
        .sum()
}
fn main() {
    let g = gamma();
    let mut forms = [vec![], vec![], vec![]];
    for m in 0u32..512 {
        if let Some(r) = [0, 2, 3].iter().position(|&i| i == m.count_ones()) {
            forms[r].push(
                (0..9)
                    .filter(|i| m >> i & 1 != 0)
                    .fold(eye(), |u, i| mul(u, g[i])),
            );
        }
    }
    assert_eq!(forms.each_ref().map(Vec::len), [1, 36, 84]);
    let mut gram = None;
    for a in 0..16 {
        let mut cols = vec![];
        for group in &forms {
            let mut v = vec![0i64; 4096];
            for &b in group {
                for j in 0..16 {
                    let ix = 256 * (b[a].unsigned_abs() as usize - 1)
                        + 16 * (b[j].unsigned_abs() as usize - 1)
                        + j;
                    v[ix] += i64::from(b[a].signum() * b[j].signum())
                }
            }
            cols.push(v);
        }
        let m = std::array::from_fn(|r| {
            std::array::from_fn(|s| {
                (0..4096)
                    .map(|i| cols[r][i] * cols[s][(i / 16 % 16) * 256 + (i / 256) * 16 + i % 16])
                    .sum()
            })
        });
        if let Some(t) = gram {
            assert_eq!(m, t)
        } else {
            gram = Some(m)
        }
    }
    let m = gram.unwrap();
    assert_ne!(det(m), 0);
    let log = include_str!("../minimal_tower/edge641/flip.log");
    let v: Vec<i64> = log
        .lines()
        .next()
        .unwrap()
        .split("flip Gram ")
        .nth(1)
        .unwrap()
        .split(|c: char| c != '-' && !c.is_ascii_digit())
        .filter(|s| !s.is_empty())
        .map(|x| x.parse().unwrap())
        .collect();
    let idx = [0, 2, 3];
    for r in 0..3 {
        for s in 0..3 {
            assert_eq!(v[idx[r] * 5 + idx[s]], 32 * m[r][s]);
        }
    }
    println!(
        "16 spinor inputs, selected swap {:?} det {} agrees with archived Gram /32",
        m,
        det(m)
    );
    for &b in &g {
        let mut total = [0; 16];
        for &a in &forms[2] {
            let mut t = mul(b, a);
            let mut inv = [0; 16];
            for j in 0..16 {
                inv[a[j].unsigned_abs() as usize - 1] = a[j].signum() * (1 + j as i32)
            }
            t = mul(inv, t);
            for j in 0..16 {
                assert_eq!(t[j].abs(), b[j].abs());
                total[j] += t[j].signum() * b[j].signum();
            }
        }
        assert_eq!(total, [-28; 16]);
    }
    println!("9 axes: G3 spinor compression -28/84");
}
