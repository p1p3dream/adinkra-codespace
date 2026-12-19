const P: i64 = 2147483647;
fn mul(x: i64, y: i64) -> i64 {
    (x * y).rem_euclid(P)
}
fn det(a: &[Vec<[i64; 2]>]) -> Vec<i64> {
    let n = a.len();
    let mut m = vec![vec![0; n + 1]; 1 << n];
    m[0][0] = 1;
    for k in 1usize..1 << n {
        let r = k.count_ones() as usize - 1;
        for j in 0..n {
            if k >> j & 1 == 1 {
                let s = if (k >> (j + 1)).count_ones() % 2 == 0 {
                    1
                } else {
                    -1
                };
                for t in 0..=r {
                    for b in 0..2 {
                        m[k][t + b] =
                            (m[k][t + b] + s * mul(a[r][j][b], m[k ^ (1 << j)][t])).rem_euclid(P);
                    }
                }
            }
        }
    }
    m.pop().unwrap()
}
fn ints(s: &str) -> Vec<i64> {
    s.split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|x| !x.is_empty())
        .map(|x| x.parse().unwrap())
        .collect()
}
fn main() {
    for (d, h, rows, cols, data) in [
        (25usize, 5, [255, 383], 255, include_str!("jhigh25.log")),
        (27, 2, [7, 11], 11, include_str!("jhigh27.log")),
    ] {
        let bank: Vec<_> = data.lines().filter(|l| l.starts_with("row ")).collect();
        let mut syl = vec![];
        for (q, r) in rows.into_iter().enumerate() {
            let a: Vec<Vec<[i64; 2]>> = bank
                .iter()
                .enumerate()
                .filter(|(i, _)| r >> i & 1 == 1)
                .map(|(_, s)| {
                    assert!(s.starts_with("row false "));
                    let x = ints(s);
                    x[1..]
                        .chunks_exact(2)
                        .enumerate()
                        .filter(|(i, _)| cols >> i & 1 == 1)
                        .map(|(_, p)| [p[0], p[1]])
                        .collect()
                })
                .collect();
            let n = a.len();
            assert!(a.iter().all(|v| v.len() == n));
            let p = det(&a);
            assert!(p[h + 1..].iter().all(|&x| x == 0));
            assert_ne!(p[h], 0);
            let key = format!("d {d} rows {r} cols {cols} normalized ");
            let v = ints(
                include_str!("jmax.log")
                    .lines()
                    .find_map(|s| s.strip_prefix(&key))
                    .unwrap()
                    .split(" gcd")
                    .next()
                    .unwrap(),
            );
            assert_eq!(v.iter().map(|&x| mul(x, p[h])).collect::<Vec<_>>(), p[..=h]);
            for b in 0..h {
                let mut y = vec![[0, 0]; 2 * h];
                for k in 0..=h {
                    y[b + k][0] = p[k]
                }
                syl.push(y)
            }
            let mut m = a.clone();
            m[0][0][0] *= -1;
            assert_ne!(det(&m), p);
            let mut omit = a;
            omit[n - 1].fill([0, 0]);
            assert!(det(&omit).iter().all(|&x| x == 0));
            println!(
                "theta {d} polynomial {q} {:?}; sign and omission rejected",
                &p[..=h]
            );
        }
        let res = det(&syl)[0];
        assert_ne!(res, 0);
        println!("theta {d} Sylvester {res}");
    }
}
