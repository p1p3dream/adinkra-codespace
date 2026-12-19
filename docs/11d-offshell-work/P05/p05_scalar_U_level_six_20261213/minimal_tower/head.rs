// Symmetric real Cl(9) by orthogonal multiplication on 8 coordinates.
// Column j stores the signed 1-based output index.
type G = [i32; 16];
fn eye() -> G {
    std::array::from_fn(|j| (j + 1) as i32)
}
fn mul(a: G, b: G) -> G {
    b.map(|x| x.signum() * a[x.unsigned_abs() as usize - 1])
}
fn gamma() -> Vec<G> {
    let mut gs = vec![];
    for i in 0..8 {
        let mut a = [0i32; 8];
        if i == 0 {
            a = std::array::from_fn(|j| j as i32 + 1)
        } else {
            a[0] = i as i32 + 1;
            a[i] = -1;
            for u in 0..7 {
                let word = [1 + u, 1 + (u + 1) % 7, 1 + (u + 3) % 7];
                for j in 0..3 {
                    if word[j] == i {
                        let (k, l) = (word[(j + 1) % 3], word[(j + 2) % 3]);
                        a[k] = l as i32 + 1;
                        a[l] = -1 - k as i32;
                    }
                }
            }
        }
        let mut g = [0; 16];
        for j in 0..8 {
            g[j] = a[j].signum() * (8 + a[j].abs());
            g[g[j].unsigned_abs() as usize - 1] = g[j].signum() * (j as i32 + 1);
        }
        gs.push(g)
    }
    gs.push(std::array::from_fn(|j| {
        (j as i32 + 1) * if j < 8 { 1 } else { -1 }
    }));
    for (i, &a) in gs.iter().enumerate() {
        assert_eq!(mul(a, a), eye());
        for &b in &gs[..i] {
            assert_eq!(mul(a, b), mul(b, a).map(|x| -x))
        }
    }
    gs
}
fn rank(mut a: Vec<Vec<i64>>) -> usize {
    let p = 65521;
    let mut i = 0;
    for j in 0..a[0].len() {
        let Some(k) = (i..a.len()).find(|&k| a[k][j] != 0) else {
            continue;
        };
        a.swap(i, k);
        for k in i + 1..a.len() {
            let c = a[k][j];
            if c != 0 {
                for l in j..a[0].len() {
                    a[k][l] = (a[k][l] * a[i][j] - a[i][l] * c) % p
                }
            }
        }
        i += 1;
    }
    i
}
fn main() {
    let gs = gamma();
    for family in [
        vec![0, 1, 3],
        vec![2],
        vec![0, 1, 2, 3],
        vec![0, 1, 2, 3, 4],
    ] {
        let cols: Vec<G> = (0u32..512)
            .filter(|b| family.contains(&b.count_ones()))
            .map(|b| {
                let mut m = eye();
                for j in 0..9 {
                    if b >> j & 1 == 1 {
                        m = mul(m, gs[j])
                    }
                }
                m
            })
            .collect();
        for n in [9, 16] {
            let v: Vec<_> = cols
                .iter()
                .map(|m| {
                    (0..n)
                        .flat_map(|i| {
                            (0..16).map(move |j| {
                                let k = m[j].unsigned_abs() as usize - 1;
                                let z = if n == 16 {
                                    i64::from(i == k)
                                } else if k < 9 {
                                    i64::from(i == k)
                                } else {
                                    ((7 * i * i + 11 * k * k + 13 * i * k + 5 * i + 3 * k + 1) % 19)
                                        as i64
                                        - 9
                                };
                                z * i64::from(m[j].signum())
                            })
                        })
                        .collect::<Vec<_>>()
                })
                .collect();
            let r = rank(v);
            println!(
                "grades {family:?}, test vectors {n}, rank {r}/{}",
                cols.len()
            );
            if family.len() <= 3 || n == 16 {
                assert_eq!(r, cols.len())
            }
        }
    }
}
