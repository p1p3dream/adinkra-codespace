use std::collections::BTreeMap as Map;
fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a.abs()
}
fn main() {
    for k in [4, 3, 2] {
        let sets: Vec<_> = (0u32..512).filter(|x| x.count_ones() == k).collect();
        let n = sets.len();
        let eig = |h: u32| ((k - h) * (9 - k - h)) as i128 - h as i128;
        let mut p = vec![];
        let mut den = vec![];
        let mut dims = vec![];
        for h in 0..=k {
            let mut z = vec![0i128; n];
            z[0] = 1;
            let mut d = 1;
            for j in 0..=k {
                if j == h {
                    continue;
                }
                z = (0..n)
                    .map(|i| {
                        (0..n)
                            .filter(|&r| (sets[r] ^ sets[i]).count_ones() == 2)
                            .map(|r| z[r])
                            .sum::<i128>()
                            - eig(j) * z[i]
                    })
                    .collect();
                d *= eig(h) - eig(j);
            }
            let g = z.iter().copied().fold(d, gcd) * d.signum();
            d /= g;
            for v in &mut z {
                *v /= g
            }
            assert_eq!(z.iter().map(|v| v * v).sum::<i128>(), d * z[0]);
            assert_eq!(z[0] * n as i128 % d, 0);
            let dim = z[0] * n as i128 / d;
            dims.push(dim);
            let mut q = Map::new();
            for (i, &m) in sets.iter().enumerate() {
                let r = (m ^ sets[0]).count_ones() / 2;
                if let Some(old) = q.insert(r, z[i]) {
                    assert_eq!(old, z[i])
                }
            }
            let col: Vec<_> = q.into_values().collect();
            println!("G{k} V{h} dim {} row {col:?}/{d}", dim * 16);
            p.push(col);
            den.push(d)
        }
        let scale = den.iter().copied().fold(1, |a, b| a / gcd(a, b) * b);
        let mut theta = vec![];
        for (i, q) in p.iter().enumerate() {
            let row: Vec<_> = p
                .iter()
                .enumerate()
                .map(|(j, v)| {
                    let dot = sets
                        .iter()
                        .map(|&m| {
                            let h = ((sets[0] ^ m).count_ones() / 2) as usize;
                            (-1i128).pow(h as u32) * q[h] * v[h]
                        })
                        .sum::<i128>();
                    let a = scale * dot;
                    let b = den[i] * v[0];
                    assert_eq!(a % b, 0);
                    let _ = j;
                    a / b
                })
                .collect();
            assert_eq!(
                row.iter().zip(&dims).map(|(a, b)| a * b).sum::<i128>(),
                scale * dims[i]
            );
            println!("transpose {i} {row:?}/{scale}");
            theta.push(row)
        }
        if k == 4 {
            for i in 2..=4 {
                assert_ne!(p[i][2], 0);
                for j in i + 1..=4 {
                    let d = p[i][2] * p[j][4] - p[i][4] * p[j][2];
                    println!("V{i} V{j} determinant {d}");
                    assert_ne!(d, 0);
                }
            }
            let mut best = 0;
            for i in 0..=4 {
                best = best.max(10 * theta[3][i] + 7 * theta[4][i]);
            }
            let margin = 16 * scale * (10 * dims[3] + 7 * dims[4]) - 5 * best * n as i128;
            println!("high max {best}/{scale} gap {margin}/{}", scale * n as i128);
            assert!(margin > 0)
        }
    }
}
