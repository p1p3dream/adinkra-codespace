// Exterior coordinates for Re(Omega3) wedge (J4+2J5), zero-based.
fn main() {
    let mut w = [0i32; 1024];
    for m in 0u32..8 {
        if m.count_ones() % 2 == 1 {
            continue;
        }
        let a = (0..3).fold(0usize, |s, i| s | (1 << (2 * i + ((m >> i) & 1))));
        for j in 0..2 {
            w[a | (3 << (6 + 2 * j))] = (1 + j as i32) * if m == 0 { 1 } else { -1 };
        }
    }
    let mut c = [[0i32; 1024]; 10];
    let mut n = 0;
    let mut sum = 0;
    for (m, &x) in w.iter().enumerate() {
        if x == 0 {
            continue;
        }
        n += 1;
        sum += x.abs();
        for (b, &y) in w.iter().enumerate() {
            if y != 0 {
                assert_eq!((m & b).count_ones() % 2, 1);
            }
        }
        for i in 0..10 {
            if m >> i & 1 != 0 {
                c[i][m ^ (1 << i)] = if (m & ((1 << i) - 1)).count_ones() % 2 == 0 {
                    x
                } else {
                    -x
                };
            }
        }
    }
    let diag = [10, 10, 10, 10, 10, 10, 4, 4, 16, 16];
    for i in 0..10 {
        for j in 0..10 {
            assert_eq!(
                c[i].iter().zip(c[j]).map(|(a, b)| a * b).sum::<i32>(),
                if i == j { diag[i] } else { 0 }
            );
        }
    }
    println!("{n} terms, absolute coefficient sum {sum}, contractions {diag:?}");
    for j in 2..=5 {
        let bound = j * (11 - j) - j * (j + 1) / 2 + (5 - j) * (6 - j) + 1;
        assert_eq!(bound, 31 - j * (j + 1) / 2);
        println!("radical {j} affine dimension {bound}");
    }
    for j in 0i32..4 {
        let h = j * (j - 1) / 2 + (4 - j).pow(2) - 1 + (j + 2) * (j + 1) / 2;
        assert!(h < 17);
        println!("intersection {j} dimension cap {h}");
    }
    for k in 1..=5 {
        let mut count = 0;
        for s in 1u32..32 {
            if s.count_ones() != k {
                continue;
            }
            let mut g = [[0i32; 5]; 5];
            for f in 0u32..32 {
                if f.count_ones() % 2 != 0 {
                    continue;
                }
                let a: [i32; 5] = std::array::from_fn(|j| {
                    ((s >> j & 1) as i32) * (1 - 2 * ((f >> j & 1) as i32))
                });
                for i in 0..5 {
                    for j in 0..5 {
                        g[i][j] += a[i] * a[j];
                    }
                }
            }
            for i in 0..5 {
                for j in 0..5 {
                    assert_eq!(
                        g[i][j],
                        if i == j {
                            16 * ((s >> i & 1) as i32)
                        } else {
                            0
                        }
                    );
                }
            }
            count += 1;
        }
        println!("even signs: {count} supports of size {k}");
    }
}
