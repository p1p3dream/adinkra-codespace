// Independent test of all adjacent arrows using signed functions on the actual
// three-negative orbit. The central sign reversal is included via parity.
fn value(s: u16, i: usize) -> i64 {
    1 - 2 * ((s >> i) & 1) as i64
}
fn d(s: u16, j: usize) -> i64 {
    (0..j)
        .map(|k| value(s, 2 * k) - value(s, 2 * k + 1))
        .product()
}
fn main() {
    let x: Vec<u16> = (0..=u16::MAX).filter(|s| s.count_ones() == 3).collect();
    let mut norm = [0i64; 4];
    let mut gram = [[0i64; 4]; 4];
    for s in x {
        let z: i64 = (0..16).map(|i| value(s, i)).sum();
        assert_eq!(z, 10);
        for j in 0..4 {
            norm[j] += d(s, j).pow(2);
            assert_eq!(d(!s, j), (-1i64).pow(j as u32) * d(s, j));
            for k in 0..4 {
                gram[j][k] +=
                    d(s, j) * d(s, k) * (value(s, 2 * j.min(k)) - value(s, 2 * j.min(k) + 1));
            }
        }
    }
    for j in 0usize..4 {
        for k in 0usize..4 {
            let expect = if j.abs_diff(k) == 1 {
                norm[j.max(k)]
            } else {
                0
            };
            assert_eq!(gram[j][k], expect);
        }
    }
    println!("harmonic norms {norm:?}; paired-coordinate arrows {gram:?}");
    let mut tally = [0; 2];
    for mask in 0..256u16 {
        let mut poles = [0i64; 4];
        let mut hit = [true; 4];
        for j in 0..4 {
            let mut count = 0;
            let mut unit = 1i64;
            for (i, s) in [0, 1, 2, 4, 5, 6, 7, 8].into_iter().enumerate() {
                if mask & (1 << i) == 0 || j > s {
                    continue;
                }
                let root = 16 - 2 * s as i64;
                unit *= 10 - root;
                count += 1;
                if root != 0 {
                    unit *= 10 + root;
                    count += 1;
                }
            }
            assert_ne!(unit, 0);
            poles[j] = count + j as i64;
        }
        for j in 0..4 {
            for k in 0..4 {
                if gram[j][k] != 0 {
                    let order = 1 + poles[j] - poles[k];
                    assert!(order == 0 || order == 2);
                    if order == 0 {
                        hit[j] = false;
                    }
                }
            }
        }
        let w = hit[2] as usize;
        tally[w] += 1;
        if w == 1 {
            assert!(poles.iter().max().unwrap() - poles.iter().min().unwrap() <= 2);
        }
    }
    assert_eq!(tally, [192, 64]);
    println!("opposite parity and signed-root audit: {tally:?}");
}
