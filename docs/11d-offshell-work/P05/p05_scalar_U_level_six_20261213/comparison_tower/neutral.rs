// Independent five-bit model: C0..4, A0..4, P; words applied from right to left.
type S = [i64; 32];
fn unit(i: usize) -> S {
    let mut e = [0; 32];
    e[i] = 1;
    e
}
fn sum(a: S, b: S, s: i64) -> S {
    std::array::from_fn(|i| a[i] + s * b[i])
}
fn gamma(j: usize, v: S) -> S {
    let mut r = [0; 32];
    for i in 0..32usize {
        if j == 10 {
            r[i] = if i.count_ones() % 2 == 0 { v[i] } else { -v[i] };
            continue;
        }
        let mask = 1 << (j % 5);
        if (i & mask == 0) == (j < 5) {
            r[i ^ mask] = if (i & (mask - 1)).count_ones() % 2 == 0 {
                v[i]
            } else {
                -v[i]
            };
        }
    }
    r
}
fn pair(a: S, b: S) -> i64 {
    // Invariant spin pairing: append increasing creation operators to vacuum,
    // then transpose each through the form using gamma skewness.
    let mut r = 0;
    for (m, n) in a.into_iter().enumerate() {
        if n == 0 {
            continue;
        }
        let mut v = b;
        let mut sign = 1;
        for j in 0..5 {
            if m >> j & 1 == 1 {
                v = gamma(j, v);
                sign *= -1;
            }
        }
        r += n * v[31] * sign;
    }
    r
}
fn gen(k: usize, v: S) -> S {
    if k == 8 {
        let mut r = [0; 32];
        for (i, j) in [(0, 10), (6, 7), (5, 10), (1, 2)] {
            r = sum(r, gamma(i, gamma(j, v)), 1);
        }
        return r;
    }
    let (i, j) = [
        (0, 1),
        (1, 0),
        (1, 2),
        (2, 1),
        (0, 2),
        (2, 0),
        (3, 4),
        (4, 3),
    ][k];
    gamma(i, gamma(5 + j, v))
}
fn rank(mut columns: Vec<Vec<i64>>) -> usize {
    let mut r = 0;
    for j in 0..columns[0].len() {
        let Some(i) = (r..columns.len()).find(|&i| columns[i][j] != 0) else {
            continue;
        };
        columns.swap(i, r);
        for a in r + 1..columns.len() {
            if columns[a][j] == 0 {
                continue;
            }
            let p = columns[r][j];
            let q = columns[a][j];
            for b in j..columns[a].len() {
                columns[a][b] = columns[a][b] * p - columns[r][b] * q;
            }
        }
        r += 1;
        if r == columns.len() {
            break;
        }
    }
    r
}
fn main() {
    let z = sum(unit(0), unit(7), 1);
    for i in 0..11 {
        for j in 0..32 {
            for k in 0..32 {
                assert_eq!(
                    pair(gamma(i, unit(j)), unit(k)),
                    -pair(unit(j), gamma(i, unit(k)))
                );
            }
        }
        assert_eq!(pair(z, gamma(i, z)), 0);
    }
    for i in 0..9 {
        assert_eq!(gen(i, z), [0; 32]);
    }
    for i in 0..32 {
        for j in 0..32 {
            assert_eq!(gen(8, unit(i))[j], -gen(8, unit(j))[i]);
        }
    }
    let mut h = [0; 3];
    let mut dims = [0; 3];
    for i in 0..32usize {
        let g = 2 - (i & 24).count_ones() as usize;
        dims[g] += 1;
        if (0..11).any(|j| pair(unit(i), gamma(j, z)) != 0) {
            h[g] += 1;
        }
    }
    let u = [0, 1, 2, 5, 6, 7, 10];
    let pol = |ls: &[usize]| rank(ls.iter().map(|&i| gamma(i, z).to_vec()).collect());
    assert_eq!((pol(&u), pol(&[3, 4]), pol(&[8, 9])), (7, 2, 0));
    assert_eq!(pol(&(0..11).collect::<Vec<_>>()), 9);
    let fixed = |n: usize| {
        let s: Vec<_> = (0..8)
            .map(|m| (0..n).flat_map(|j| gen(j, unit(24 + m))).collect())
            .collect();
        let v: Vec<_> = u
            .iter()
            .map(|&i| (0..n).flat_map(|j| gen(j, gamma(i, z))).collect())
            .collect();
        (8 - rank(s), 7 - rank(v))
    };
    assert_eq!(fixed(9), (1, 0));
    assert_eq!(fixed(8), (2, 1));
    assert_eq!(dims, [8, 16, 8]);
    println!("spin dimensions {dims:?}, polar ranks 7+2+0, support {h:?}; fixed (spin minus,vector zero) {:?}, omitting mixed generator {:?}",fixed(9),fixed(8));
    // Characters of the two upper coefficients after cancelling 2+doublet.
    let mut relaxed = 0;
    for bottom in 0..=4 {
        if bottom % 4 != 0 {
            continue;
        }
        let leading = bottom / 4;
        for next in 0..=1 {
            let predicted = -2 * leading;
            let actual = -2 + 2 * leading + next;
            println!(
                "bottom={bottom}, next invariant={next}: required {predicted}, available {actual}"
            );
            assert_ne!(predicted, actual);
        }
        // Deliberately relax the single invariant capacity.
        if -2 * leading == -2 + 2 * leading + 2 {
            relaxed += 1;
        }
    }
    assert_eq!(relaxed, 1);
    println!("solutions 0; relaxed two-invariant control {relaxed}");
}
