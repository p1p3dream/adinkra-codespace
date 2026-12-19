#![allow(dead_code)]
include!("../minimal_tower/edge641/nucleus.inc");
fn coeffs() -> [(usize, usize, i64); 13] {
    [
        (7, 0, -2),
        (7, 1, -3),
        (7, 2, -1),
        (7, 8, 2),
        (7, 15, 2),
        (7, 27, 5),
        (7, 30, 5),
        (14, 0, -4),
        (14, 1, 4),
        (14, 2, 7),
        (14, 15, -1),
        (14, 16, 5),
        (14, 23, 5),
    ]
}
fn main() {
    let g = gamma();
    let b = (0..512usize)
        .map(|m| {
            (0..9)
                .filter(|i| m >> i & 1 == 1)
                .fold(eye(), |u, i| mul(u, g[i]))
        })
        .collect::<Vec<_>>();
    let axes = (0..512usize)
        .filter(|m| matches!(m.count_ones(), 2 | 3))
        .collect::<Vec<_>>();
    let sig = |a: usize, i: usize| {
        let c = mul(b[a], b[i]);
        let d = mul(b[i], b[a]);
        if c == d {
            1
        } else {
            assert_eq!(c, d.map(|v| -v));
            -1
        }
    };
    let mut all = vec![];
    for (i, a, k) in coeffs() {
        assert_eq!(i.count_ones(), 3);
        assert_eq!(mul(b[a], b[a]), eye());
        let mut row = [0; 14];
        for &m in &axes {
            for j in 0..9 {
                if i >> j & 1 == 1 {
                    let t = (m.count_ones() as usize - 2) * 6
                        + (m & 1) * 3
                        + if j == 0 { 2 } else { m >> j & 1 };
                    row[t] += sig(m, a) * sig(m, i);
                }
            }
        }
        row[13] = if a == 0 { 15 } else { -1 };
        row[12] = (i & 1) as i64 * row[13];
        all.push(row.map(|v| v * k));
    }
    let sum: [i64; 14] = std::array::from_fn(|j| all.iter().map(|r| r[j]).sum());
    assert_eq!(&sum[..12], &[0; 12]);
    assert_eq!(&sum[12..], &[-40, -120]);
    for row in &all {
        assert_ne!(&row[..12], &[0; 12]);
    }
    println!("13-row separator {sum:?}; every omission or sign reversal breaks annihilation");
    // Use the charge with all-plus and all-minus spin labels.
    let mut ss = vec![];
    for i in 0..16 {
        ss.push(std::array::from_fn::<i64, 4, _>(|k| {
            if i >> k & 1 == 1 {
                1
            } else {
                -1
            }
        }))
    }
    for s in ss {
        for i in 0..9 {
            let a = std::array::from_fn::<i64, 4, _>(|k| {
                s[k] + if i == k {
                    2
                } else if i == k + 4 {
                    -2
                } else {
                    0
                }
            });
            assert!(!(a[0] == a[1] && a[2] == a[3] && a[0] - a[2] == 4));
        }
    }
    println!("144 spin-vector weights miss (2,2,-2,-2) modulo the all-one line");
}
