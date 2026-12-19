// Exact Clifford controls in the same five-bit model as the charge checks.
mod spin {
    include!("neutral.rs");
    fn g(i: usize, v: S) -> S {
        if i == 10 {
            gamma(10, v)
        } else {
            sum(
                gamma(i % 5, v),
                gamma(i % 5 + 5, v),
                if i < 5 { 1 } else { -1 },
            )
        }
    }
    fn vol(mut v: S, w: usize) -> S {
        for i in 0..11 {
            if w >> i & 1 == 1 {
                v = g(i, v);
            }
        }
        v
    }
    pub fn audit() {
        for i in 0..32 {
            let s = unit(i);
            for j in 0..32 {
                let t = unit(j);
                assert_eq!(pair(s, t), -pair(t, s));
                assert_eq!(pair(s, t).abs(), (i ^ j == 31) as i64);
                for a in 0..11 {
                    assert_eq!(pair(s, g(a, t)), pair(t, g(a, s)));
                }
            }
            for a in 0..11 {
                for b in 0..11 {
                    assert_eq!(
                        sum(g(a, g(b, s)), g(b, g(a, s)), 1),
                        s.map(|x| x * if a != b {
                            0
                        } else if (5..10).contains(&a) {
                            -2
                        } else {
                            2
                        })
                    );
                }
            }
        }
        // Products reduce up to sign to XOR. Every nonempty even word has trace zero.
        let mut count = 0;
        for w in 0..2048usize {
            if w.count_ones() % 2 == 1 {
                continue;
            }
            count += 1;
            let mut trace = 0;
            for i in 0..32 {
                let s = vol(unit(i), w);
                trace += s[i];
                assert_eq!(s.iter().map(|x| x.abs()).sum::<i64>(), 1);
                assert_eq!(vol(s, w)[i].abs(), 1);
            }
            assert_eq!(trace, if w == 0 { 32 } else { 0 });
        }
        assert_eq!(count, 1024);
        // Lose the eleventh generator: the first ten's product centralizes their even words.
        for a in 0..11 {
            for b in 0..a {
                let commutes = (0..32)
                    .all(|i| vol(g(a, g(b, unit(i))), 1023) == g(a, g(b, vol(unit(i), 1023))));
                assert_eq!(commutes, a != 10);
            }
        }
        println!("J skew, 11 symmetric forms, Clifford signs, {count} independent even words; missing-axis control detected");
    }
}
fn main() {
    spin::audit();
    for (k, c) in [(5, 195), (11, 195), (13, 135)] {
        let d = k * (k - 1);
        let n = 165 * d + 6 * (c - 55 * k);
        assert!(135 * d < n && n < 163 * d);
        println!("k={k}: primitive triple mean {n}/{d} strictly interior");
    }
    let (c, d) = (4224, 165);
    let j = 17160 + 37752;
    assert_eq!(j, 8 * c + 128 * d);
    assert_eq!((64 * d - c) % 110, 66);
    assert!(!(0..=64 * d / 110).any(|h| {
        let g = 64 * d - 110 * h;
        g <= c && (c - g) % 220 == 0
    }));
    println!(
        "j1={j} equality impossible, 64D-c={} mod 110; 275 simple floor {}",
        (64 * d - c) % 110,
        65536 * 275
    );
}
