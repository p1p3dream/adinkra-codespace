// Clifford signs, including noncontiguous slices. Four exterior bits.
fn sg(m: u32) -> i64 {
    1 - 2 * (m.count_ones() % 2) as i64
}
fn g(m: u32, i: u32) -> (u32, i64) {
    if i == 8 {
        return (m, sg(m));
    }
    let j = i % 4;
    if (m >> j) & 1 != i / 4 {
        return (m, 0);
    }
    (m ^ (1 << j), sg(m % (1 << j)))
}
fn pair(a: u32, b: u32) -> i64 {
    if a + b == 15 {
        sg(a & 10)
    } else {
        0
    }
}
fn main() {
    let mut n = 0;
    for a in 0..16 {
        for i in 0..9 {
            let (x, d) = g(a, i);
            for b in 0..16 {
                let (y, e) = g(b, i);
                assert_eq!(d * pair(x, b), e * pair(a, y));
                n += 1
            }
        }
    }
    println!("self-adjoint axis entries {n}");
    let mut rejected = 0;
    let mut slices = 0;
    for fix in 0u32..16 {
        if ![1, 2].contains(&fix.count_ones()) {
            continue;
        }
        for set in 0..16 {
            if set & !fix != 0 {
                continue;
            }
            let other = (0..4).filter(|&i| fix >> i & 1 == 0).collect::<Vec<_>>();
            let mut polarity = None;
            let j = |a: u32, b: u32| {
                let mut x = b;
                let mut s = 1;
                for i in 0..4 {
                    if fix >> i & 1 == 1 {
                        let (y, d) = g(x, if set >> i & 1 == 1 { i + 4 } else { i });
                        x = y;
                        s *= d;
                    }
                }
                s * pair(a, x)
            };
            for a in 0..16 {
                if a & fix != set {
                    continue;
                }
                for b in 0..16 {
                    if b & fix != set {
                        continue;
                    }
                    if fix.count_ones() == 2 && j(a, b) != 0 {
                        let c = sg(a & (1 << other[1]));
                        let expected = *polarity.get_or_insert(j(a, b) * c);
                        assert_eq!(j(a, b), expected * c);
                        if j(a, b) != expected * c * sg(a & (1 << other[0])) {
                            rejected += 1
                        }
                    }
                    for l in 0..9 {
                        if l < 8 && fix >> (l % 4) & 1 == 1 {
                            continue;
                        }
                        let (x, d) = g(a, l);
                        let (y, e) = g(b, l);
                        let sign = if fix.count_ones() == 1 { -1 } else { 1 };
                        assert_eq!(d * j(x, b), sign * e * j(a, y));
                    }
                }
            }
            slices += 1;
        }
    }
    assert_eq!(slices, 32);
    assert_eq!(rejected, 48);
    println!("slice checks {slices} wrong relative sign rejected on {rejected} entries");
    // Johnson block for coupling 2 and 3. Start with the pair 01, use
    // 28 times the primitive projector, then sum over contained pairs.
    let list = (0u32..512)
        .filter(|m| m.count_ones() == 2)
        .collect::<Vec<_>>();
    let z = |m: u32| match (m & 3).count_ones() {
        2 => 21,
        1 => -3,
        _ => 1,
    };
    for i in 0..9 {
        assert_eq!(
            list.iter()
                .filter(|&&m| m >> i & 1 == 1)
                .map(|&m| z(m))
                .sum::<i64>(),
            0
        )
    }
    assert_eq!(list.iter().map(|&m| z(m).pow(2)).sum::<i64>(), 28 * z(3));
    let rows = [7, 28].map(|t| {
        list.iter()
            .filter(|&&m| m & t == m)
            .map(|&m| z(m))
            .sum::<i64>()
    });
    assert_eq!(rows, [15, 3]);
    println!("V2 cross /28 {rows:?}; V0 cross /36 [3,3]");
    println!("rank bound {}", 46981u64 * 65536);
}
