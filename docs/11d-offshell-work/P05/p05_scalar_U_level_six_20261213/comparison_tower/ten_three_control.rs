// Exterior five-mode calculation; irrelevant common bilinear scale fixed by vacuum.
fn sign(a: u32) -> i32 {
    if a % 2 == 0 {
        1
    } else {
        -1
    }
}
fn gam(m: u32, i: u32) -> (u32, i32) {
    if i == 10 {
        return (m, sign(m.count_ones()));
    }
    let b = 1 << (i % 5);
    if (m & b != 0) != (i >= 5) {
        return (m, 0);
    }
    (m ^ b, sign((m & (b - 1)).count_ones()))
}
fn bil(a: u32, b: u32, i: u32) -> i32 {
    let (d, c) = gam(b, i);
    if a ^ d != 31 {
        return 0;
    }
    c * sign((0..5).filter(|&j| a >> j & 1 == 1).map(|j| j + 1).sum())
}
fn main() {
    for a in 0..32 {
        for b in 0..32 {
            for i in 0..11 {
                assert_eq!(bil(a, b, i), bil(b, a, i))
            }
        }
    }
    let lo = |a: u32, s: u32| (1 << a) | (s << 3);
    let hi = |a: u32, s: u32| 7 ^ lo(a, s);
    let om = |s, t| bil(lo(0, s), lo(1, t), 2);
    let mut count = 0;
    for a in 0..3 {
        for b in 0..3 {
            for s in 0..4 {
                for t in 0..4 {
                    assert_eq!(om(s, t), -om(t, s));
                    assert_eq!(om(s, t).abs(), i32::from(s ^ t == 3));
                    for i in 0..11 {
                        let r = if a == b || i >= 3 || i == a || i == b {
                            0
                        } else if (a + 1) % 3 == b {
                            1
                        } else {
                            -1
                        };
                        assert_eq!(bil(lo(a, s), lo(b, t), i), r * om(s, t));
                        assert_eq!(
                            bil(hi(a, s), hi(b, t), i).abs(),
                            i32::from(i >= 5 && i < 8 && i != a + 5 && i != b + 5 && a != b)
                                * om(s, t).abs()
                        );
                        if [3, 4, 8, 9, 10].contains(&i) {
                            assert_eq!(
                                bil(lo(a, s), hi(b, t), i),
                                if a == b {
                                    sign(a) * bil(lo(0, s), hi(0, t), i)
                                } else {
                                    0
                                }
                            );
                        }
                        count += 1;
                    }
                }
            }
        }
    }
    // In the remaining two modes, even products of four isotropic axes and parity give matrix units.
    let mut units = 0;
    for u in 0..4 {
        for v in 0..4 {
            for x in 0..4 {
                let (mut m, mut c) = (x << 3, 1);
                for j in 0..2 {
                    if v >> j & 1 != 0 {
                        let (n, e) = gam(m, 8 + j);
                        m = n;
                        c *= e
                    }
                }
                for j in 0..2 {
                    for i in [3 + j, 8 + j] {
                        let (n, e) = gam(m, i);
                        m = n;
                        c *= e
                    }
                }
                for j in 0..2 {
                    if u >> j & 1 != 0 {
                        let (n, e) = gam(m, 3 + j);
                        m = n;
                        c *= e
                    }
                }
                if (u as u32).count_ones() % 2 != (v as u32).count_ones() % 2 {
                    c *= gam(m, 10).1
                }
                assert_eq!(c.abs(), i32::from(x == v));
                if c != 0 {
                    assert_eq!(m, u << 3)
                }
            }
            units += 1;
        }
    }
    println!("{count} split bracket slots; {units} even transverse units");
    for (a, b) in [(0, 1), (1, 2), (2, 0)] {
        for s in 0..4 {
            let v = lo(a, s);
            let w = lo(b, s ^ 3);
            assert_eq!(bil(v, w, 3 - a - b).abs(), 1);
            for r in 0..4 {
                assert_eq!(bil(lo(a, r), w, 3 - a - b).abs(), i32::from(r == s))
            }
            assert_eq!(bil(v, lo(b, s), 3 - a - b), 0);
            assert_eq!(bil(v, w, a), 0)
        }
    }
    println!("12 plane and label controls, both wrong-momentum and zero-pair changes detected; 4*5 > 3*5");
}
