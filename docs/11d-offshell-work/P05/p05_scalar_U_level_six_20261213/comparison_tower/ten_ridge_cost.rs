mod check {
    include!("ten_sparse.rs");
    fn dimension(w: W) -> i64 {
        let mut n = 1i128;
        let mut d = 1i128;
        for i in 0..5 {
            for j in i + 1..5 {
                for b in [1, -1] {
                    let r = (8 - 2 * i as i64) + b * (8 - 2 * j as i64);
                    n *= (w[i] + b * w[j] + r) as i128;
                    d *= r as i128;
                }
            }
        }
        assert_eq!(n % d, 0);
        (n / d) as i64 * if w[4] > 0 { 2 } else { 1 }
    }
    pub fn run() {
        let a = data();
        let cost = |i: usize| dimension(a.keys[i]);
        for i in [7, 12] {
            let c = (0..5)
                .map(|j| {
                    if j == 0 {
                        cost(i)
                    } else {
                        cost(i + j) + cost(i + j - 1)
                    }
                })
                .collect::<Vec<_>>();
            println!("start {i} {c:?}");
        }
        for first in 6..=8 {
            let mut w: Vec<_> = a
                .keys
                .iter()
                .enumerate()
                .filter(|(_, k)| k[0] == first)
                .map(|(i, _)| (cost(i), i))
                .collect();
            w.sort();
            println!("{first} cheapest {:?}", &w[..4]);
        }
        let ix = [104, 77, 42, 43];
        for w in [
            [16, 0, 0, 0, 0],
            [15, 1, 1, 1, 1],
            [14, 2, 2, 2, 0],
            [14, 2, 2, 2, 2],
        ] {
            let y = ix.map(|i| a.rows[&w][i]);
            println!("B5 {w:?} {ix:?} {y:?}");
        }
        for g4 in 1..=2 {
            for g3 in 0..=2 {
                for g2 in 0..=4 {
                    for d1 in 0..=4 {
                        for d2 in 0..=2 {
                            for d3 in 0..=1 {
                                for d4 in 0..=1 {
                                    for d0 in 0..=7 {
                                        let d = 3828 * g4
                                            + 2673 * g3
                                            + 1265 * g2
                                            + 288 * d0
                                            + 1408 * d1
                                            + 3520 * d2
                                            + 5280 * d3
                                            + 4224 * d4;
                                        if d >= 9592 || d2 + d3 + d4 < g4 {
                                            continue;
                                        }
                                        assert_eq!((g4, g3, d2 + d3 + d4), (1, 0, 1));
                                        let mut choices = 0;
                                        for mask in 0..32u32 {
                                            if mask.count_ones() < 3 {
                                                continue;
                                            }
                                            let x = |i: u32| mask & (1u32 << i) != 0;
                                            if (d1 == 0 && x(1))
                                                || (d1 + d0 == 0 && x(0))
                                                || (d3 == 0 && x(3))
                                                || (d4 == 0 && x(4))
                                            {
                                                continue;
                                            }
                                            if g2 == 0 && x(2) && (x(1) || x(3) || x(4)) {
                                                continue;
                                            }
                                            if x(0)
                                                && x(1)
                                                && x(4)
                                                && d0 == 0
                                                && d + 374 > 9591
                                                && g2 == 0
                                            {
                                                continue;
                                            }
                                            choices += 1;
                                            println!("open {d} {mask} {g2} {d0}{d1}{d2}{d3}{d4}");
                                        }
                                        assert_eq!(choices, 0);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        println!("m12 price cases cleared");
    }
}
fn main() {
    check::run()
}
