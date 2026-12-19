mod x {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let witness = include_str!("six-local/end77/graph-12.log")
            .lines()
            .find(|s| s.starts_with("k=12 weight=[3, 3, 3, 3] "))
            .unwrap();
        for part in [
            "slots=11 G1+lower rank=10 dual nnz=11",
            "0, 60138, [0, -4]",
            "1, 60152, [-2, 0]",
        ] {
            assert!(witness.contains(part));
        }
        let dual = [[-2, 0], [0, -4]];
        assert_eq!(dual[0][0] * dual[1][1] - dual[1][0] * dual[0][1], 8);
        let mut cut = vec![];
        let mut left = Set::new();
        for k in include_str!("ten_g4_lists.log")
            .lines()
            .filter(|l| l.starts_with("pending ["))
            .map(nums)
        {
            if k[0] != 104 {
                assert!(left.insert(k.clone()));
                println!("pending {k:?}");
                continue;
            }
            assert_eq!(&k[..6], &[104, 77, 45, 44, 28, 27]);
            for &i in &k {
                let b = |j| i64::from(i == j);
                let (d, c, h, j) = (b(104), b(77), b(45), b(44));
                for (w, r) in &a.rows {
                    if w[0] >= 14 {
                        let exp = match w {
                            [16, 0, 0, 0, 0] => d,
                            [15, 1, 1, 1, 1] => d + c,
                            [14, 0, 0, 0, 0] => c - d - h + j,
                            [14, 2, 0, 0, 0] => c + h - j,
                            [14, 2, 2, 0, 0] => d + c - h + j,
                            [14, 2, 2, 2, 0] => d + c + h,
                            [14, 2, 2, 2, 2] => c,
                            _ => 0,
                        };
                        assert_eq!(exp, r[i as usize]);
                    }
                }
                assert_eq!(a.rows[&[13, 3, 3, 1, 1]][i as usize], d + 2 * c + j);
            }
            // Affine comparison, values at a=0 and 1 determine all coefficients.
            for c in 1..=2 {
                let s = c - 1;
                for h in 0..=1 {
                    let x = [1, c, h, c + h, 0, 0, 0];
                    let m = |w: W| {
                        k.iter()
                            .zip(x)
                            .map(|(&i, n)| a.rows[&w][i as usize] * n)
                            .sum::<i64>()
                    };
                    assert_eq!(m([14, 2, 0, 0, 0]), 0);
                    let spare = m([14, 2, 2, 2, 0]) - 1 - 2 * (1 + s);
                    let cap = m([13, 3, 3, 1, 1]);
                    let cost = 2 + 2 + 2 * s + 1 + 1 + 2 * s + spare;
                    assert_eq!(spare, h - c);
                    assert_eq!(cost - cap, 1);
                    assert!(cost - 1 <= cap);
                    assert!(cost - (2 + 2 * s) <= cap);
                    println!(
                        "tail={} c={c} a={h} affine spare={spare} required={cost} capacity={cap}",
                        k[6]
                    );
                }
            }
            cut.push(k[6]);
            println!("cut {k:?} gap 1");
        }
        assert_eq!(cut, [8, 18]);
        assert_eq!(left.len(), 12);
        println!("pending count {}", left.len());
    }
}
fn main() {
    x::run()
}
