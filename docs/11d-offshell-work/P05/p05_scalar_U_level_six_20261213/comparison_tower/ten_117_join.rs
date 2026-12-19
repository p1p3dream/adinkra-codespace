// Compare all signed coefficients and independently tabulate the equality case.
mod direct {
    include!("ten_jump117_dual.rs");
    pub fn rows() -> (C, C) {
        let c = massive(exterior(1));
        (invert(&c), c)
    }
}
mod table {
    include!("ten_v117_independent.rs");
    pub fn join() {
        let mut h = Ch::new();
        for l in include_str!("c1_prices.log")
            .lines()
            .filter(|l| l.starts_with("price "))
        {
            let f: Vec<i128> = l
                .split(|c: char| !c.is_ascii_digit() && c != '-')
                .filter(|s| !s.is_empty())
                .map(|s| s.parse().unwrap())
                .collect();
            for field in f[5..].chunks_exact(6) {
                if field[..5] == w("33111") {
                    assert!(h.insert(f[..5].try_into().unwrap(), field[5]).is_none());
                }
            }
        }
        let c = res(&h);
        assert!(c.values().all(|n| *n > 0));
        assert_eq!(up(c.clone()), h);
        assert_eq!(h.iter().map(|(&x, &n)| dim(x) * n).sum::<i128>(), 73400320);
        println!("{} B5 rows -> {} sign-grouped D5 types", h.len(), c.len());

        let (dh, dc) = super::direct::rows();
        let cast = |b: std::collections::BTreeMap<[i64; 5], i64>| -> Ch {
            b.into_iter()
                .map(|(x, m)| (x.map(i128::from), m.into()))
                .collect()
        };
        assert_eq!(cast(dh), h);
        assert_eq!(cast(dc), c);
        let u = up(c.clone());
        assert_eq!(u, h);
        let mut cases = 0;
        for n in 0..=1 {
            let rem = 461824 - 457600 * n;
            if rem % 4224 == 0 {
                cases += 1;
                let k = Ch::from([(w("b3111"), n), (w("33333"), rem / 4224)]);
                let restriction = res(&k);
                assert!(restriction.get(&w("31111")).copied().unwrap_or_default() < 2);
                println!(
                    "odd equality {k:?}; 31111 capacity {}",
                    restriction.get(&w("31111")).copied().unwrap_or_default()
                );
            }
        }
        assert_eq!(cases, 1);
        println!("Complete column match; minima incompatible.");
    }
}
fn main() {
    table::join()
}
