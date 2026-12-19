#[allow(dead_code)]
mod code {
    include!("../../p05_117_transverse_restriction_20261212/regular/strict_parent/census.rs");
    fn decompose(mut a: Ch) -> Ch {
        for i in 0..5 {
            for j in i..5 {
                for t in if i == j { vec![0] } else { vec![2, -2] } {
                    let mut d = [0; 5];
                    d[i] = -2;
                    if j != i {
                        d[j] = t
                    }
                    for (w, n) in a.clone() {
                        *a.entry(add(w, d)).or_default() -= n;
                    }
                    a.retain(|_, k| *k != 0);
                }
            }
        }
        a.retain(|w, _| w[4] >= 0 && w.windows(2).all(|p| p[0] >= p[1]));
        a
    }
    pub fn run() {
        let s: Vec<W> = (0u32..32)
            .map(|i| std::array::from_fn(|j| 2 * ((i >> j) & 1) as i32 - 1))
            .collect();
        let mut v = vec![[0; 5]];
        for j in 0..5 {
            for a in [-2, 2] {
                let mut w = [0; 5];
                w[j] = a;
                v.push(w)
            }
        }
        let mut gamma = sym(&s, 3, false);
        update(
            &mut gamma,
            &convolution(&sym(&s, 1, false), &sym(&v, 1, false)),
            -1,
        );
        let mut gauge = sym(&v, 2, true);
        for c in [&s, &v] {
            update(&mut gauge, &sym(c, 1, false), 1)
        }
        let a = decompose(gamma.clone());
        let b = decompose(gauge.clone());
        println!("Gamma3 = {a:?}, dimension {}", total(&gamma));
        println!("parameter = {b:?}, dimension {}", total(&gauge));
        assert!(a.keys().all(|w| !b.contains_key(w)));
        assert_eq!((total(&gamma), total(&gauge)), (5632, 98));
        let l = 32 * 31 / 2 * 32 - 32 * 31 * 30 / 6;
        assert_eq!(l, 32 * 517 - 5632);
        println!("kernel in exterior degree 2: {l}; S tensor L rank {l}");
        for mask in 0usize..8 {
            let e: i64 = (0..3)
                .filter(|i| mask & (1 << i) != 0)
                .map(|i| [11i64, 32, 55][i])
                .sum();
            let mind = 5632 + (32 * e - (98 - e)).max(0);
            let r = mind - (517 + e) + 32 - 1;
            println!("extra={e}, required fields >= {mind}, field quotient >= {r} regular units");
            assert!(r >= 5146);
            assert_eq!(r == 5146, e == 0);
        }
    }
}
fn main() {
    code::run()
}
