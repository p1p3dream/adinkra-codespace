#![allow(dead_code)]
mod cliff {
    include!("../minimal_tower/edge641/nucleus.inc");
    pub fn check() {
        let g = gamma();
        let mut counts = [[0i64; 16]; 2];
        for m in 0..512u32 {
            let k = m.count_ones() as usize;
            if k != 2 && k != 3 {
                continue;
            }
            let b = (0..9)
                .filter(|i| m >> i & 1 != 0)
                .fold(eye(), |u, i| mul(u, g[i]));
            counts[k - 2][b[0].unsigned_abs() as usize - 1] += 1;
        }
        let mut pairs = std::collections::BTreeSet::new();
        for i in 1..16 {
            pairs.insert((counts[0][i], counts[1][i]));
        }
        assert_eq!(pairs, [(1, 7), (4, 4)].into_iter().collect());
        assert!(counts.iter().all(|a| a[0] == 0));
        println!("G2/G3 unit test {pairs:?} determinant -24");
    }
}
mod table {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut seen = Set::new();
        let mut verdict = [0; 3];
        for l in include_str!("ten_grid.log")
            .lines()
            .filter(|s| s.starts_with("pending ["))
        {
            let ix: [usize; 6] = std::array::from_fn(|j| nums(l)[j] as usize);
            assert!(seen.insert(ix));
            if ix[0] == 77 {
                assert_eq!(&ix[..5], &[77, 45, 44, 28, 27]);
                assert!([8, 18].contains(&ix[5]));
                verdict[0] += 1;
                println!("descendant {ix:?}");
                continue;
            }
            let m = a.keys[ix[0]][0] + 8;
            let row = |h: i64, n: i64| {
                let w = [m - h, n / 1000, n / 100 % 10, n / 10 % 10, n % 10];
                ix.map(|i| a.rows.get(&w).map_or(0, |v| v[i]))
            };
            if ![42, 104].contains(&ix[0]) {
                verdict[2] += 1;
                println!("pending {ix:?}");
                continue;
            }
            for (w, r) in &a.rows {
                if !ix.iter().any(|&i| r[i] != 0) {
                    continue;
                }
                assert!(w[0] <= m);
                let n = w[1..].iter().fold(0, |v, x| 10 * v + x);
                if w[0] == m {
                    assert_eq!(n, 0)
                }
                if w[0] == m - 1 {
                    assert!([1111, 3111, 3311, 3331].contains(&n));
                }
            }
            let d = row(0, 0);
            assert_eq!(d, [1, 0, 0, 0, 0, 0]);
            let [s, z, w, q] = [1111, 3111, 3311, 3331].map(|n| row(1, n));
            let [g2, g3, g4, h2, h3] = [2200, 2220, 2222, 4200, 4220].map(|n| row(2, n));
            let f: [i64; 6] =
                std::array::from_fn(|i| g2[i] + g3[i] - 2 * (d[i] + s[i] + z[i] + w[i]));
            let h: [i64; 6] = std::array::from_fn(|i| h2[i] + h3[i] - 2 * z[i]);
            let diag: [i64; 6] = std::array::from_fn(|i| g4[i] + d[i] - s[i] - z[i] - w[i] - q[i]);
            let cut = |r: [i64; 6]| r.iter().all(|&x| x <= 0) && r.iter().any(|&x| x < 0);
            if cut(f) {
                println!("sum {ix:?} {f:?}");
            } else if w == [0; 6] && q == [0; 6] && cut(std::array::from_fn(|i| f[i] + h[i])) {
                println!("sum+hook {ix:?} {f:?} + {h:?}");
            } else if cut(diag) {
                println!("loop {ix:?} {diag:?}");
            } else {
                verdict[2] += 1;
                println!("unresolved {ix:?} {f:?} {h:?} {diag:?}");
                continue;
            }
            verdict[1] += 1;
        }
        println!("77, singlet, pending {verdict:?}");
        assert_eq!(seen.len(), 45);
    }
}
fn main() {
    cliff::check();
    table::run()
}
