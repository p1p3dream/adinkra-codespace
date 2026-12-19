#[allow(dead_code)]
mod w {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/bridge.rs");
    fn choose(k: usize) -> i64 {
        (1..=k as i64).fold(1, |v, j| v * (17 - j) / j)
    }
    fn reach(n: usize) -> i64 {
        (0..n).map(choose).sum()
    }
    pub fn run() {
        let mut s = vec![C::new(); 17];
        bump(&mut s[0], [0; 5], 1);
        for i in (0..32u32).filter(|m| m.count_ones() % 2 == 0) {
            let a = std::array::from_fn(|j| 1 - 2 * ((i >> j) & 1) as i16);
            for j in (1..=16).rev() {
                for (w, n) in s[j - 1].clone() {
                    bump(&mut s[j], add(w, a), n);
                }
            }
        }
        let mut types = Map::<W, Vec<usize>>::new();
        for (j, c) in s.into_iter().enumerate() {
            for (mut a, n) in d_ht(c) {
                assert_eq!(n, 1);
                a[4] = a[4].abs();
                types.entry(a).or_default().push(j);
            }
        }
        for (a, ds) in &types {
            let j = ds[0];
            assert!(ds.iter().all(|&d| d == j || d == 16 - j));
            let n = dim(*a, D);
            let mut m = vec![];
            for (y, v) in [(44, [4, 0, 0, 0]), (84, [2, 2, 2, 0]), (128, [3, 1, 1, 1])] {
                if (0..4).all(|k| a[k] >= v[k] && v[k] >= a[k + 1] && (a[k] - v[k]) % 2 == 0) {
                    m.push(y)
                }
            }
            let d = j + usize::from(j != 8);
            let c = reach((d + 1) / 2) + reach((d + 2) / 2);
            println!(
                "weights {a:?} layers {ds:?} size {n} active {m:?} max depth {d} Ward bound {c}"
            );
        }
    }
}
fn main() {
    w::run()
}
