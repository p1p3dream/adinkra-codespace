mod app {
    include!("ten_sparse.rs");
    fn add(w: W, n: u32) -> M<W, u32> {
        (0u32..32)
            .filter(|i| i.count_ones() == n)
            .filter_map(|i| {
                let x = std::array::from_fn(|j| w[j] + ((i >> j) & 1) as i64);
                x.windows(2).all(|p| p[0] >= p[1]).then_some((x, i))
            })
            .collect()
    }
    fn dim(w: W) -> i64 {
        let (mut a, mut b) = (1, 1);
        for i in 0..5 {
            for j in 0..i {
                let k = (i - j) as i64;
                a *= w[j] - w[i] + k;
                b *= k;
            }
        }
        assert_eq!(a % b, 0);
        a / b
    }
    pub fn run() {
        let a = data();
        let v = [3, 1, 1, 1, 0];
        let mut w = Vec::new();
        for ids in [vec![45, 44], vec![28], vec![27], vec![18], vec![8]] {
            let mut tab = vec![];
            for (&x, r) in &a.rows {
                let n = ids.iter().map(|i| r[*i]).sum::<i64>();
                if n != 0 && x.iter().sum::<i64>() >= 26 {
                    let y = x.map(|j| (j - if x.iter().sum::<i64>() == 27 { 3 } else { 2 }) / 2);
                    tab.push((y, n, dim(y)));
                }
            }
            assert_eq!(
                tab,
                match ids[0] {
                    45 => vec![
                        ([3, 2, 1, 1, 1], 1, 40),
                        ([3, 2, 2, 1, 0], 1, 175),
                        ([3, 1, 1, 1, 0], 1, 70),
                        ([4, 1, 1, 1, 1], 1, 35),
                        ([4, 2, 1, 1, 0], 1, 450)
                    ],
                    28 => vec![([3, 2, 1, 1, 1], 1, 40)],
                    _ => vec![],
                }
            );
            println!("{ids:?} {tab:?}");
        }
        for (x, i) in add(v, 2).into_iter().rev() {
            println!("{i:05b} {x:?} dim {}", dim(x));
            w.push(x)
        }
        for (y, _) in add(v, 4) {
            let paths: Vec<_> = w
                .iter()
                .enumerate()
                .filter_map(|(i, &x)| add(x, 2).contains_key(&y).then_some(i + 1))
                .collect();
            println!("{y:?} dim {} via {paths:?}", dim(y))
        }
    }
}
fn main() {
    app::run()
}
