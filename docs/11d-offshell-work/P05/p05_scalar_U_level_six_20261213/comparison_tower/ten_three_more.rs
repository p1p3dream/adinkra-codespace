mod app {
    include!("ten_sparse.rs");
    type Map = M<W, i64>;
    fn add(r: &mut Map, x: W, n: i64) {
        *r.entry(x).or_default() += n
    }
    // Weyl restriction at maximum and next: only GL3 x B2 roots have height zero
    fn prod(w: W, v: W) -> Option<(W, i64)> {
        let rho = [4, 2, 0, 3, 1];
        let mut f = 1;
        let mut x: W = std::array::from_fn(|j| w[j] + v[j] + rho[j]);
        for i in 0..5 {
            if i >= 3 {
                if x[i] == 0 {
                    return None;
                }
                if x[i] < 0 {
                    x[i] *= -1;
                    f *= -1
                }
            }
            for j in (if i >= 3 { 3 } else { 0 })..i {
                if x[j] == x[i] {
                    return None;
                }
                if x[j] < x[i] {
                    x.swap(j, i);
                    f *= -1
                }
            }
        }
        Some((std::array::from_fn(|j| x[j] - rho[j]), f))
    }
    fn shift(m: &Map, charges: &[W]) -> Map {
        let mut y = Map::new();
        for (&w, &n) in m {
            for &v in charges {
                if let Some((x, f)) = prod(w, v) {
                    add(&mut y, x, n * f)
                }
            }
        }
        y.retain(|_, v| *v != 0);
        y
    }
    fn h(x: W) -> i64 {
        x[..3].iter().sum()
    }
    pub fn run() {
        let a = data();
        let mut counts = [0; 5];
        let log = include_str!("ten_facemap.log");
        for l in include_str!("ten_ladder.log")
            .lines()
            .filter(|l| l.starts_with("pending ["))
        {
            let ix = nums(l);
            let heights: Vec<i64> = ix.iter().map(|&i| h(a.keys[i as usize]) + 12).collect();
            let m = *heights.iter().max().unwrap();
            let mut excess = vec![];
            for (&i, &k) in ix.iter().zip(&heights) {
                if k < m - 1 {
                    continue;
                }
                let line = log
                    .lines()
                    .find(|l| l.starts_with(&format!("{i} h ")))
                    .unwrap();
                assert!(line.ends_with("diff {}"));
                if k == m - 1 {
                    excess.push(i);
                }
            }
            let (b, s) = match (m, ix[0]) {
                (_, 48) => (0, "loop"),
                (21, 15) => {
                    assert_eq!(excess, [15, 14]);
                    (1, "third-axis")
                }
                (20, 14 | 15) => {
                    assert_eq!(excess, [8]);
                    (2, "symmetric")
                }
                (24, 45) => {
                    assert!(excess.is_empty());
                    (3, "empty")
                }
                (21, 16) => {
                    assert_eq!(excess, [16, 15]);
                    let raw = nums(
                        include_str!("ten_six_hook.log")
                            .lines()
                            .find(|s| s.starts_with(&format!("open {ix:?} ")))
                            .unwrap(),
                    );
                    assert!(raw.len() > 6 && raw.len() % 6 == 0);
                    for x in raw[6..].chunks_exact(6) {
                        assert_eq!(x[0], x[1]);
                        assert!(x[2] >= x[0]);
                    }
                    (4, "pending")
                }
                _ => (4, "pending"),
            };
            counts[b] += 1;
            println!("{s} {ix:?} h={m} high={heights:?} extra={excess:?}");
        }
        println!("loop axis symmetric empty open {counts:?}");
        assert_eq!(counts, [2, 4, 2, 1, 9]);
    }
}
fn main() {
    app::run()
}
