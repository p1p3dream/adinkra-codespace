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
        let q: Vec<W> = (0..32)
            .map(|i| std::array::from_fn(|j| if i >> j & 1 == 0 { -1 } else { 1 }))
            .filter(|&x| h(x) == -1)
            .collect();
        assert_eq!(q.len(), 12);
        let mut keys = Set::new();
        for l in include_str!("ten_ladder.log")
            .lines()
            .filter(|s| s.starts_with("pending ["))
        {
            for k in nums(l) {
                keys.insert(k as usize);
            }
        }
        for k in keys {
            let m = 12 + h(a.keys[k]);
            let mut top = Map::new();
            let mut next = Map::new();
            for (&w, x) in &a.rows {
                if x[k] != 0 && h(w) >= m - 1 {
                    assert!(h(w) <= m);
                    add(if h(w) == m { &mut top } else { &mut next }, w, x[k]);
                }
            }
            for (u, j) in shift(&top, &q) {
                add(&mut next, u, -j);
            }
            next.retain(|_, x| *x != 0);
            println!("{k} h {m} top {top:?} diff {next:?}");
        }
    }
}
fn main() {
    app::run()
}
