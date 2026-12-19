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
        for (i, j, k, l, r) in [(15, 14, 8, 7, 1), (45, 44, 28, 27, 8), (45, 44, 28, 27, 18)] {
            let m = 12 + h(a.keys[i]);
            let s = m - 12;
            for ids in [vec![i, j], vec![k], vec![l], vec![r]] {
                let coeff = |x: &Row| ids.iter().map(|&u| x[u]).sum::<i64>();
                let mut top = Map::new();
                let mut next = Map::new();
                for (&w, x) in &a.rows {
                    let n = coeff(x);
                    if n != 0 && h(w) >= m - 1 {
                        assert!(h(w) <= m);
                        add(if h(w) == m { &mut top } else { &mut next }, w, n);
                    }
                }
                let main = Map::from([([s, 6, 6, 2, 0], 1)]);
                let extra = Map::from([([8, 8, 6, 0, 0], 1)]);
                assert_eq!(
                    top,
                    if ids[0] == i {
                        main
                    } else if ids[0] == 18 {
                        extra
                    } else {
                        Map::new()
                    }
                );
                let mut delta = next.clone();
                for (x, n) in shift(&top, &q) {
                    add(&mut delta, x, -n)
                }
                delta.retain(|_, x| *x != 0);
                assert_eq!(
                    delta,
                    if ids[0] == k {
                        Map::from([([s - 1, 7, 5, 1, 1], 1)])
                    } else {
                        Map::new()
                    }
                );
                println!("h{m} ids {ids:?} top {top:?} next {next:?} delta {delta:?}");
            }
        }
    }
}
fn main() {
    app::run()
}
