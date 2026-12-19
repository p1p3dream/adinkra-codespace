mod app {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut counts = [0; 2];
        for line in include_str!("ten_six_holes.log")
            .lines()
            .filter(|x| x.starts_with("pending ["))
        {
            let labels = nums(line);
            let ids: [usize; 6] = std::array::from_fn(|i| labels[i] as usize);
            let n = a.keys[ids[0]][0];
            let m = n + 8;
            let mut cut = (11..15).contains(&m);
            let mut full = [false; 6];
            if cut {
                let v = nums(
                    include_str!("ten_six_hook.log")
                        .lines()
                        .find(|l| l.starts_with(&format!("open {ids:?} ")))
                        .unwrap(),
                );
                for ray in v[6..].chunks_exact(6) {
                    let dim = |r: &Row| (0..6).map(|i| ray[i] * r[ids[i]]).sum::<i64>();
                    for (w, r) in &a.rows {
                        if w[0] == m && *w != [m, 1, 1, 1, 1] && dim(r) > 0 {
                            cut = false
                        }
                    }
                    let t = a.rows.get(&[m, 1, 1, 1, 1]).map_or(0, dim);
                    let g = |j: usize| {
                        a.rows
                            .get(&std::array::from_fn(|i| {
                                if i == 0 {
                                    m - 1
                                } else if i <= j {
                                    2
                                } else {
                                    0
                                }
                            }))
                            .map_or(0, dim)
                    };
                    let slack = 4 * t - g(1) - 2 * g(2);
                    if slack < 0 {
                        cut = false
                    }
                    if slack == 0 {
                        for i in 0..6 {
                            full[i] |= ray[i] > 0;
                        }
                    }
                }
                cut &= full.contains(&false);
            }
            counts[cut as usize] += 1;
            println!("{} {ids:?}", if cut { "long" } else { "pending" });
        }
        println!("pending cut {counts:?}");
    }
}
fn main() {
    app::run()
}
