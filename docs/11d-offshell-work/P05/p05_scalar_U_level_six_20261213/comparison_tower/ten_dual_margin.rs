mod f {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut seen = Set::new();
        for k in include_str!("ten_dual_budget.log")
            .lines()
            .filter(|l| {
                l.starts_with("pending [43, 42, 28, 27")
                    || l.starts_with("pending [105, 104, 78, 77")
            })
            .map(nums)
        {
            let m = a.keys[k[0] as usize][0] + 8;
            let mut rows = vec![];
            for &i in &k {
                let c = |w: W| a.rows[&w][i as usize];
                let (d, t, n, w) = (
                    c([m, 0, 0, 0, 0]),
                    c([m, 2, 0, 0, 0]),
                    c([m - 1, 1, 1, 1, 1]),
                    c([m - 1, 3, 1, 1, 1]),
                );
                let g = |j: usize| {
                    let mut h = [0; 5];
                    h[0] = m - 2;
                    h[1..=j].fill(2);
                    c(h) + [t, d, t, 0, 0][j]
                };
                let h = |j: usize| {
                    let mut v = [0; 5];
                    v[0] = m - 2;
                    v[1..=j].fill(2);
                    v[1] = 4;
                    c(v) + if j == 1 { t } else { 0 }
                };
                let r = [
                    d,
                    t,
                    n,
                    w,
                    g(2) + g(3) - 2 * n - 2 * w + 2 * t,
                    g(3) + g(4) - 2 * n - 2 * w + d + 2 * t,
                    g(4) - n - w + d + t,
                    h(1) + h(2) - 2 * w + t,
                    h(2) + h(3) - 2 * w,
                    h(3) + h(4) - 2 * w + t,
                    h(4) - w + t,
                ];
                if seen.insert((i, r)) {
                    println!("{i} {r:?}")
                }
                rows.push(r);
            }
            let xs = nums(
                include_str!("ten_seven_rank.log")
                    .lines()
                    .find(|s| s.starts_with(&format!("list {k:?} ")))
                    .unwrap()
                    .split_once(']')
                    .unwrap()
                    .1,
            );
            let v: Vec<[i64; 11]> = xs
                .chunks_exact(7)
                .map(|x| std::array::from_fn(|j| x.iter().zip(&rows).map(|(&u, r)| u * r[j]).sum()))
                .collect();
            let mut cur = v.clone();
            for cond in [0, 1, 2, 3, 4, 5, 6, 7] {
                let val = |r: &[i64; 11]| {
                    let [d, t, n, w, g23, g34, g4, h12, h23, h34, h4] = *r;
                    match cond {
                        0 => g34 - d,
                        1 => g4,
                        2 => h23 + 2 * g4 - 2 * t,
                        3 => h12 + g4 - t,
                        4 => h34 + g4 - t,
                        5 => g23 - 2 * d,
                        6 => h23 + 2 * g34 - 2 * t,
                        _ => n - 2 * d - t,
                    }
                };
                if cur.iter().all(|r| val(r) <= 0) {
                    cur.retain(|r| val(r) == 0);
                }
            }
            println!(
                "{k:?} {}->{} {:?}",
                v.len(),
                cur.len(),
                cur.iter().find(|r| r[1] > 0)
            );
        }
    }
}
fn main() {
    f::run()
}
