mod app {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut seen = Set::new();
        for l in include_str!("ten_three_more.log")
            .lines()
            .filter(|x| x.starts_with("pending ["))
        {
            let ids = &nums(l)[..6];
            for n in [4, 5] {
                let h = |x: &W| x[..n].iter().sum::<i64>();
                let p = ids.iter().map(|&i| i as usize).collect::<Vec<_>>();
                let max = a
                    .rows
                    .iter()
                    .filter(|(_, r)| p.iter().any(|&i| r[i] != 0))
                    .map(|(w, _)| h(w))
                    .max()
                    .unwrap();
                for &i in &p {
                    if !seen.insert((i, max, n)) {
                        continue;
                    }
                    let v: Vec<_> = a
                        .rows
                        .iter()
                        .filter(|(w, r)| h(w) >= max - if n == 4 { 0 } else { 1 } && r[i] != 0)
                        .map(|(w, r)| (w, r[i]))
                        .collect();
                    if v.is_empty() {
                        continue;
                    }
                    println!("face {n} h{max} i{i} {v:?}");
                }
            }
        }
    }
}
fn main() {
    app::run()
}
