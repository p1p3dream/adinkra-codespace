mod layers {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut seen = Set::new();
        for l in include_str!("ten_six_lattice.log")
            .lines()
            .filter(|l| l.starts_with("pending "))
        {
            let v = nums(l);
            let ids: [usize; 6] = std::array::from_fn(|i| v[i] as usize);
            let m = a.keys[ids[0]][0] + 8;
            let js: Vec<_> = ids
                .into_iter()
                .filter(|&i| a.keys[i][0] >= m - 10)
                .collect();
            if !seen.insert(js.clone()) {
                continue;
            }
            println!("list {js:?} m {m}");
            for i in (0..=2).rev() {
                let mut s = vec![];
                for (w, row) in &a.rows {
                    if w[0] != m - i {
                        continue;
                    }
                    let x: Vec<_> = js.iter().map(|&i| row[i]).collect();
                    if x.iter().any(|&v| v != 0) {
                        s.push(format!(
                            "{}{:?}",
                            w.iter().skip(1).fold(0, |a, &b| a * 10 + b),
                            x
                        ))
                    }
                }
                println!("  {i} {}", s.join(" "));
            }
        }
    }
}
fn main() {
    layers::run()
}
