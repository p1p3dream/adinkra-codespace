mod m {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut seen = Set::new();
        for k in include_str!("ten_four_check.log")
            .lines()
            .filter(|l| l.starts_with("pending ["))
            .map(nums)
        {
            let m = a.keys[k[0] as usize][0] + 8;
            for i in k {
                let j = i as usize;
                if a.keys[j][0] < m - 10 || !seen.insert((m, j)) {
                    continue;
                }
                let mut x: [Vec<_>; 3] = std::array::from_fn(|_| vec![]);
                for (&w, c) in &a.rows {
                    if w[0] >= m - 2 && c[j] != 0 {
                        x[(m - w[0]) as usize]
                            .push((w[1..].iter().fold(0, |a, &s| 10 * a + s), c[j]));
                    }
                }
                println!(
                    "{m} {i} {:?} top {:?} lower {:?} second {:?}",
                    a.keys[j], x[0], x[1], x[2]
                );
            }
        }
    }
}
fn main() {
    m::run()
}
