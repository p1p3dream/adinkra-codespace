mod f {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        for s in include_str!("ten_seven_rank.log")
            .lines()
            .filter(|s| s.starts_with("list [45, 44, 28, 27, 19, 18,"))
        {
            let (l, r) = s.split_once(']').unwrap();
            let j = nums(l)[6] as usize;
            let v = nums(r);
            assert_eq!(v.len() % 7, 0);
            let mut g = 0;
            let mut e = Set::new();
            for x in v.chunks(7) {
                assert_eq!(x[0], x[1]);
                assert!(x[4] <= x[0]);
                if x[4] == x[0] {
                    g += 1;
                    e.insert(x[5] - x[0]);
                }
            }
            let mut diff = [vec![], vec![], vec![]];
            for (w, c) in &a.rows {
                if c[j] != 0 {
                    for h in 3..=5 {
                        if w[..h].iter().sum::<i64>() >= [21, 24, 26][h - 3] {
                            diff[h - 3].push((w, c[j]));
                        }
                    }
                }
            }
            println!(
                "{j} face {g} excess {e:?} width {:?} {:?}",
                diff.each_ref().map(|l| l.len()),
                diff[0].iter().take(6).collect::<Vec<_>>()
            );
        }
    }
}
fn main() {
    f::run()
}
