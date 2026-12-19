mod a {
    include!("ten_sparse.rs");
    pub fn run() {
        let mut ratios = vec![];
        for c in [8, 14, 18, 20] {
            let edge = 28i64 * c;
            let l0 = 567 - edge;
            let other = 8 * 63 * (4 * c - 36) + 9 * edge;
            assert_eq!(other % 7, 0);
            let l1 = 4536 - edge - other / 7;
            assert!(l0 > 0 && l1 > 0);
            println!("{c} loops {l0},{l1}, edge {edge}");
            for &(x, y) in &ratios {
                assert_ne!(x * l0 * l1, y * edge * edge)
            }
            ratios.push((edge * edge, l0 * l1));
        }
        let a = data();
        let mut count = 0;
        let mut pops = 0;
        for k in include_str!("ten_marked_form.log")
            .lines()
            .filter(|l| l.starts_with("split ") || l.starts_with("short "))
            .map(nums)
        {
            let rays = nums(
                include_str!("ten_seven_rank.log")
                    .lines()
                    .find(|l| l.starts_with(&format!("list {k:?} ")))
                    .unwrap()
                    .split_once(']')
                    .unwrap()
                    .1,
            );
            let mut any = 0;
            for x in rays.chunks_exact(7) {
                let mass = |w: W| {
                    k.iter()
                        .zip(x)
                        .map(|(&i, &y)| a.rows[&w][i as usize] * y)
                        .sum::<i64>()
                };
                let t = mass([14, 2, 2, 0, 0]);
                let v = mass([14, 2, 0, 0, 0]);
                let d = mass([14, 0, 0, 0, 0]);
                let h = mass([14, 2, 2, 2, 0]);
                if k[3] == 28 {
                    assert_eq!(t, x[0]);
                    assert_eq!(h, 0);
                    assert_eq!(mass([13, 3, 3, 1, 1]), t);
                } else {
                    assert_eq!(
                        mass([13, 1, 1, 1, 1]) + mass([13, 3, 1, 1, 1]),
                        d + 2 * (t + v + h)
                    );
                    assert_eq!(t, if k[0] == 44 { x[0] } else { x[2] });
                }
                any += t;
                pops += 1;
            }
            assert!(any > 0);
            count += 1;
        }
        assert_eq!(count, 7);
        println!("{pops} ray checks, 7 supports, 4 distinct squared ratios")
    }
}
fn main() {
    a::run()
}
