mod check {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut uncut: Set<_> = include_str!("ten_corner_check.log")
            .lines()
            .filter(|x| x.starts_with("pending "))
            .map(|l| nums(l))
            .collect();
        assert_eq!(uncut.len(), 141);
        let mut n = 0;
        for l in include_str!("ten_tilt.log").lines().take(141) {
            let ids = nums(l.split_once(']').unwrap().0);
            assert!(uncut.remove(&ids));
            if l.starts_with("pending ") {
                continue;
            }
            let mut nr = 0;
            let s = include_str!("ten_seven_rank.log")
                .lines()
                .find(|l| l.starts_with(&format!("list {ids:?} ")))
                .unwrap();
            let rays = nums(s.split_once(']').unwrap().1);
            assert_eq!(rays.len() % 7, 0);
            for x in rays.chunks(7) {
                let at = |w: W| {
                    a.rows.get(&w).map_or(0, |c| {
                        ids.iter()
                            .zip(x)
                            .map(|(&j, &z)| c[j as usize] * z)
                            .sum::<i64>()
                    })
                };
                let p = at([9, 7, 7, 3, 1]);
                assert!(p >= x[if ids[0] == 77 { 3 } else { 0 }]);
                let raw = at([8, 8, 6, 2, 0]) + at([8, 8, 6, 4, 0]) - 2 * p;
                let bound = if ids[0] == 77 {
                    let d = at([15, 1, 1, 1, 1]);
                    assert_eq!(d, x[0]);
                    let v = at([14, 2, 0, 0, 0]);
                    let g = at([14, 2, 2, 0, 0]);
                    assert_eq!(v + g, 2 * d);
                    assert_eq!(at([14, 0, 0, 0, 0]), g);
                    assert_eq!(at([14, 2, 2, 2, 2]), d);
                    for &w in a.rows.keys() {
                        if w[0] >= 14 && at(w) != 0 {
                            assert!(w == [15, 1, 1, 1, 1] || w[0] == 14 && w[1] <= 2);
                        }
                    }
                    v - x[1]
                } else {
                    assert_eq!(ids[0], 30);
                    -x[5]
                };
                assert!(raw <= bound);
                nr += 1;
            }
            assert!(nr > 0);
            n += 1;
            println!("pass {ids:?} rays={nr}");
        }
        assert_eq!(n, 3);
        assert!(uncut.is_empty());
        println!("3 independent pair checks, 138 pending");
    }
}
fn main() {
    check::run()
}
