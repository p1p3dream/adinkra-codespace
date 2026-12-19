#[allow(dead_code)]
mod test {
    include!("../../p05_117_transverse_restriction_20261212/regular/controls4/gauge.rs");
    pub fn run() {
        let mut counts = [0; 3];
        for u in -2..=2 {
            for v in -2..=2 {
                let p = [[0, u], [v, 0]];
                let q = |i, x| op(p, i, 1, x);
                let project = |x| chir(p, 2, x);
                let unit = project(base(15));
                let top = q(0, unit);
                let minus = q(1, unit);
                let both = q(0, minus);
                for i in 0..16 {
                    for a in 0..4 {
                        assert_eq!(q(a, project(base(i))), project(q(a, base(i))))
                    }
                }
                assert_eq!(
                    rank([unit, top, minus, both].map(|x| x.to_vec()).to_vec()),
                    4
                );
                assert_eq!(q(2, unit), [0; 16]);
                assert_eq!(q(3, unit), [0; 16]);
                assert_eq!(q(0, both), [0; 16]);
                assert_eq!(q(2, both), top.map(|a| -2 * v * a));
                assert_eq!(q(3, both), minus.map(|a| 2 * u * a));
                let r = rank(vec![vec![1, 0], vec![0, -2 * v]]);
                assert_eq!(r, 1 + usize::from(v != 0));
                counts[r] += 1;
            }
        }
        println!("25 transverse points, projection commutes on all 1600 columns, four independent chiral vectors at each, X on height zero diag(1,-2v), ranks {counts:?}");
    }
}
fn main() {
    test::run()
}
