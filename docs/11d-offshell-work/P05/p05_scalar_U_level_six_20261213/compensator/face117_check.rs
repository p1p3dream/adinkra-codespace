#[allow(dead_code)]
mod audit {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/audit.rs");
    pub fn run() {
        let mut rows = 0;
        let mut min = i64::MAX;
        for u in [3, 5, 7, 9, 11] {
            for v in [1, 3] {
                let x = [11, u, v, 1, 1];
                let mut c = C::new();
                lower(0, &mut [0; 5], x, &mut c, -1);
                assert!(c.values().all(|&z| z == 1));
                assert!(c.contains_key(&[11, 3, 1, 1, 1]) && c.contains_key(&[11, 3, 1, 1, -1]));
                let y = c
                    .keys()
                    .filter(|z| z[0] == 11 && z[4] > 0 && z[1..] != [3, 1, 1, 1])
                    .next()
                    .unwrap();
                let price = c.keys().copied().map(dim).sum::<i64>();
                assert!(include_str!("face117.log")
                    .lines()
                    .any(|s| s == format!("{x:?}: {price}")));
                println!("D5 sum {x:?} {price} absent companion {y:?}");
                min = min.min(price);
                rows += 1;
            }
        }
        assert_eq!((rows, min), (10, 457600));
        println!("all {rows} sums checked, minimum {min}");
    }
}
fn main() {
    audit::run()
}
