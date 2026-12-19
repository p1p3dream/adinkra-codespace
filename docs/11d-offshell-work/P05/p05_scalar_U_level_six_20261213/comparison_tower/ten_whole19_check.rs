mod check {
    include!("ten_sparse.rs");
    // Independent package dimensions by restriction to B4 and the B4 Weyl formula.
    fn size(w: W) -> i128 {
        let mut total = 0;
        for i in (w[1]..=w[0]).step_by(2) {
            for j in (w[2]..=w[1]).step_by(2) {
                for k in (w[3]..=w[2]).step_by(2) {
                    for l in (w[4]..=w[3]).step_by(2) {
                        let v = [i, j, k, l];
                        let mut det = 1;
                        let mut base = 1;
                        for a in 0..4 {
                            let b = (7 - 2 * a) as i128;
                            let c = b + v[a] as i128;
                            det *= c;
                            base *= b;
                            for d in 0..a {
                                let e = (7 - 2 * d) as i128;
                                let f = e + v[d] as i128;
                                det *= f * f - c * c;
                                base *= e * e - b * b;
                            }
                        }
                        assert_eq!(det % base, 0);
                        total += det / base;
                    }
                }
            }
        }
        total * if w[4] == 0 { 1 } else { 2 }
    }
    pub fn run() {
        let a = data();
        let mut lower = M::new();
        for s in include_str!("ten_whole19.log")
            .lines()
            .filter(|s| s.starts_with("need "))
        {
            let t = nums(s);
            assert!(lower.insert(label(&t), t[5]).is_none());
        }
        let mut prices = M::new();
        for s in include_str!("ten_whole19_dual.log")
            .lines()
            .filter(|s| s.starts_with("dual "))
        {
            let t = nums(s);
            assert!(t[5] > 0);
            assert!(prices.insert(label(&t), t[5] as i128).is_none());
        }
        let mut sum = 0;
        for (w, &n) in &prices {
            sum += n * (lower.get(w).copied().unwrap_or(0) as i128);
        }
        let mut cost = 0;
        let mut keys = vec![];
        for (i, &w) in a.keys.iter().enumerate() {
            let [n, x, y, z, r] = w;
            let top = n == 11
                && [3, 1, 1, 1].iter().zip([x, y, z, r]).all(|(&a, b)| a >= b)
                && x >= 1
                && y == 1
                && z == 1
                && r == 1;
            let l = n == 10
                && ((x <= 4 && y == 0 && z == 0 && r == 0)
                    || (x == 2 && y == 2 && z <= 2 && r == 0));
            let c = size(w);
            let d = prices
                .iter()
                .map(|(u, &k)| k * a.rows[u][i] as i128)
                .sum::<i128>();
            assert!(d <= 100 * c);
            if top || l {
                keys.push(i);
                sum += 100 * c - d;
                cost += c;
            }
        }
        assert_eq!(keys, [148, 149, 150, 151, 153, 162, 163]);
        assert_eq!(cost, 486267);
        assert_eq!(sum, 70173042);
        println!(
            "{} weights checked on {N} columns; keys {keys:?}; 100 D >= {sum}",
            prices.len()
        );
    }
}
fn main() {
    check::run()
}
