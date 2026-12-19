mod proof {
    include!("ten_sparse.rs");
    type B = [i64; 4];
    fn spin(t: B) -> Set<B> {
        (0..16)
            .map(|k| std::array::from_fn(|i| if k >> i & 1 == 0 { t[i] + 1 } else { t[i] - 1 }))
            .filter(|w: &B| w[3] >= 0 && w.windows(2).all(|v| v[0] >= v[1]))
            .collect()
    }
    fn d4(t: B) -> Vec<B> {
        let [a, b, c, d] = t;
        let mut v = vec![];
        for i in (b..=a).step_by(2) {
            for j in (c..=b).step_by(2) {
                for k in (d..=c).step_by(2) {
                    for l in (-d..=d).step_by(2) {
                        v.push([i, j, k, l])
                    }
                }
            }
        }
        v
    }
    fn rho(t: B) -> [i128; 4] {
        std::array::from_fn(|i| i128::from(t[i]) + 6 - 2 * i as i128)
    }
    fn pf(t: B) -> i128 {
        rho(t).iter().product()
    }
    fn dim(t: B) -> i128 {
        let prod = |x: [i128; 4]| {
            let mut y = 1;
            for i in 0..4 {
                for j in 0..i {
                    y *= x[j] * x[j] - x[i] * x[i]
                }
            }
            y
        };
        let a = prod(rho(t));
        let b = prod(rho([0; 4]));
        assert_eq!(a % b, 0);
        a / b
    }
    pub fn run() {
        let mut top = Set::new();
        let a = data();
        let mut loops = 0;
        let mut rows = 0;
        let mut mut_sign = 0;
        // Include all possible B4 tails in the character bank, not just the surviving top types.
        for w in a.rows.keys() {
            top.insert(<B>::try_from(&w[1..]).unwrap());
        }
        for t in &top {
            let t = *t;
            let hi = t.map(|n| n + 1);
            let mut lhs = M::new();
            let mut rhs = M::new();
            let mut raw = M::new();
            let mut mutant = M::new();
            for u in d4(t) {
                for k in 0usize..16 {
                    let v: B =
                        std::array::from_fn(|i| if k >> i & 1 == 0 { u[i] + 1 } else { u[i] - 1 });
                    if v[0] >= v[1] && v[1] >= v[2] && v[2] >= v[3].abs() {
                        *lhs.entry(v).or_insert(0i128) +=
                            if k.count_ones() % 2 == 0 { 1 } else { -1 };
                        *raw.entry(v).or_insert(0usize) += 1;
                    }
                }
            }
            let mut on = 0;
            for g in spin(t) {
                let odd = (0..4).filter(|&i| g[i] < t[i]).count() % 2 != 0;
                let mut norm = 0;
                let mut vol = 0;
                for mu in d4(g) {
                    let x = pf(mu);
                    let d = dim(mu);
                    norm += 9 * x * x * d;
                    vol += d;
                    *rhs.entry(mu).or_insert(0i128) += if odd { -x } else { x };
                    *mutant.entry(mu).or_insert(0i128) += x;
                    *raw.get_mut(&mu).unwrap() -= 1;
                }
                assert!(norm <= 9 * vol * pf(hi) * pf(hi));
                assert_eq!(norm > 0, g[3] > 0);
                if norm > 0 {
                    loops += 1;
                    on += 1;
                    if g == [3, 1, 1, 1] {
                        let den = pf(hi).pow(2);
                        let (n, d) = match t {
                            [2, 0, 0, 0] => (9856, 9),
                            [2, 2, 0, 0] => (35200, 63),
                            [4, 0, 0, 0] => (8064, 11),
                            _ => (norm, den),
                        };
                        assert_eq!(norm * d, n * den);
                        println!("J feeder {t:?}, norm numerator {norm} denominator {den}");
                    }
                }
            }
            assert!(raw.values().all(|&x| x == 0));
            assert_eq!(
                lhs.keys().collect::<Vec<_>>(),
                rhs.keys().collect::<Vec<_>>()
            );
            for (&u, &x) in &lhs {
                let mut last = hi;
                last[3] *= -1;
                assert_eq!(x, i128::from(u == hi) - i128::from(u == last));
                assert_eq!(rhs[&u], pf(hi) * x);
                rows += 1;
            }
            if on > 1 {
                assert_ne!(mutant, rhs);
                mut_sign += 1;
            }
        }
        println!("{} distinct tails; {rows} signed/ordinary D4 rows; {loops} positive loops; {mut_sign} unsigned mutations rejected",top.len());
    }
}
fn main() {
    proof::run()
}
