#[allow(dead_code)]
mod calc {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/bridge.rs");
    fn contains(x: W, w: W) -> bool {
        (0..5).all(|j| {
            x[j] >= w[j].abs()
                && w[j].abs() >= if j == 4 { 0 } else { x[j + 1] }
                && (x[j] - w[j]) % 2 == 0
        })
    }
    pub fn run() {
        let wanted = [11, 3, 1, 1, 1];
        let absent = [11, 1, 1, 1, 1];
        let mut faces = C::new();
        let mut s = C::from([([0; 5], 1)]);
        for mask in (0u32..32).filter(|x| x.count_ones() % 2 == 0) {
            let x = std::array::from_fn(|j| 1 - 2 * ((mask >> j) & 1) as i16);
            for (w, n) in s.clone() {
                bump(&mut s, add(x, w), n)
            }
        }
        assert_eq!(s.keys().map(|w| w[0]).max(), Some(8));
        assert_eq!(
            s.iter().filter(|(w, _)| w[0] == 8).collect::<Vec<_>>(),
            vec![(&[8, 0, 0, 0, 0], &1)]
        );
        for sign in [-1, 1] {
            let hi = [3, 3, 1, 1, sign];
            for (&v, &n) in &s {
                let x = add(add(v, hi), D);
                let mut y = x.map(i16::abs);
                let mut mult = n;
                for i in 0..5 {
                    for j in i + 1..5 {
                        if y[i] < y[j] {
                            y.swap(i, j);
                            mult = -mult
                        }
                    }
                }
                if y.windows(2).any(|a| a[0] == a[1]) {
                    continue;
                }
                if x.iter().filter(|&&r| r < 0).count() % 2 != 0 {
                    y[4] *= -1;
                }
                let w = sub(y, D);
                if w[0] >= 11 {
                    bump(&mut faces, w, mult)
                }
            }
        }
        faces.retain(|_, m| *m != 0);
        println!("generic top {faces:?}");
        assert_eq!(faces, C::from([(wanted, 1), ([11, 3, 1, 1, -1], 1)]));
        assert!(!faces.contains_key(&absent));
        let mut prices = vec![];
        for b in (1..=11).step_by(2) {
            for c in (1..=b).step_by(2) {
                let w = [11, b, c, 1, 1];
                if !contains(w, wanted) {
                    continue;
                }
                let size = dim(w, B);
                println!("{w:?}: {size}");
                prices.push((size, w));
                if !contains(w, absent) {
                    assert!(contains(w, [11, b, c, 1, 1]) && w != wanted);
                }
            }
        }
        assert_eq!(prices.len(), 10);
        assert_eq!(prices.iter().min(), Some(&(457600, wanted)));
        assert!(contains(wanted, absent));
        println!(
            "minimum H0 charged by required top = {}",
            prices.iter().min().unwrap().0
        );
    }
}
fn main() {
    calc::run()
}
