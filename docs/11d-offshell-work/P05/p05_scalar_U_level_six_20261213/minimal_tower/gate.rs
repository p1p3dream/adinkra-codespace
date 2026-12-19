#[allow(dead_code)]
mod check {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/bridge.rs");
    pub fn run() {
        let mut c = C::new();
        bump(&mut c, [0; 5], 1);
        for m in (0u32..32).filter(|x| x.count_ones() % 2 == 0) {
            let w = std::array::from_fn(|i| 2 * ((m >> i) & 1) as i16 - 1);
            for (v, n) in c.clone() {
                bump(&mut c, add(w, v), n)
            }
        }
        // 1 + (16+16*) tensor 10 = 1+32+288
        let mut n = C::new();
        bump(&mut n, [0; 5], 1);
        for a in 0..5 {
            for sg in [-2, 2] {
                for i in 0u32..32 {
                    let mut v: W = std::array::from_fn(|j| 1 - 2 * ((i >> j) & 1) as i16);
                    v[a] += sg;
                    bump(&mut n, v, 1);
                }
            }
        }
        let mut h = C::new();
        for (v, m) in n {
            for (&a, &k) in &c {
                bump(&mut h, add(v, a), k * m)
            }
        }
        // B Weyl denominator
        for i in 0..5 {
            for j in i..5 {
                for k in if i == j { vec![0] } else { vec![-2, 2] } {
                    let mut w = [0; 5];
                    w[i] = -2;
                    if i != j {
                        w[j] = k
                    }
                    for (v, m) in h.clone() {
                        bump(&mut h, add(v, w), -m)
                    }
                    h.retain(|_, s| *s != 0);
                }
            }
        }
        h.retain(|w, _| w[4] >= 0 && w.windows(2).all(|x| x[0] >= x[1]));
        for (w, x) in [
            ([2, 2, 0, 0, 0], 1),
            ([2, 2, 2, 0, 0], -1),
            ([4, 0, 0, 0, 0], -1),
            ([3, 1, 1, 1, 1], -1),
        ] {
            bump(&mut h, w, x)
        }
        h.retain(|_, m| *m != 0);
        assert!(h.values().all(|&m| m > 0));
        assert_eq!(
            h.iter().map(|(&a, &k)| dim(a, B) * k).sum::<i64>(),
            65536 * 321 - 495
        );
        for (&w, &k) in &h {
            println!("{w:?} x{k} dim {}", dim(w, B));
        }
    }
}
fn main() {
    check::run()
}
