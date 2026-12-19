#[allow(dead_code)]
mod hi {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/bridge.rs");
    pub fn run() {
        let mut ch = C::new();
        bump(&mut ch, [0; 5], 1);
        for mask in (0u32..32).filter(|i| i.count_ones() % 2 == 0) {
            let w = std::array::from_fn(|i| 2 * ((mask >> i) & 1) as i16 - 1);
            for (v, k) in ch.clone() {
                bump(&mut ch, add(w, v), k)
            }
        }
        for j in 0..5 {
            let src = std::mem::take(&mut ch);
            for (v, n) in src {
                for sign in [-1, 1] {
                    let mut w = v;
                    w[j] += sign;
                    bump(&mut ch, w, n * sign as i64)
                }
            }
            ch.retain(|_, n| *n != 0);
        }
        for n in 0i16..=21 {
            let p = n % 2;
            let mut a = C::new();
            for last in -p..=p {
                if last.abs() != p {
                    continue;
                }
                let w = add([n, p, p, p, last], D);
                for (&v, &m) in &ch {
                    if let Some((b, sign)) = fold(add(w, v)) {
                        bump(&mut a, b, sign * m)
                    }
                }
            }
            a.retain(|_, n| *n != 0);
            let top: Vec<_> = a.iter().rev().filter(|(_, m)| **m < 0).take(4).collect();
            println!("n={n}: {top:?}");
        }
    }
}
fn main() {
    hi::run()
}
