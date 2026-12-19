// Doubled coordinates. Certify the two finite A1^5 expansions by reconstruction.
use std::collections::BTreeMap;
type W = [i32; 5];
type Poly = BTreeMap<W, i64>;
fn add(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn main() {
    let mut f = [Poly::new(), Poly::new()];
    for mask in 0..65536u32 {
        let mut w = [0; 5];
        for j in 0..16 {
            if mask >> j & 1 == 0 {
                continue;
            }
            let mut v = [1; 5];
            for i in 0..4 {
                if j >> i & 1 != 0 {
                    v[i] = -1;
                    v[4] *= -1
                }
            }
            w = add(w, v)
        }
        *f[(mask.count_ones() % 2) as usize].entry(w).or_default() += 1
    }
    for q in 0..=1usize {
        let table = &f[q];
        assert_eq!(table.values().sum::<i64>(), 32768);
        let mut recon = Poly::new();
        let mut total = 0;
        let mut count = 0;
        for n in 0..5i32.pow(5) {
            let w: W = std::array::from_fn(|i| 2 * (n / 5i32.pow(i as u32) % 5));
            let mut c = 0;
            for mask in 0..32u32 {
                let b = std::array::from_fn(|i| {
                    q as i32 + (4 - 2 * q as i32) * ((mask >> i) & 1) as i32
                });
                c += (-1i64).pow(mask.count_ones()) * table.get(&add(w, b)).copied().unwrap_or(0)
            }
            assert!(c >= 0);
            if c == 0 {
                continue;
            }
            if w.windows(2).all(|v| v[0] <= v[1]) {
                println!("q{q} {w:?} {c}")
            }
            let mut sub = Poly::from([([0; 5], c)]);
            for i in 0..5 {
                let old = std::mem::take(&mut sub);
                for (mut u, a) in old {
                    for j in (0..=w[i]).step_by(2) {
                        for s in if q == 1 { vec![-1, 1] } else { vec![0] } {
                            u[i] = 2 * j - w[i] + s;
                            *sub.entry(u).or_default() += a
                        }
                    }
                }
            }
            total += sub.values().sum::<i64>();
            count += 1;
            for (v, a) in sub {
                *recon.entry(v).or_default() += a
            }
        }
        assert_eq!(&recon, table);
        println!(
            "q{q} highest={count} dimension={} weight keys={} reconstruction exact",
            total / (1 << (5 * q)),
            recon.len()
        );
    }
}
