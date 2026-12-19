// Positive first-coordinate slice of the 32: the transverse Spin(9) spinor.
use std::collections::BTreeMap;
type W = [i16; 4];
type M = BTreeMap<W, i64>;
fn mult(c: &M, w: W) -> i64 {
    let rho = [7, 5, 3, 1];
    let mut out = 0;
    for i in 0..4 {
        for j in 0..4 {
            for k in 0..4 {
                for l in 0..4 {
                    let a = [i, j, k, l];
                    if (0..4).any(|r| a[..r].contains(&a[r])) {
                        continue;
                    }
                    let mut s = 1;
                    for p in 0..4 {
                        for q in 0..p {
                            if a[p] < a[q] {
                                s *= -1
                            }
                        }
                    }
                    for b in 0u32..16 {
                        let v = std::array::from_fn(|j| {
                            w[j] + rho[j] - rho[a[j]] * (1 - 2 * ((b >> j) & 1) as i16)
                        });
                        out += s * (-1i64).pow(b.count_ones()) * c.get(&v).copied().unwrap_or(0);
                    }
                }
            }
        }
    }
    out
}
fn main() {
    let mut e = vec![M::new(); 17];
    e[0].insert([0; 4], 1);
    for i in 0..16 {
        for k in (0..=i).rev() {
            for (w, n) in e[k].clone() {
                let v = std::array::from_fn(|j| w[j] + 1 - 2 * ((i >> j) & 1) as i16);
                *e[k + 1].entry(v).or_default() += n;
            }
        }
    }
    let mut choose = 1;
    for k in 0..=16 {
        assert_eq!(e[k].values().sum::<i64>(), choose);
        assert_eq!(e[k], e[16 - k]);
        choose = choose * (16 - k as i64) / (k as i64 + 1);
        let x = [
            [0; 4],
            [1; 4],
            [2, 2, 0, 0],
            [2, 0, 0, 0],
            [3, 1, 1, 1],
            [3, 3, 1, 1],
        ]
        .map(|w| mult(&e[k], w));
        println!("degree {k}: 1 16 36 9 128 432 -> {x:?}");
    }
}
