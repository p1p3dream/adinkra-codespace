// Independent trace: read the Weyl numerator directly. No tensor decomposition of F.
use std::collections::BTreeMap;
type W = [i32; 5];
type R = BTreeMap<W, i64>;
fn plus(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn main() {
    // All 32 letters: weighted total degree on the first half only.
    let mut f = BTreeMap::from([([0; 5], (1i64, -8i64))]);
    for s in 0..32u32 {
        let w = std::array::from_fn(|i| 2 * ((s >> i) & 1) as i32 - 1);
        for (u, (n, q)) in f.clone() {
            let a = f.entry(plus(u, w)).or_default();
            a.0 += n;
            a.1 += q + if s.count_ones() % 2 == 0 { n } else { 0 };
        }
    }
    assert_eq!(f.values().map(|u| u.0).sum::<i64>(), 1i64 << 32);
    let ch: R = f.iter().map(|(&k, &v)| (k, v.1)).collect();
    let rho = [8, 6, 4, 2, 0];
    let mut val = [0; 6];
    let mut count = 0;
    fn perm(a: &mut W, i: usize, s: i64, cb: &mut impl FnMut(W, i64)) {
        if i == 5 {
            cb(*a, s);
            return;
        }
        for j in i..5 {
            a.swap(i, j);
            perm(a, i + 1, if i == j { s } else { -s }, cb);
            a.swap(i, j);
        }
    }
    perm(&mut rho.clone(), 0, 1, &mut |w, s| {
        for m in 0..32u32 {
            if m.count_ones() % 2 != 0 {
                continue;
            }
            count += 1;
            for j in 0..6 {
                let a = std::array::from_fn(|i| {
                    rho[i] + if i < j { 3 } else { 1 } - w[i] * (1 - 2 * ((m >> i) & 1) as i32)
                });
                val[j] += s * ch.get(&a).copied().unwrap_or(0);
            }
        }
    });
    assert_eq!(count, 1920);
    assert_eq!(val, [3, 2, -9, 5, -1, -13]);
    let q = (0..6)
        .map(|j| val[j] * (11 - 2 * j as i64) * if j % 2 == 0 { 1 } else { -1 })
        .sum::<i64>();
    assert_eq!(q, -63);
    println!("D5 numerator: {count} Weyl terms, opposite sign {val:?}; {q}/11");

    let rho = [9, 7, 5, 3, 1];
    let cases = [
        ([0; 5], 18),
        ([1; 5], 18),
        ([2, 0, 0, 0, 0], 1),
        ([3, 1, 1, 1, 1], 2),
        ([2, 2, 0, 0, 0], 0),
        ([2, 2, 2, 0, 0], 18),
        ([2, 2, 2, 2, 0], 18),
        ([2; 5], 1),
    ];
    for (w, n) in cases {
        let mut z = 0;
        let mut count = 0;
        perm(&mut rho.clone(), 0, 1, &mut |x, sg| {
            for i in 0..32u32 {
                count += 1;
                let v =
                    std::array::from_fn(|j| w[j] + rho[j] - x[j] * (1 - 2 * ((i >> j) & 1) as i32));
                z += sg
                    * (if i.count_ones() % 2 == 0 { 1 } else { -1 })
                    * f.get(&v).copied().unwrap_or_default().0;
            }
        });
        assert_eq!(count, 3840);
        assert_eq!(z, n);
        println!("B5 {w:?} {z}");
    }
}
