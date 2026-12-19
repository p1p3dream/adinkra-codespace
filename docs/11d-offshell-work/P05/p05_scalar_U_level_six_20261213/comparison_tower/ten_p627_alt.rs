// Independent trace: read the Weyl numerator directly. No tensor decomposition of F.
use std::collections::BTreeMap;
type W = [i32; 5];
type R = BTreeMap<W, i64>;
fn plus(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn main() {
    let v: Vec<W> = (0..10)
        .map(|i| {
            std::array::from_fn(|j| {
                if i == 2 * j {
                    2
                } else if i == 2 * j + 1 {
                    -2
                } else {
                    0
                }
            })
        })
        .collect();
    for d in [627, 647] {
        let mut x = R::new();
        if d == 627 {
            x.insert([0; 5], 2);
        } else {
            for i in 0..32usize {
                x.insert(std::array::from_fn(|j| 1 - 2 * ((i >> j & 1) as i32)), 1);
            }
        }
        for (i, &a) in v.iter().enumerate() {
            *x.entry(a).or_default() += if d == 627 { 2 } else { 1 };
            for (j, &b) in v[..=i].iter().enumerate() {
                *x.entry(plus(a, b)).or_default() += 3;
                for &c in &v[..=j] {
                    *x.entry(plus(plus(a, b), c)).or_default() += 2;
                }
            }
        }
        assert_eq!(x.values().sum::<i64>(), d);
        let mut f = BTreeMap::from([([0; 5], (1i64, -8i64))]);
        for s in 0..32u32 {
            if s.count_ones() % 2 != 0 {
                continue;
            }
            let w = std::array::from_fn(|i| 2 * ((s >> i) & 1) as i32 - 1);
            for (u, (n, q)) in f.clone() {
                let a = f.entry(plus(u, w)).or_default();
                a.0 += n;
                a.1 += q + n;
            }
        }
        let mut ch = R::new();
        for (&u, &(_, q)) in &f {
            for (&w, &n) in &x {
                *ch.entry(plus(u, w)).or_default() += n * q;
            }
        }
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
        let q = (0..6)
            .map(|j| val[j] * (11 - 2 * j as i64) * if j % 2 == 0 { 1 } else { -1 })
            .sum::<i64>();
        println!("{d} D5 numerator: {count} Weyl terms, opposite sign {val:?}; {q}/11");
    }
}
