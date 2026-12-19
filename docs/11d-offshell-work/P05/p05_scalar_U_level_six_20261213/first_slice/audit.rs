use std::collections::BTreeMap;
type W = [i32; 5];
fn sign(v: u32) -> i64 {
    if v.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn basis() -> BTreeMap<W, i64> {
    let spin: Vec<W> = (0u32..32)
        .filter(|&i| sign(i) < 0)
        .map(|v| std::array::from_fn(|j| 1 - 2 * ((v >> j) & 1) as i32))
        .collect();
    let mut weights = BTreeMap::new();
    for b in 0..65536 {
        let mut w = [0; 5];
        for j in 0..16 {
            if b & (1 << j) != 0 {
                for k in 0..5 {
                    w[k] += spin[j][k]
                }
            }
        }
        *weights.entry(w).or_default() += 1;
    }
    assert_eq!(weights.values().sum::<i64>(), 65536);
    for w in weights.keys() {
        assert!(w.iter().all(|a| a.abs() <= 8));
    }
    weights
}
fn dim(x: W) -> i128 {
    let f = |w: W| {
        let mut p = 1i128;
        for i in 0..5 {
            for j in 0..i {
                p *= i128::from(w[j] * w[j] - w[i] * w[i]);
            }
        }
        p
    };
    let d = [8, 6, 4, 2, 0];
    let a = f(std::array::from_fn(|i| x[i] + d[i]));
    assert_eq!(a % f(d), 0);
    a / f(d)
}
fn price(a: W) -> i128 {
    (0..32)
        .filter_map(|b| {
            let w: W = std::array::from_fn(|i| a[i] + 2 * ((b >> i) & 1));
            if w.windows(2).any(|x| x[0] < x[1]) {
                return None;
            }
            Some(dim(w) * if w[4] > 0 { 2 } else { 1 })
        })
        .min()
        .unwrap()
}
fn coefficient(s: &BTreeMap<W, i64>, mu: W, lambda: W) -> (i64, i64) {
    let mut ans = 0;
    let mut discarded = 0;
    for mut j in 0..120 {
        let mut perm = [0, 1, 2, 3, 4];
        let mut parity = 1;
        for i in 0..5 {
            let k = i + j % (5 - i);
            j /= 5 - i;
            perm.swap(i, k);
            if i != k {
                parity *= -1
            }
        }
        for signs in (0u32..32).filter(|&m| sign(m) == 1) {
            let base: W = std::array::from_fn(|k| {
                (1 - 2 * ((signs >> k) & 1) as i32) * (mu[perm[k]] + 8 - 2 * perm[k] as i32)
            });
            for short in 0u32..32 {
                let u: W = std::array::from_fn(|k| {
                    lambda[k] + 9 - 2 * k as i32 - base[k] - (1 - 2 * ((short >> k) & 1) as i32)
                });
                let term = parity * sign(short) * s.get(&u).copied().unwrap_or(0);
                ans += term;
                if perm[0] != 0 || signs & 1 != 0 {
                    discarded += term.abs()
                }
            }
        }
    }
    (ans, discarded)
}
fn main() {
    let s = basis();
    for (n, row) in [
        (0, [6, 2, 0, 0, 0]),
        (1, [5, 1, 1, 1, 1]),
        (2, [8, 0, 0, 0, 0]),
        (3, [8, 0, 0, 0, 0]),
    ] {
        let mut z = 0;
        let mut u = 0;
        let p = n % 2;
        for tail in if p == 0 { vec![0] } else { vec![-1, 1] } {
            let (x, y) = coefficient(&s, [n, p, p, p, tail], row);
            z += x;
            u += y
        }
        println!(
            "n={n} row={row:?} price={} coefficient={z} off-first absolute={u}",
            price(row)
        );
        assert_eq!(z, -1);
        assert!(price(row) > 583);
        if n >= 2 {
            assert_eq!(u, 0);
            assert!(row[0] + 9 > 6 + p + 8 + 1)
        }
    }
}
