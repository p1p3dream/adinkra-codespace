use std::collections::BTreeMap as M;
type W = [i8; 4];
type Ch = M<W, i64>;
fn add(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn wt(i: u8) -> W {
    std::array::from_fn(|j| 2 * ((i >> j) & 1) as i8 - 1)
}
fn main() {
    let mut e = Ch::from([([0; 4], 1)]);
    for i in 0..32 {
        for (v, n) in e.clone() {
            *e.entry(add(v, wt(i))).or_default() += n;
        }
    }
    assert_eq!(e.values().sum::<i64>(), 1 << 32);
    let mut v = vec![[0; 4]; 3];
    for j in 0..4 {
        for t in [-2, 2] {
            let mut s = [0; 4];
            s[j] = t;
            v.push(s)
        }
    }
    let mut a = Ch::new();
    let mut b = Ch::new();
    for i in 0..32 {
        let x = wt(i);
        for (j, &y) in v.iter().enumerate() {
            *a.entry(add(x, y)).or_default() -= 1;
            for &z in &v[..j] {
                *a.entry(add(x, add(y, z))).or_default() += 1;
            }
        }
        for j in 0..=i {
            for k in 0..=j {
                *b.entry(add(x, add(wt(j), wt(k)))).or_default() += 1;
            }
        }
    }
    assert_eq!(a.values().sum::<i64>(), 1408);
    for (&w, &j) in &a {
        *b.get_mut(&w).unwrap() -= j
    }
    for i in 0..32 {
        for &y in &v {
            *b.get_mut(&add(wt(i), y)).unwrap() -= 1
        }
    }
    assert_eq!(b.values().sum::<i64>(), 4224);
    let mut z = vec![];
    for (&w, &m) in &a {
        if m == 0 {
            continue;
        }
        for &y in e.keys() {
            let k = add(w, y);
            if k[0] >= 9 && k[0] <= 16 && k[3] >= 0 && k.windows(2).all(|t| t[0] >= t[1]) {
                z.push(k)
            }
        }
    }
    z.sort();
    z.dedup();
    let dim = |f: &Ch, k: W| {
        f.iter()
            .map(|(&w, &n)| {
                n * e
                    .get(&std::array::from_fn(|j| k[j] - w[j]))
                    .copied()
                    .unwrap_or(0)
            })
            .sum::<i64>()
    };
    let mut q = z
        .into_iter()
        .map(|k| (dim(&a, k), dim(&b, k), k))
        .collect::<Vec<_>>();
    q.sort();
    println!("{} positions", q.len());
    for (u, v, k) in q {
        println!("{u} {v} {} {} {} {}", k[0], k[1], k[2], k[3])
    }
}
