use std::collections::BTreeMap as M;
type W = [i32; 4];
type Ch = M<W, i64>;
const R: W = [7, 5, 3, 1];
fn add(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] + y[i])
}
fn sub(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] - y[i])
}
fn dom(x: W) -> bool {
    x[3] >= 0 && (0..3).all(|i| x[i] >= x[i + 1])
}
fn s(i: usize) -> W {
    std::array::from_fn(|j| 2 * ((i >> j) & 1) as i32 - 1)
}
fn put(x: &mut Ch, w: W, n: i64) {
    *x.entry(w).or_default() += n
}
fn fold(z: &mut Ch, w: W, mut n: i64) {
    let mut w = add(w, R);
    for i in 0..4 {
        if w[i] == 0 {
            return;
        }
        if w[i] < 0 {
            n = -n;
            w[i] *= -1
        }
        for j in 0..i {
            if w[j] == w[i] {
                return;
            }
            if w[j] < w[i] {
                n = -n
            }
        }
    }
    w.sort();
    w.reverse();
    put(z, sub(w, R), n)
}
fn alt(mut z: Ch) -> Ch {
    for i in 0..4 {
        for j in i..4 {
            for b in [-2, 2] {
                if i == j && b < 0 {
                    continue;
                }
                let mut a = [0; 4];
                a[j] = b;
                a[i] = 2;
                for (w, n) in z.clone() {
                    if n != 0 {
                        put(&mut z, sub(w, a), -n)
                    }
                }
                z.retain(|_, n| *n != 0)
            }
        }
    }
    z.retain(|&w, _| dom(w));
    z
}
fn tensor(a: &Ch, b: &Ch) -> Ch {
    let mut c = Ch::new();
    for (&x, &n) in a {
        for (&y, &m) in b {
            fold(&mut c, add(x, y), n * m)
        }
    }
    c.retain(|_, m| *m != 0);
    c
}
fn dot(a: &Ch, b: &Ch) -> i64 {
    a.iter()
        .map(|(w, n)| n * b.get(w).copied().unwrap_or_default())
        .sum()
}
fn branch(h: [i32; 5], r: usize, sv: &[Ch]) -> Ch {
    let w: [i32; 5] = std::array::from_fn(|j| h[j] + 9 - 2 * j as i32);
    let mut c = Ch::new();
    for i in 0..5 {
        let d = w[0] - w[i];
        assert_eq!(d % 2, 0);
        let d = (d / 2) as usize;
        if d > r {
            continue;
        }
        let z: W = std::array::from_fn(|j| w[j + (j >= i) as usize] - R[j]);
        for (&v, &m) in &sv[r - d] {
            fold(&mut c, add(z, v), if i % 2 == 0 { m } else { -m })
        }
    }
    c.retain(|_, m| *m != 0);
    assert!(c.values().all(|&m| m > 0));
    c
}
fn main() {
    let one = Ch::from([([0; 4], 1)]);
    let mut f = Ch::from([([0, 0, 0, -4], 1)]);
    for i in 8..16 {
        for (w, n) in f.clone() {
            put(&mut f, add(w, s(i)), n)
        }
    }
    let mut v = vec![[0; 4]];
    for j in 0..4 {
        for t in [-2, 2] {
            let mut a = [0; 4];
            a[j] = t;
            v.push(a)
        }
    }
    let mut sv = vec![Ch::new(); 5];
    sv[0] = one.clone();
    for u in v {
        for k in 1..=4 {
            for (w, n) in sv[k - 1].clone() {
                put(&mut sv[k], add(w, u), n)
            }
        }
    }
    let mut z = vec![Ch::new(); 17];
    z[0] = one.clone();
    for i in 0..16 {
        for k in (1..=i + 1).rev() {
            for (w, n) in z[k - 1].clone() {
                put(&mut z[k], add(w, s(i)), n)
            }
        }
    }
    let z: Vec<_> = z.into_iter().map(alt).collect();
    let mut tot = 0;
    for r in 0..=3 {
        let mut a = Ch::new();
        if r < 3 {
            a = tensor(&branch([3, 3, 1, 1, 1], r + 1, &sv), &f);
            let old = tensor(&branch([2, 2, 0, 0, 0], r + 1, &sv), &f);
            for (w, n) in old {
                put(&mut a, w, -n)
            }
        }
        let b = tensor(&branch([3; 5], r, &sv), &f);
        let mut miss = 0;
        for (w, n) in b {
            let q = a.get(&w).copied().unwrap_or_default();
            let mut k = vec![];
            for (i, s) in z.iter().enumerate() {
                if s.contains_key(&w) {
                    k.push(i);
                    miss += (n - q).max(0) * s[&w]
                }
            }
            if !k.is_empty() && q < n {
                println!("r{r} {w:?} {q}->{n} k {k:?}")
            }
        }
        println!("r{r} miss {miss}");
        tot += miss
    }
    println!("total missed at least {tot}");
    let c = [4, 4, 2, 2, 2];
    let counts: Vec<i64> = (0..=20)
        .map(|t| {
            (0..=4)
                .filter(|&r| t >= r && t - r <= 16)
                .map(|r| dot(&z[t - r], &tensor(&branch(c, r, &sv), &f)))
                .sum()
        })
        .collect();
    println!("17160 {counts:?}");
}
