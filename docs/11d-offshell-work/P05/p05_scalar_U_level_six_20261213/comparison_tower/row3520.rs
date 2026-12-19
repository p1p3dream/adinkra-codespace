use std::collections::BTreeMap;
type W = [i32; 5];
type K = [u8; 5];
fn wt(k: K) -> W {
    std::array::from_fn(|j| k.iter().map(|s| if s >> j & 1 == 1 { 1 } else { -1 }).sum())
}
fn sg(m: u8) -> i128 {
    if m.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn gcd(mut x: i128, mut y: i128) -> i128 {
    while y != 0 {
        (x, y) = (y, x % y)
    }
    x.abs()
}
fn reduce(t: &[Vec<i128>], v: &mut [i128]) {
    for i in 0..v.len() {
        if v[i] == 0 {
            continue;
        }
        if t[i].is_empty() {
            return;
        }
        let a = t[i][i];
        let b = v[i];
        for j in i..v.len() {
            v[j] = v[j] * a - b * t[i][j];
        }
        let g = v.iter().fold(0, |s, &x| gcd(s, x));
        if g > 1 {
            for x in v.iter_mut() {
                *x /= g;
            }
        }
    }
}
fn main() {
    let w = [3, 3, 3, 1, 1];
    let mut lookup = BTreeMap::new();
    let mut hi = vec![];
    let roots: [W; 5] = std::array::from_fn(|j| {
        std::array::from_fn(|i| {
            w[i] + if j == i {
                2
            } else if j + 1 == i {
                -2
            } else {
                0
            }
        })
    });
    for a in 0..32 {
        for b in 0..32 {
            for c in 0..=b {
                for d in 0..=c {
                    for e in 0..=d {
                        let k = [a, e, d, c, b];
                        let h = wt(k);
                        if h == w {
                            lookup.insert(k, lookup.len());
                        } else if let Some(i) = roots.iter().position(|r| *r == h) {
                            hi.push((i, k));
                        }
                    }
                }
            }
        }
    }
    let n = lookup.len();
    let mut t = vec![vec![]; n];
    println!("weight {w:?}: {n} monomials, {} higher words", hi.len());
    let mut push = |mut v: Vec<i128>| {
        reduce(&t, &mut v);
        if let Some(i) = v.iter().position(|&x| x != 0) {
            t[i] = v;
        }
    };
    for (i, k) in hi {
        let mut v = vec![0; n];
        for j in 0..5 {
            let y = k[j];
            if (y >> i) & 3 != 1 {
                continue;
            }
            let mut x = k;
            x[j] = if i == 4 { y - 16 } else { y + (1 << i) };
            x[1..].sort();
            v[lookup[&x]] += 1;
        }
        push(v);
    }
    // The 11 quadratic relation tensors gamma(v) C^-1.
    let mut num = 0;
    for i in 0..11 {
        let mut q = vec![];
        for r in 0u8..32 {
            let s = 31 - r;
            let (u, f) = if i == 10 {
                (s, sg(s))
            } else {
                let b = 1 << (i % 5);
                if (s & b == 0) != (i < 5) {
                    continue;
                }
                (s ^ b, sg(s & (b - 1)))
            };
            q.push((r, u, f * sg(r & 21)));
        }
        for &(r, u, f) in &q {
            assert!(q.contains(&(u, r, f)));
        }
        for a in 0..32 {
            for b in 0..32 {
                for c in 0..=b {
                    if wt([a, b, c, q[0].0, q[0].1]) != w {
                        continue;
                    }
                    let mut v = vec![0; n];
                    for &(r, u, f) in &q {
                        let mut k = [a, b, c, r, u];
                        k[1..].sort();
                        v[lookup[&k]] += f;
                    }
                    push(v);
                    num += 1;
                }
            }
        }
    }
    let pivots = t.iter().filter(|r| !r.is_empty()).count();
    assert_eq!(pivots + 1, n);
    let mut y = vec![0i128; n];
    let mut idx = 0;
    for i in (0..n).rev() {
        if t[i].is_empty() {
            y[i] = 1;
            idx = i;
            continue;
        }
        let b = -t[i].iter().zip(&y).map(|(a, z)| a * z).sum::<i128>();
        let a = t[i][i];
        let g = gcd(a, b);
        for k in i + 1..n {
            y[k] *= a / g
        }
        y[i] = b / g;
    }
    for r in &t {
        assert_eq!(r.iter().zip(&y).map(|(a, z)| a * z).sum::<i128>(), 0);
    }
    println!(
        "{num} relation columns, rank {pivots}, functional normalized at {idx} to {}",
        y[idx]
    );
    for (i, j) in [(1, 6), (2, 5), (4, 3), (0, 7)] {
        let a = y[lookup[&[i, j, 31, 31, 31]]];
        let b = y[lookup[&[j, i, 31, 31, 31]]];
        println!("slots {i},{j}: {a} minus {b} = {}", a - b);
        if i != 0 {
            assert_ne!(a, b)
        }
    }
}
