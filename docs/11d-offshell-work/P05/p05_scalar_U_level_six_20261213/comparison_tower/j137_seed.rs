fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}
type X = Vec<i128>;
fn scale(x: &mut X) {
    let d = x.iter().fold(0, |d, n| gcd(d, n.abs()));
    if d != 0 {
        for y in x {
            *y /= d
        }
    }
}
fn readf(s: &str, name: &str) -> Vec<X> {
    s.lines()
        .filter(|l| l.starts_with(name))
        .map(|l| {
            l.split_once('[')
                .unwrap()
                .1
                .trim_end_matches(']')
                .split(", ")
                .map(|x| x.parse().unwrap())
                .collect()
        })
        .collect()
}
fn kernel(v: &[X]) -> Vec<X> {
    let n = v.len();
    let w = v[0].len();
    let mut r = v.to_vec();
    for (i, x) in r.iter_mut().enumerate() {
        assert_eq!(x.len(), w);
        x.resize(w + n, 0);
        x[w + i] = 1
    }
    let mut k = 0;
    for c in (0..w).rev() {
        let Some(j) = (k..n)
            .filter(|&i| r[i][c] != 0)
            .min_by_key(|&i| r[i][c].abs())
        else {
            continue;
        };
        r.swap(k, j);
        for i in k + 1..n {
            let b = r[i][c];
            if b == 0 {
                continue;
            }
            let a = r[k][c];
            let d = gcd(a.abs(), b.abs());
            for j in 0..n + w {
                r[i][j] = r[i][j] * (a / d) - r[k][j] * (b / d)
            }
            scale(&mut r[i]);
        }
        k += 1
    }
    let out: Vec<X> = r[k..].iter().map(|x| x[w..].to_vec()).collect();
    for a in &out {
        assert!(a.iter().any(|&x| x != 0));
        for j in 0..w {
            assert_eq!((0..n).map(|i| v[i][j] * a[i]).sum::<i128>(), 0)
        }
    }
    out
}
type K = [u8; 5];
type T = std::collections::BTreeMap<K, i128>;
fn step(t: &T, j: usize, raise: bool) -> T {
    let mut out = T::new();
    for (&k, &a) in t {
        for i in if raise { 1..5 } else { 0..5 } {
            if i > 1 && k[i] == k[i - 1] {
                continue;
            }
            let mut m = k;
            if j == 4 {
                if (m[i] & 16 == 0) != raise {
                    continue;
                }
                m[i] ^= 16;
            } else {
                if (m[i] >> j & 3) != if raise { 2 } else { 1 } {
                    continue;
                }
                m[i] ^= 3 << j;
            }
            let n = if i == 0 {
                1
            } else {
                m[1..].iter().filter(|&&z| z == m[i]).count() as i128
            };
            m[1..].sort();
            *out.entry(m).or_default() += a * n;
        }
    }
    out.retain(|_, n| *n != 0);
    out
}
fn wt(k: &K) -> [usize; 5] {
    std::array::from_fn(|i| k.iter().map(|u| ((u >> i) & 1) as usize).sum())
}
fn coords(z: &[T]) -> Vec<Vec<i128>> {
    let keys: std::collections::BTreeSet<_> = z.iter().flat_map(|t| t.keys()).collect();
    z.iter()
        .map(|t| {
            keys.iter()
                .map(|k| t.get(*k).copied().unwrap_or(0))
                .collect()
        })
        .collect()
}
fn main() {
    let mut q = vec![T::from([([0; 5], 1)])];
    let mut v = vec![];
    // level = sum of distances from the right end, including the short raise
    for _ in 0..=6 {
        let mut next = vec![];
        for t in q {
            let w = wt(t.first_key_value().unwrap().0);
            if w[0] != 0 || w[1] != 0 || w[2] > 1 || w[3] + w[2] > 2 || w.iter().sum::<usize>() > 3
            {
                continue;
            }
            if w.iter().all(|a| *a <= 1) {
                let a = (w[2] ^ 1) * 4 + (w[3] ^ 1) * 8 + (w[4] ^ 1) * 16;
                let mut c = T::new();
                for (k, b) in &t {
                    let mut l = *k;
                    l[0] = a as u8;
                    assert_eq!(wt(&l), [0, 0, 1, 1, 1]);
                    c.insert(l, *b);
                }
                v.push(c);
                if !kernel(&coords(&v)).is_empty() {
                    v.pop();
                }
            }
            for j in [2, 3, 4] {
                let t2 = step(&t, j, true);
                if !t2.is_empty() {
                    next.push(t2)
                }
            }
        }
        q = next;
    }
    let mut rows = vec![vec![]; v.len()];
    for j in 0..5 {
        let y: Vec<_> = v.iter().map(|t| step(t, j, false)).collect();
        for (r, b) in rows.iter_mut().zip(coords(&y)) {
            r.extend(b)
        }
    }
    let ker = kernel(&rows);
    assert_eq!(ker.len(), 1);
    let mut z = T::new();
    for (t, a) in v.iter().zip(&ker[0]) {
        for (&k, &n) in t {
            *z.entry(k).or_default() += a * n
        }
    }
    z.retain(|_, n| *n != 0);
    assert!(!z.is_empty());
    for j in 0..5 {
        assert!(step(&z, j, false).is_empty())
    }
    eprintln!(
        "candidate directions {} lowest {:?} entries {}",
        v.len(),
        ker,
        z.len()
    );
    for (k, n) in z {
        println!("{} {} {} {} {} {}", k[0], k[1], k[2], k[3], k[4], n)
    }
}
