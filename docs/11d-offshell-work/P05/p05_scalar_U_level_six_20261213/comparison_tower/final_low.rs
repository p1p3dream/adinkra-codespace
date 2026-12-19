use std::collections::BTreeMap as M;
type W = [i32; 5];
fn load(f: &str) -> M<W, i64> {
    let mut m = M::new();
    for l in std::fs::read_to_string(f).unwrap().lines() {
        if !l.contains("dim=") {
            continue;
        }
        let s = l.split('[').nth(1).unwrap().split(']').next().unwrap();
        let w = s
            .split(", ")
            .map(|v| v.parse().unwrap())
            .collect::<Vec<i32>>()
            .try_into()
            .unwrap();
        let n = if l.contains("mult=") {
            l.split("mult=").nth(1).unwrap().parse().unwrap()
        } else {
            1
        };
        *m.entry(w).or_insert(0) += n;
    }
    m
}
fn sort(mut v: W, b: bool) -> (W, i64) {
    let mut f = 1;
    let mut m = 1;
    for i in 0..5 {
        if v[i] < 0 {
            m = -m;
            v[i] = -v[i]
        }
        if b && v[i] == 0 {
            return (v, 0);
        }
        for j in 0..i {
            if v[j] == v[i] {
                return (v, 0);
            }
            if v[j] < v[i] {
                f = -f
            }
        }
    }
    v.sort();
    v.reverse();
    if b {
        f *= m
    } else {
        v[4] *= m as i32
    }
    (v, f)
}
type Ch = M<W, i64>;
fn plus(c: &mut Ch, w: W, n: i64) {
    *c.entry(w).or_default() += n;
}
fn wt(i: usize) -> W {
    std::array::from_fn(|j| if i >> j & 1 == 0 { -1 } else { 1 })
}
fn sum(a: W, b: W) -> W {
    std::array::from_fn(|j| a[j] + b[j])
}
fn prod(f: &Ch, y: &Ch) -> Ch {
    let rho = [8, 6, 4, 2, 0];
    let mut c = Ch::new();
    for (&v, &a) in f {
        for (&w, &b) in y {
            let (u, t) = sort(sum(sum(v, rho), w), false);
            if t != 0 {
                plus(&mut c, std::array::from_fn(|i| u[i] - rho[i]), t * a * b);
            }
        }
    }
    c.retain(|_, v| *v != 0);
    c
}
fn main() {
    let f = load("one_flip.log");
    let mut n = Ch::new();
    let mut raw = Ch::new();
    for i in 0..32 {
        plus(&mut n, wt(i), 1);
        for j in i..32 {
            plus(&mut n, sum(wt(i), wt(j)), -1);
            for k in j..32 {
                plus(&mut raw, sum(sum(wt(i), wt(j)), wt(k)), 1);
            }
        }
    }
    for k in 0..11 {
        let v = std::array::from_fn(|j| {
            if j == k / 2 {
                if k % 2 == 0 {
                    2
                } else {
                    -2
                }
            } else {
                0
            }
        });
        plus(&mut n, v, 1);
        for i in 0..32 {
            plus(&mut n, sum(wt(i), v), -1);
        }
    }
    plus(&mut n, [0; 5], -1);
    for (&w, &a) in &raw {
        plus(&mut n, w, a);
    }
    assert_eq!(n.values().sum::<i64>(), 5146);
    let y = prod(&f, &n);
    let raw = prod(&f, &raw);
    let mut f0 = Ch::from([([0; 5], 1)]);
    for i in 0usize..32 {
        if i.count_ones() % 2 == 0 {
            for (v, n) in f0.clone() {
                plus(&mut f0, sum(v, wt(i)), n);
            }
        }
    }
    assert_eq!(prod(&Ch::from([([0; 5], 1)]), &f0), f);
    let mut omitted = M::new();
    for k in 2..=6 {
        for l in std::fs::read_to_string(format!("sixty-{k}.log"))
            .unwrap()
            .lines()
            .filter(|l| l.starts_with("checked "))
        {
            let a = nums(l);
            let w = std::array::from_fn(|i| a[i] as i32);
            assert!(l.contains("ratio 1:63"));
            assert_eq!(raw[&w], a[5]);
            assert_eq!(y[&w], a[6] + a[7]);
            assert_eq!(a[7], a[8]);
            assert_eq!(a[a.len() - 3], 1);
            assert!(a[a.len() - 2] > 0);
            assert!(omitted.insert(w, a[7]).is_none());
        }
    }
    assert_eq!(omitted.len(), 6);
    let mut tested = 0;
    let mut vals = Ch::new();
    for i in [0, 4, 5, 6, 7] {
        for l in std::fs::read_to_string(format!("low-{i}.log"))
            .unwrap()
            .lines()
            .filter(|l| l.starts_with("pencil 1 1408 "))
        {
            let v = nums(l);
            let w = std::array::from_fn(|i| v[i + 2] as i32);
            let n = v[11] as usize;
            let mut a = vec![vec![0i64; n]; n];
            for j in 0..n {
                for k in 0..n {
                    a[j][k] = (63 * v[12 + n * j + k] + i64::from(j == k)) % P;
                }
            }
            let d = n - rank(a);
            if d > 0 {
                if let Some(&z) = omitted.get(&w) {
                    assert_eq!(z, v[9]);
                }
                vals.insert(w, d as i64);
            }
            tested += 1;
        }
    }
    assert_eq!(tested, 79);
    assert_eq!(vals.len(), 31);
    for w in omitted.keys() {
        assert!(vals.contains_key(w));
    }
    println!("special support {vals:?}");
    let mut costs = M::new();
    for (&w, &n) in &vals {
        let mut b = Ch::from([(w, 1)]);
        if w[4] != 0 {
            let mut z = w;
            z[4] *= -1;
            b.insert(z, 1);
        }
        let mut x = prod(&b, &f0);
        while let Some((&k, &v)) = x.last_key_value() {
            if v == 0 {
                x.remove(&k);
                continue;
            }
            assert!(k[4] >= 0);
            costs.entry(k).or_insert_with(Ch::new).insert(w, v);
            for a in (k[1]..=k[0]).step_by(2) {
                for b in (k[2]..=k[1]).step_by(2) {
                    for c in (k[3]..=k[2]).step_by(2) {
                        for d in (k[4]..=k[3]).step_by(2) {
                            for e in (-k[4]..=k[4]).step_by(2) {
                                plus(&mut x, [a, b, c, d, e], -v);
                            }
                        }
                    }
                }
            }
        }
        let _ = n;
    }
    for (&k, c) in &costs {
        let x: i64 = c.iter().map(|(w, n)| vals[w] * n).sum::<i64>()
            + i64::from([[0; 5], [1; 5], [2, 2, 0, 0, 0]].contains(&k));
        if x < 0 {
            println!("diagnostic full upper {k:?} {x} {c:?}");
        }
    }
    let mut prices = Ch::new();
    for (w, v) in [
        ([2, 2, 2, 2, 2], 14),
        ([4, 0, 0, 0, 0], 212),
        ([4, 4, 2, 0, 0], 70),
        ([4, 4, 4, 4, 2], 14),
        ([5, 5, 5, 3, 3], 28),
        ([5, 5, 5, 5, 1], 134),
        ([6, 4, 4, 4, 4], 146),
        ([6, 6, 6, 0, 0], 88),
        ([8, 0, 0, 0, 0], 24),
        ([8, 6, 6, 6, 0], 234),
        ([10, 0, 0, 0, 0], 60),
        ([10, 6, 6, 0, 0], 20),
        ([10, 10, 0, 0, 0], 18),
        ([12, 6, 6, 0, 0], 116),
        ([14, 0, 0, 0, 0], 42),
        ([14, 2, 0, 0, 0], 110),
        ([14, 6, 6, 0, 0], 196),
        ([16, 0, 0, 0, 0], 30),
        ([18, 0, 0, 0, 0], 88),
        ([18, 2, 0, 0, 0], 52),
    ] {
        assert!(![[0; 5], [1; 5], [2, 2, 0, 0, 0]].contains(&w));
        for &u in vals.keys() {
            let mut b = Ch::from([(u, 1)]);
            if u[4] != 0 {
                let mut z = u;
                z[4] *= -1;
                b.insert(z, 1);
            }
            let x = prod(&b, &f0);
            let c = coeff(&x, w);
            assert_eq!(c, costs[&w].get(&u).copied().unwrap_or_default());
            plus(&mut prices, u, v / 2 * c);
        }
    }
    assert_eq!(prices.len(), 31);
    for (&w, &n) in &prices {
        assert_eq!(omitted.contains_key(&w), n > 0);
        assert_ne!(n, 0);
    }
    println!(
        "after 6 exact pivots, other 25 have maximum price {}",
        prices
            .iter()
            .filter(|(w, _)| !omitted.contains_key(*w))
            .map(|(_, v)| v)
            .max()
            .unwrap()
    );
}
fn nums(s: &str) -> Vec<i64> {
    s.replace(['[', ']', ','], "")
        .split_whitespace()
        .filter_map(|v| v.parse().ok())
        .collect()
}
const P: i64 = 2147483647;
fn rank(mut a: Vec<Vec<i64>>) -> usize {
    let n = a.len();
    let mut r = 0;
    for j in 0..n {
        if let Some(i) = (r..n).find(|&i| a[i][j] != 0) {
            a.swap(i, r);
            for h in r + 1..n {
                let t = a[h][j];
                for k in j..n {
                    a[h][k] = (a[r][j] * a[h][k] - t * a[r][k]).rem_euclid(P);
                }
            }
            r += 1;
        }
    }
    r
}
fn coeff(x: &Ch, k: W) -> i64 {
    let r = [8, 6, 4, 2, 0];
    let mut v = 0;
    for mask in 0u32..32 {
        let z = std::array::from_fn(|i| r[i] + k[i] + 2 * (mask >> i & 1) as i32);
        let (u, t) = sort(z, false);
        if t == 0 {
            continue;
        }
        v += t
            * if mask.count_ones() % 2 == 0 { 1 } else { -1 }
            * x.get(&std::array::from_fn(|i| u[i] - r[i]))
                .copied()
                .unwrap_or(0);
    }
    v
}
