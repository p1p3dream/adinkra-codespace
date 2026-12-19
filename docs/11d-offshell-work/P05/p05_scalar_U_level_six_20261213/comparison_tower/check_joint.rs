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
    let mut chi = prod(&f, &n);
    let mut raw = prod(&f, &raw);
    let prior = std::fs::read_to_string("both-narrow.log").unwrap()
        + &std::fs::read_to_string("both-rest.log").unwrap();
    let mut counts = [0; 2];
    let mut rem = vec![];
    for (bit, path) in ["joint-even.log", "joint-odd.log"].iter().enumerate() {
        for line in std::fs::read_to_string(path)
            .unwrap()
            .lines()
            .filter(|l| l.starts_with('['))
        {
            let (a, s) = line.split_once("] ").unwrap();
            let mut w: W = a[1..]
                .split(", ")
                .map(|s| s.parse::<i32>().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            assert_eq!(w[0] % 2, bit as i32);
            counts[bit] += 1;
            let v = s
                .split_whitespace()
                .filter_map(|z| z.parse::<i64>().ok())
                .collect::<Vec<_>>();
            let [n, r, t, h, _]: [i64; 5] = v.try_into().unwrap();
            let name = format!("{w:?} ");
            let prev = prior
                .lines()
                .filter_map(|l| l.strip_prefix(&name))
                .collect::<Vec<_>>();
            assert_eq!(prev.len(), 1);
            assert_eq!(
                r,
                prev[0]
                    .split_whitespace()
                    .nth(3)
                    .unwrap()
                    .parse::<i64>()
                    .unwrap()
            );
            assert!(r >= t && t >= h && h >= 0);
            if h > 0 {
                rem.push((w, h));
            }
            for _ in 0..if w[4] == 0 { 1 } else { 2 } {
                assert_eq!(raw.remove(&w), Some(n));
                plus(&mut chi, w, h - r);
                w[4] = -w[4];
            }
        }
    }
    assert!(raw.is_empty());
    assert_eq!(rem, vec![([4, 0, 0, 0, 0], 2)]);
    println!("counts {counts:?}; relaxations {rem:?}");
    chi.retain(|_, n| *n != 0);
    assert!(chi.values().all(|&v| v > 0));
    let mut f0 = Ch::from([([0; 5], 1)]);
    for i in 0usize..32 {
        if i.count_ones() % 2 == 0 {
            for (v, n) in f0.clone() {
                plus(&mut f0, sum(v, wt(i)), n);
            }
        }
    }
    assert_eq!(prod(&Ch::from([([0; 5], 1)]), &f0), f);
    let ks = [
        [4, 4, 4, 2, 2],
        [6, 4, 2, 0, 0],
        [4, 0, 0, 0, 0],
        [5, 1, 1, 1, 1],
        [5, 5, 3, 1, 1],
    ];
    let mut eq = vec![vec![]; ks.len()];
    let mut cost = vec![];
    for (&w, &n) in &chi {
        assert_eq!(w[4], 0);
        let u = prod(&Ch::from([(w, 1)]), &f0);
        let mut x = 0;
        for (i, &k) in ks.iter().enumerate() {
            let a = coeff(&u, k);
            assert_eq!(interlace(u.clone(), k), a);
            eq[i].push(a);
            x += a * [3, 3, 1, 1, 1][i];
        }
        println!("X {w:?} upper {n} joint price {x}");
        assert!(x < 0);
        cost.push(x);
    }
    for (k, a) in ks.iter().zip(eq) {
        println!("B5 {k:?} {a:?}");
    }
    assert_eq!(cost, [-1, -1, -1, -3, -1, -7, -5]);
    println!("closed for any subcharacter of this upper bound");
}
fn interlace(mut v: Ch, k: W) -> i64 {
    let mut result = 0;
    while let Some((&w, &n)) = v.last_key_value() {
        if n == 0 {
            v.remove(&w);
            continue;
        }
        assert!(w[4] >= 0);
        if w == k {
            result = n;
        }
        for a in (w[1]..=w[0]).step_by(2) {
            for b in (w[2]..=w[1]).step_by(2) {
                for c in (w[3]..=w[2]).step_by(2) {
                    for d in (w[4]..=w[3]).step_by(2) {
                        for e in (-w[4]..=w[4]).step_by(2) {
                            plus(&mut v, [a, b, c, d, e], -n);
                        }
                    }
                }
            }
        }
    }
    result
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
