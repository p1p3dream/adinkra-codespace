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
    let mut expected = M::new();
    for (p, file) in ["plane36960.log", "g42.log"].into_iter().enumerate() {
        let mut remaining = raw.clone();
        for l in std::fs::read_to_string(file)
            .unwrap()
            .lines()
            .filter(|s| s.starts_with('['))
        {
            let (w, r) = l.split_once("] ").unwrap();
            let mut w: W = w[1..]
                .split(", ")
                .map(|x| x.parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            let v = r.split_whitespace().collect::<Vec<_>>();
            let (n, d) = (v[1].parse::<i64>().unwrap(), v[3].parse::<i64>().unwrap());
            let m = y.get(&w).copied().unwrap_or_default() - d;
            assert!(m >= 0);
            if m > 0 {
                assert!(expected.insert((p, w), (n, d, m)).is_none());
            }
            for _ in 0..if w[4] == 0 { 1 } else { 2 } {
                assert_eq!(remaining.remove(&w), Some(n));
                w[4] = -w[4];
            }
        }
        assert!(remaining.is_empty());
    }
    let mut hist = [[0; 8]; 2];
    let mut maxima = Ch::new();
    for file in ["mix_support.log", "mix-5.log", "mix-6.log", "mix-7.log"] {
        let mut last = 0;
        for l in std::fs::read_to_string(file)
            .unwrap()
            .lines()
            .filter(|s| s.starts_with("scope "))
        {
            let t = l.replace(['[', ']', ','], "");
            let v = t
                .split_whitespace()
                .filter_map(|s| s.parse::<i64>().ok())
                .collect::<Vec<_>>();
            assert_eq!(v.len(), 18);
            let p = v[0] as usize;
            let w: W = std::array::from_fn(|i| i32::try_from(v[i + 1]).unwrap());
            assert_eq!(expected.remove(&(p, w)), Some((v[6], v[7], v[8])));
            assert!(v[17] >= last && v[17] < 15_000_000);
            last = v[17];
            for (i, &k) in v[9..17].iter().enumerate() {
                assert!(k >= 0 && k <= v[8]);
                hist[p][i] += k;
                if k > 0 {
                    maxima.insert(w, k);
                }
            }
        }
        println!("{file} last committed meter {last}");
    }
    assert!(expected.is_empty());
    assert_eq!(hist, [[1, 0, 0, 0, 0, 0, 0, 0], [3, 0, 1, 0, 1, 0, 0, 0]]);
    println!("bounds {hist:?}");
    let mut costs = vec![];
    for (w, _) in maxima {
        let mut b = Ch::from([(w, 1)]);
        if w[4] != 0 {
            let mut z = w;
            z[4] *= -1;
            b.insert(z, 1);
        }
        let x = prod(&b, &f0);
        let a = [[2, 2, 2, 2, 0], [5, 5, 3, 1, 1]].map(|k| {
            let c = coeff(&x, k);
            assert_eq!(c, interlace(x.clone(), k));
            c
        });
        println!("X {w:?} yields {a:?}");
        costs.push(a[0] + a[1]);
    }
    assert_eq!(costs, [-1, -2, -1, -4]);
    println!("108 required extensions with prices {costs:?}");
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
