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
fn ints(s: &str) -> Vec<i64> {
    s.split(|c: char| !c.is_ascii_digit())
        .filter(|t| !t.is_empty())
        .map(|t| t.parse().unwrap())
        .collect()
}
fn wt5(v: &[i64]) -> W {
    std::array::from_fn(|i| v[i] as i32)
}
fn main() {
    let mut f0 = Ch::from([([0; 5], 1)]);
    for i in 0usize..32 {
        if i.count_ones() % 2 == 0 {
            for (v, n) in f0.clone() {
                plus(&mut f0, sum(v, wt(i)), n);
            }
        }
    }
    let mut prices = M::<W, Ch>::new();
    let mut ymax = Ch::new();
    for l in include_str!("g_char.txt").lines() {
        let v = ints(l);
        let w = wt5(&v);
        ymax.insert(w, v[5]);
        let mut b = Ch::from([(w, 1)]);
        if w[4] > 0 {
            let mut z = w;
            z[4] *= -1;
            b.insert(z, 1);
        }
        let mut y = prod(&b, &f0);
        while let Some((&k, &n)) = y.last_key_value() {
            if n == 0 {
                y.remove(&k);
                continue;
            }
            assert!(k[4] >= 0);
            prices.entry(k).or_default().insert(w, n);
            for a in (k[1]..=k[0]).step_by(2) {
                for b in (k[2]..=k[1]).step_by(2) {
                    for c in (k[3]..=k[2]).step_by(2) {
                        for d in (k[4]..=k[3]).step_by(2) {
                            for e in (-k[4]..=k[4]).step_by(2) {
                                plus(&mut y, [a, b, c, d, e], -n);
                            }
                        }
                    }
                }
            }
        }
    }
    let mut low = Ch::from([([0; 5], 2)]);
    for l in include_str!("pencil_exact.log")
        .lines()
        .filter(|l| l.starts_with('['))
    {
        let v = ints(l);
        low.insert(wt5(&v), v[6]);
    }
    assert_eq!(low.len(), 20);
    let mut h = low.clone();
    let mut limit = Ch::new();
    for l in include_str!("g_joint.log")
        .lines()
        .filter(|s| s.starts_with("joint "))
    {
        let a = ints(l);
        let w = wt5(&a);
        if a[9] > 0 {
            limit.insert(w, a[9]);
            *h.entry(w).or_default() += a[9];
        }
    }
    assert_eq!(limit.len(), 32);
    h.insert([0; 5], limit[&[0; 5]]);
    let mut lower = low.clone();
    lower.insert([10, 2, 2, 0, 0], 2);
    lower.insert([11, 3, 1, 1, 1], 1);
    for (&k, a) in &prices {
        let s = i64::from([[0; 5], [2, 2, 0, 0, 0], [1; 5]].contains(&k));
        let sum = |m: &Ch| {
            s + a
                .iter()
                .map(|(w, v)| v * m.get(w).copied().unwrap_or(0))
                .sum::<i64>()
        };
        let max = s + a
            .iter()
            .map(|(w, v)| {
                v * if *v > 0 { &h } else { &lower }
                    .get(w)
                    .copied()
                    .unwrap_or(0)
            })
            .sum::<i64>();
        if sum(&low) < 0
            || sum(&h) < 0
            || [
                [8, 6, 6, 4, 0],
                [0; 5],
                [2, 2, 0, 0, 0],
                [1; 5],
                [2, 0, 0, 0, 0],
            ]
            .contains(&k)
        {
            println!(
                "{k:?} baseline {} upper_literal {} best_literal {} incremental {:?}",
                sum(&low),
                sum(&h),
                max,
                a.iter()
                    .filter(|(w, _)| low.contains_key(*w))
                    .collect::<Vec<_>>()
            );
        }
    }
}
