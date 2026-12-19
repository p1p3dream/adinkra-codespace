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
    for l in std::fs::read_to_string("g_char.txt").unwrap().lines() {
        let v = l
            .split_whitespace()
            .map(|s| s.parse::<i64>().unwrap())
            .collect::<Vec<_>>();
        let w: W = std::array::from_fn(|i| v[i] as i32);
        assert_eq!(raw[&w], v[7]);
        assert_eq!(y[&w], v[8] + v[5]);
        assert!(expected.insert(w, (v[7], v[8], v[5])).is_none());
    }
    let mut sets = vec![vec![Ch::new(); 11]];
    for l in std::fs::read_to_string("g_rank.log")
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("bounds "))
    {
        let v = l
            .replace(['[', ']', ','], "")
            .split_whitespace()
            .skip(1)
            .map(|x| x.parse::<i64>().unwrap())
            .collect::<Vec<_>>();
        let w: W = std::array::from_fn(|i| v[i] as i32);
        assert_eq!(v.len(), 21);
        assert_eq!(expected.remove(&w), Some((v[5], v[6], v[7])));
        assert!(v[8] < 15000000 && v[20] < 15000000);
        for i in 0..11 {
            assert!((0..=v[7]).contains(&v[9 + i]));
            if v[9 + i] > 0 {
                sets[0][i].insert(w, v[9 + i]);
            }
        }
    }
    assert!(expected.is_empty());
    let mut slots = 0;
    for l in include_str!("jlow.log")
        .lines()
        .filter(|l| l.starts_with("deficits "))
    {
        let v: Vec<_> = l
            .split(|c: char| !c.is_ascii_digit())
            .filter(|s| !s.is_empty())
            .map(|n| n.parse::<i64>().unwrap())
            .collect();
        assert_eq!(v.len(), 19);
        let w = std::array::from_fn(|i| v[i] as i32);
        for i in 0..11 {
            if v[7 + i] != 0 {
                plus(&mut sets[0][i], w, v[7 + i]);
            }
        }
        assert!(v[18] < 15000000);
        slots += 1;
    }
    assert_eq!(slots, 19);
    for (p, s) in sets.iter().enumerate() {
        for (i, g) in s.iter().enumerate() {
            if ![0, 6, 9].contains(&i) {
                continue;
            }
            let vars = g.keys().copied().collect::<Vec<_>>();
            println!(
                "scope {p} type {} upper {g:?}",
                [5280, 28512, 45056, 91520, 160160, 24960, 3520, 14080, 14081, 102400, 102401][i]
            );
            if vars.is_empty() || vars.len() > 60 {
                continue;
            }
            let mut rows = M::new();
            let mut outputs = vec![];
            for (i, &w) in vars.iter().enumerate() {
                let mut b = Ch::from([(w, 1)]);
                if w[4] != 0 {
                    let mut z = w;
                    z[4] *= -1;
                    b.insert(z, 1);
                }
                let x = prod(&b, &f0);
                let mut y = x.clone();
                while let Some((&k, &n)) = y.last_key_value() {
                    if n == 0 {
                        y.remove(&k);
                        continue;
                    }
                    assert!(k[4] >= 0);
                    if ![[0; 5], [2, 2, 0, 0, 0], [1; 5]].contains(&k) {
                        rows.entry(k).or_insert(vec![0; vars.len()])[i] = n;
                    }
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
                outputs.push(x);
            }
            let mut cost = vec![0i64; vars.len()];
            let weights = solve(&rows, vars.len());
            for (k, n) in &weights {
                for (i, x) in rows[k].iter().enumerate() {
                    cost[i] += x * n;
                }
            }
            for (i, x) in outputs.iter().enumerate() {
                let mut v = 0;
                for (&k, &n) in &weights {
                    let c = coeff(x, k);
                    assert_eq!(c, interlace(x.clone(), k));
                    v += c * n;
                }
                assert_eq!(v, cost[i]);
            }
            println!(
                "pass {} weights {weights:?} sum {cost:?}",
                cost.iter().all(|x| *x < 0)
            );
        }
    }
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
fn gg(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gg(b, a % b)
    }
}
fn solve(rows: &M<W, Vec<i64>>, n: usize) -> Ch {
    let keys = rows
        .iter()
        .filter(|(_, a)| a.iter().any(|&v| v < 0))
        .map(|(&k, _)| k)
        .collect::<Vec<_>>();
    let m = keys.len();
    let mut a = vec![vec![0i128; m + 1 + n]; n + 1];
    for (j, k) in keys.iter().enumerate() {
        for i in 0..n {
            a[i][j] = rows[k][i] as i128;
        }
    }
    let mut basic = vec![];
    for i in 0..n {
        a[i][m] = 1;
        a[i][m + 1 + i] = 1;
        basic.push(m + 1 + i);
    }
    a[n][m] = -1;
    for step in 0..5000 {
        let Some(j) = a[n].iter().position(|&v| v < 0) else {
            println!(
                "obstruction to separation: {:?} steps {step}",
                &a[n][m + 1..]
            );
            return Ch::new();
        };
        let Some(i) = (0..n).filter(|&i| a[i][j] > 0).min_by_key(|&i| basic[i]) else {
            let mut f = 1i128;
            for i in 0..n {
                let x = a[i][basic[i]];
                f = f / gg(f, x) * x;
            }
            let mut ans = Ch::new();
            if j < m {
                ans.insert(keys[j], f.try_into().unwrap());
            }
            for i in 0..n {
                if basic[i] < m && a[i][j] != 0 {
                    ans.insert(
                        keys[basic[i]],
                        (-a[i][j] * (f / a[i][basic[i]])).try_into().unwrap(),
                    );
                }
            }
            assert!(ans.values().all(|&x| x > 0));
            return ans;
        };
        basic[i] = j;
        for z in 0..=n {
            if z != i && a[z][j] != 0 {
                let x = a[z][j];
                let y = a[i][j];
                let g = gg(x, y);
                for l in 0..m + 1 + n {
                    a[z][l] = a[z][l] * (y / g) - a[i][l] * (x / g);
                }
                let h = a[z].iter().copied().fold(0, gg);
                for v in &mut a[z] {
                    *v /= h;
                }
            }
        }
    }
    panic!("steps")
}
