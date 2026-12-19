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
    let mut f0 = Ch::from([([0; 5], 1)]);
    for i in 0usize..32 {
        if i.count_ones() % 2 == 0 {
            for (v, n) in f0.clone() {
                plus(&mut f0, sum(v, wt(i)), n);
            }
        }
    }
    let read = |s: &str| std::fs::read_to_string(s).unwrap();
    let ints = |s: &str| {
        s.split(|c: char| !c.is_ascii_digit())
            .filter(|s| !s.is_empty())
            .map(|s| s.parse::<i32>().unwrap())
            .collect::<Vec<_>>()
    };
    let mut lists: Vec<(String, Vec<W>)> = vec![];
    let mut gap = vec![Ch::new(); 8];
    for l in include_str!("jlinks.log").lines() {
        let v = ints(l);
        assert_eq!(v.len(), 22);
        for j in 0..8 {
            if v[5 + 2 * j] > 0 {
                gap[j].insert(v[..5].try_into().unwrap(), v[5 + 2 * j] as i64);
            }
        }
    }
    assert!(gap[6].is_empty());
    for i in 0..3 {
        assert_eq!(
            gap[2 * i],
            Ch::from([([4, 4, 4, 0, 0], 1), ([6, 2, 2, 2, 0], 1)])
        );
        assert_eq!(gap[i * 2 + 1], gap[1]);
    }
    lists.push(("pure-five".into(), gap[0].keys().copied().collect()));
    let mut f0ed = Ch::new();
    for (&k, &n) in &gap[7] {
        let mut b = Ch::from([(k, 1)]);
        if k[4] != 0 {
            let mut v = k;
            v[4] *= -1;
            b.insert(v, 1);
        }
        let p = coeff(&prod(&b, &f0), [8, 6, 6, 4, 0]);
        f0ed.insert(k, n * p);
    }
    println!("63 added 86640 prices with caps {f0ed:?}");
    for l in read("check_low.log")
        .lines()
        .filter(|s| s.starts_with("family (1, 1408) "))
    {
        let (a, b) = l.split_once(" vars ").unwrap();
        let f = ints(a)[2];
        let mut u = gap[7].clone();
        if f != 2063815453 && f != 2113396605 {
            continue;
        }
        u.retain(|k, _| k[1] == 0 || k[0] < 4);
        let data = ints(b);
        for v in data[1..].chunks_exact(5) {
            let w: W = v.try_into().unwrap();
            if f == 2113396605
                && [
                    [2, 2, 2, 0, 0],
                    [3, 1, 1, 1, 1],
                    [4, 2, 0, 0, 0],
                    [4, 2, 2, 2, 0],
                    [5, 3, 1, 1, 1],
                    [6, 2, 2, 0, 0],
                ]
                .contains(&w)
            {
                continue;
            }
            u.insert(w, 1);
        }
        lists.push((format!("mixed-{f}"), u.into_keys().collect()));
    }
    for (name, vars) in lists {
        println!("{name} {} types {vars:?}", vars.len());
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
        let mut want = vec![true; vars.len()];
        while want.iter().any(|v| *v) {
            let mut cost = vec![0i64; vars.len()];
            let weights = solve(&rows, &mut want);
            if weights.is_empty() {
                continue;
            }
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
            assert!(cost.iter().all(|x| *x <= 0));
            assert!(want.iter().zip(&cost).all(|(&v, &x)| !v || x < 0));
            let face = vars
                .iter()
                .zip(&cost)
                .filter(|(_, c)| **c == 0)
                .map(|(w, _)| *w)
                .collect::<Vec<_>>();
            println!("forced face {face:?} by {weights:?} values {cost:?}");
            break;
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
fn solve(rows: &M<W, Vec<i64>>, want: &mut [bool]) -> Ch {
    let n = want.len();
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
        a[i][m] = want[i] as i128;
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
            let mut change = false;
            for i in 0..n {
                if a[n][m + 1 + i] > 0 && want[i] {
                    change = true;
                    want[i] = false;
                }
            }
            assert!(change);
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
