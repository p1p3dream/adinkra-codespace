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
    let mut neg = Ch::new();
    for (&k, a) in &prices {
        let n = i64::from([[0; 5], [2, 2, 0, 0, 0], [1; 5]].contains(&k))
            + a.iter()
                .map(|(u, y)| low.get(u).copied().unwrap_or(0) * y)
                .sum::<i64>();
        if n < 0 {
            neg.insert(k, n);
        }
    }
    println!("baseline negatives {neg:?}");
    let drops = include_str!("g_wanted.txt")
        .lines()
        .map(ints)
        .map(|a| (wt5(&a), a[5]))
        .collect::<Vec<_>>();
    let mut groups = vec![("generic".to_string(), Ch::from([([0; 5], 2)]))];
    for l in include_str!("g_groups.log")
        .lines()
        .filter(|s| s.starts_with("family 7 "))
    {
        let (p, q) = l.split_once(" support ").unwrap();
        let v = ints(q);
        let t = ints(p);
        let mut vars = Ch::new();
        for x in v[1..].chunks(5) {
            let w = wt5(x);
            vars.insert(w, ymax[&w] - if w == [0; 5] { 2 } else { 0 });
        }
        if t[1] == 0 {
            vars.retain(|u, _| !drops.contains(&(*u, 0)));
        }
        if t[1] == 2113396605 {
            let mut spec = Ch::new();
            for l in include_str!("g_joint.log")
                .lines()
                .filter(|s| s.starts_with("joint "))
            {
                let a = ints(l);
                let w = wt5(&a);
                if a[9] > 0 {
                    spec.insert(w, a[9] - if w == [0; 5] { 2 } else { 0 });
                }
            }
            groups.push(("literal63".into(), spec));
            vars.retain(|u, _| !drops.contains(&(*u, 1)));
        }
        groups.push((t[1].to_string(), vars));
    }
    assert!(neg.is_empty());
    let mut cols = Map2::new();
    for &w in ymax.keys() {
        let mut b = Ch::from([(w, 1)]);
        if w[4] != 0 {
            let mut v = w;
            v[4] *= -1;
            b.insert(v, 1);
        }
        cols.insert(w, prod(&b, &f0));
    }
    let char0 = |k: W| {
        i64::from([[0; 5], [2, 2, 0, 0, 0], [1; 5]].contains(&k))
            + low
                .iter()
                .map(|(&u, &n)| n * coeff(&cols[&u], k))
                .sum::<i64>()
    };
    assert_eq!(char0([0; 5]), 14);
    assert_eq!(char0([8, 6, 6, 4, 0]), 0);
    let check = |v: W, k: W| {
        let c = coeff(&cols[&v], k);
        assert_eq!(
            c,
            prices.get(&k).and_then(|a| a.get(&v)).copied().unwrap_or(0)
        );
        c
    };
    let mut left = 0;
    for (id, vars) in groups {
        if id == "literal63" {
            let k = [8, 6, 6, 4, 0];
            let inc: Vec<_> = vars
                .keys()
                .filter_map(|&w| {
                    let p = check(w, k);
                    if p != 0 {
                        Some((w, p))
                    } else {
                        None
                    }
                })
                .collect();
            let mut n = 0;
            for &(w, p) in &inc {
                n += p * if p > 0 {
                    vars[&w]
                } else if w == [10, 2, 2, 0, 0] {
                    2
                } else if w == [11, 3, 1, 1, 1] {
                    1
                } else {
                    0
                }
            }
            assert_eq!(n, -1);
            println!("literal {inc:?} best {n}");
            continue;
        }
        let a = vars.keys().copied().collect::<Vec<_>>();
        let rows = M::from_iter(prices.iter().filter_map(|(&k, r)| {
            let n = i64::from([[0; 5], [2, 2, 0, 0, 0], [1; 5]].contains(&k))
                + low
                    .iter()
                    .map(|(u, &x)| x * r.get(u).copied().unwrap_or(0))
                    .sum::<i64>();
            if n != 0 {
                return None;
            }
            Some((
                k,
                a.iter()
                    .map(|v| r.get(v).copied().unwrap_or(0))
                    .collect::<Vec<_>>(),
            ))
        }));
        let mut want = vec![true; a.len()];
        let mut face = a.clone();
        while want.contains(&true) {
            let y = solve(&rows, &mut want);
            if y.is_empty() {
                continue;
            }
            for &k in y.keys() {
                assert_eq!(char0(k), 0);
            }
            let v = a
                .iter()
                .map(|&w| y.iter().map(|(&k, &n)| n * check(w, k)).sum::<i64>())
                .collect::<Vec<_>>();
            assert!(v.iter().zip(&want).all(|(&c, &w)| c <= 0 && (!w || c < 0)));
            face = a
                .iter()
                .zip(v)
                .filter_map(|(&w, p)| (p == 0).then_some(w))
                .collect();
            println!("dual {id} {y:?}");
            break;
        }
        if !face.is_empty() {
            left += 1
        }
        println!(
            "group {id} width {} residual {} {face:?}",
            a.len(),
            face.len()
        );
    }
    println!("unsettled excess groups {left}");
}
type Map2 = M<W, Ch>;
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
