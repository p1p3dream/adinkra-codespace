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
    let numbers = |l: &str| {
        l.replace(['[', ']', ','], "")
            .split_whitespace()
            .filter_map(|s| s.parse::<i64>().ok())
            .collect::<Vec<_>>()
    };
    let wt0 = |a: &[i64]| -> W { std::array::from_fn(|i| a[i] as i32) };
    let read = |s: &str| std::fs::read_to_string(s).unwrap();
    assert_eq!(expected.len(), 126);
    let mut ledger = M::new();
    for l in read("g_rank.log")
        .lines()
        .filter(|s| s.starts_with("bounds "))
    {
        let a = numbers(l);
        assert!(ledger.insert(wt0(&a), a).is_none());
    }
    let mut want = M::new();
    for l in read("g_wanted.txt").lines() {
        let a = numbers(l);
        for j in [7, 9] {
            if a[5] == 0 || j == 7 {
                assert!(want.insert((wt0(&a), a[5], j), false).is_none());
            }
        }
    }
    for i in 0..3 {
        let text = read(&format!("gl-{i}.log"));
        assert!(text.ends_with(&format!("complete {i} 62\n")));
        for l in text.lines().filter(|s| s.starts_with("unit ")) {
            let a = numbers(l);
            let w = wt0(&a);
            let key = (w, a[5], a[6]);
            assert_eq!(want.insert(key, true), Some(false));
            let &(raw, r, k) = &expected[&w];
            assert_eq!((a[7], a[8]), (raw, r + k));
            assert_eq!(
                a[9],
                if key.1 == 1 {
                    1
                } else {
                    ledger[&w][10 + a[6] as usize]
                }
            );
            assert_eq!(a[a.len() - 2], 0);
            assert!(a.len() >= 12 && a[a.len() - 1] < 15000000);
            if a.len() > 12 {
                assert_eq!(key, ([6, 0, 0, 0, 0], 0, 7));
                assert_eq!(&a[9..12], &[4, 1, 0]);
            }
        }
    }
    assert!(want.len() == 134 && want.values().all(|&v| v));
    println!("134 exact column divisions checked against 73 requests in 62 weights");
    let mut next = false;
    let mut count = [0; 3];
    for l in read("g_groups.log").lines() {
        if next {
            assert!(l.starts_with("pass true "));
            next = false;
            count[0] += 1;
            continue;
        }
        if !l.starts_with("family ") {
            continue;
        }
        let (family, s) = l.split_once(" support ").unwrap();
        let a = numbers(family);
        let key = a[0];
        let tag = match &a[1..] {
            [0, 1] => 0,
            [2113396605, 1] if key == 7 => 1,
            _ => {
                next = true;
                continue;
            }
        };
        assert!((2113396605i64 * 63 - 1) % 2147483647 == 0);
        let data = numbers(s);
        let mut vars = data[1..].chunks_exact(5).map(wt0).collect::<Vec<_>>();
        assert_eq!(vars.len(), data[0] as usize);
        let n = vars.len();
        vars.retain(|w| !want.contains_key(&(*w, tag, key)));
        assert_eq!(n - vars.len(), if tag == 0 { 61 } else { 12 });
        println!("case {tag} pencil {key} kept {}", vars.len());
        count[1 + tag as usize] += 1;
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
        assert!(cost.iter().all(|x| *x < 0));
    }
    assert!(!next);
    assert_eq!(count, [110, 2, 1]);
    let mut z = Ch::new();
    let mut r0 = 0;
    for l in read("g_joint.log")
        .lines()
        .filter(|s| s.starts_with("joint "))
    {
        let v = numbers(l);
        let w = wt0(&v);
        assert_eq!(v.len(), 23);
        assert_eq!(expected.remove(&w), Some((v[5], v[6], v[7])));
        assert!(v[22] < 15000000 && v[11..22].iter().all(|&d| d == 0));
        assert_eq!(v[10], *f.get(&w).unwrap_or(&0));
        assert_eq!(v[10], ledger[&w][11]);
        assert_eq!(v[10], ledger[&w][13]);
        if v[9] == 0 {
            continue;
        }
        let mut b = Ch::from([(w, 1)]);
        if w[4] != 0 {
            let mut w1 = w;
            w1[4] *= -1;
            b.insert(w1, 1);
        }
        let x = prod(&b, &f0);
        let c = coeff(&x, [8, 6, 6, 4, 0]);
        assert_eq!(c, interlace(x, [8, 6, 6, 4, 0]));
        if c != 0 {
            z.insert(w, c * v[9]);
        }
        r0 += 1;
    }
    assert!(expected.is_empty());
    assert_eq!(r0, 32);
    assert_eq!(
        z,
        Ch::from([
            ([7, 3, 1, 1, 1], 1),
            ([8, 2, 2, 0, 0], 1),
            ([10, 2, 2, 0, 0], -2),
            ([11, 3, 1, 1, 1], -1)
        ])
    );
    let neg: Vec<_> = read("last63.log")
        .lines()
        .filter(|s| s.starts_with("exact "))
        .map(numbers)
        .collect();
    assert_eq!(
        neg,
        vec![
            vec![10, 2, 2, 0, 0, 6, 2, 4, 4, 59],
            vec![11, 3, 1, 1, 1, 1, 0, 1, 1, 59]
        ]
    );
    println!("11 zero intersections; AT kernel upper F; L support {r0}, 86640 {z:?} <= -1; reversed sign loses both required negative terms");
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
