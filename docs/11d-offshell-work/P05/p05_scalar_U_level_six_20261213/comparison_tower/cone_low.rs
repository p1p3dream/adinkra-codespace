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
    let mut tested = M::new();
    let mut sets = M::<(usize, i64), Vec<(W, Vec<i64>)>>::new();
    for cut in [0, 4, 5, 6, 7] {
        let log = std::fs::read_to_string(format!("low-{cut}.log")).unwrap();
        let mut last = 0;
        assert!(log.lines().last().unwrap().starts_with("terms "));
        for l in log.lines().filter(|s| s.starts_with("pencil ")) {
            let t = l.replace(['[', ']', ','], "");
            let a = t
                .split_whitespace()
                .filter_map(|s| s.parse::<i64>().ok())
                .collect::<Vec<_>>();
            let p = a[0] as usize;
            let name = a[1];
            assert!([1408, 10240].contains(&name));
            let w: W = std::array::from_fn(|i| a[2 + i] as i32);
            let k = a[9];
            let h = a[10];
            let d = a[11] as usize;
            assert_eq!(expected[&(p, w)], (a[7], a[8], k));
            assert!(tested.insert((p, w, name), ()).is_none());
            assert!(d as i64 <= 2 * k - h && k <= h && h <= 2 * k);
            assert_eq!(a.len(), 13 + d * d);
            let meter = *a.last().unwrap();
            assert!(meter >= last && meter < 15000000);
            last = meter;
            if d > 0 {
                let op = &a[12..12 + d * d];
                let poly = charpoly(op, d);
                for t in 0..=d {
                    assert_eq!(eval(&poly, t as i64), det(op, d, t as i64));
                }
                let der = (1..=d)
                    .map(|i| poly[i] * (i as i64) % P)
                    .collect::<Vec<_>>();
                let q = gcd(poly.clone(), der);
                let s = div(poly, &q).0;
                sets.entry((p, name)).or_default().push((w, s));
            }
        }
    }
    assert_eq!(tested.len(), 2 * expected.len());
    println!("checked {} slots", tested.len());
    for (key, polys) in sets {
        let mut pieces = std::collections::BTreeSet::<Poly>::new();
        for (_, s) in &polys {
            let mut left = s.clone();
            for p in pieces.clone() {
                let g = gcd(left.clone(), p.clone());
                if g.len() > 1 {
                    pieces.remove(&p);
                    let other = div(p, &g).0;
                    if other.len() > 1 {
                        pieces.insert(other);
                    }
                    left = div(left, &g).0;
                    pieces.insert(g);
                }
            }
            if left.len() > 1 {
                pieces.insert(left);
            }
        }
        for p in &pieces {
            if key != (1, 1408) || !(p == &vec![128420949, 1] || p == &vec![2113396605, 1]) {
                continue;
            }
            let vars = polys
                .iter()
                .filter(|(_, q)| div(q.clone(), p).1.is_empty())
                .map(|(w, _)| *w)
                .collect::<Vec<_>>();
            assert!(!vars.is_empty());
            println!("family {key:?} factor {p:?} vars {} {vars:?}", vars.len());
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
const P: i64 = 2147483647;
type Poly = Vec<i64>;
fn inv(x: i64) -> i64 {
    let (mut z, mut y) = (1, x);
    for i in 0..31 {
        if (P - 2) >> i & 1 != 0 {
            z = z * y % P;
        }
        y = y * y % P;
    }
    assert_eq!(z * x % P, 1);
    z
}
fn trim(a: &mut Poly) {
    while a.last() == Some(&0) {
        a.pop();
    }
}
fn div(mut a: Poly, b: &Poly) -> (Poly, Poly) {
    trim(&mut a);
    let z = inv(*b.last().unwrap());
    let mut q = vec![0; a.len().saturating_add(1).saturating_sub(b.len())];
    while a.len() >= b.len() {
        let j = a.len() - b.len();
        let x = a[a.len() - 1] * z % P;
        q[j] = x;
        for (i, &v) in b.iter().enumerate() {
            a[i + j] = (a[i + j] - v * x).rem_euclid(P);
        }
        trim(&mut a);
    }
    (q, a)
}
fn gcd(mut a: Poly, mut b: Poly) -> Poly {
    trim(&mut b);
    while !b.is_empty() {
        let r = div(a, &b).1;
        a = b;
        b = r;
    }
    let z = inv(*a.last().unwrap());
    for x in &mut a {
        *x = *x * z % P;
    }
    a
}
fn charpoly(a: &[i64], n: usize) -> Poly {
    let mut c = vec![1];
    let mut b = vec![0; n * n];
    for i in 0..n {
        b[n * i + i] = 1;
    }
    for j in 1..=n {
        let mut t = vec![0; n * n];
        for i in 0..n {
            for k in 0..n {
                for l in 0..n {
                    t[n * i + l] = (t[n * i + l] + a[n * i + k] * b[n * k + l]) % P;
                }
            }
        }
        let d = (-(0..n).map(|i| t[n * i + i]).sum::<i64>()).rem_euclid(P) * inv(j as i64) % P;
        c.push(d);
        for i in 0..n {
            t[n * i + i] = (t[n * i + i] + d) % P;
        }
        b = t;
    }
    assert!(b.iter().all(|&v| v == 0));
    c.reverse();
    c
}
fn eval(a: &Poly, x: i64) -> i64 {
    a.iter().rev().fold(0, |u, y| (x * u + y) % P)
}
fn det(a: &[i64], n: usize, t: i64) -> i64 {
    let mut b = (0..n * n)
        .map(|i| (if i / n == i % n { t } else { 0 } - a[i]).rem_euclid(P))
        .collect::<Vec<_>>();
    let mut v = 1;
    for i in 0..n {
        let Some(j) = (i..n).find(|j| b[j * n + i] != 0) else {
            return 0;
        };
        if i != j {
            v = P - v;
            for h in i..n {
                b.swap(i * n + h, j * n + h);
            }
        }
        v = v * b[i * n + i] % P;
        let z = inv(b[i * n + i]);
        for k in i + 1..n {
            let y = b[k * n + i] * z % P;
            for j in i..n {
                b[k * n + j] = (b[k * n + j] - y * b[i * n + j]).rem_euclid(P);
            }
        }
    }
    v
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
