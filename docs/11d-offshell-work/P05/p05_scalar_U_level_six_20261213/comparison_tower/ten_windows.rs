use std::collections::BTreeMap as M;
type W = [i32; 5];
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
fn back(x: W, c: &mut Ch, a: i64, j: usize, v: &mut W) {
    if j == 5 {
        plus(c, *v, -a);
        return;
    }
    for i in (if j < 4 { x[j + 1] } else { -x[4] }..=x[j]).step_by(2) {
        v[j] = i;
        back(x, c, a, j + 1, v)
    }
}
fn invert(mut c: Ch) -> Ch {
    let mut r = Ch::new();
    while let Some((&u, &n)) = c.last_key_value() {
        if n == 0 {
            c.remove(&u);
            continue;
        }
        assert!(u[4] >= 0);
        r.insert(u, n);
        back(u, &mut c, n, 0, &mut [0; 5]);
    }
    r
}
fn dim(w: W) -> i64 {
    let r = [8i128, 6, 4, 2, 0];
    let mut a = 1;
    let mut b = 1;
    for i in 0..5 {
        for j in i + 1..5 {
            a *= (w[i] as i128 + r[i]).pow(2) - (w[j] as i128 + r[j]).pow(2);
            b *= r[i] * r[i] - r[j] * r[j];
        }
    }
    assert_eq!(a % b, 0);
    (a / b) as i64 * if w[4] == 0 { 1 } else { 2 }
}
// Iterate all Dynkin labels until the individual dimension (not the pair) is too large.
fn visit(w: W, i: usize, s: &mut std::collections::BTreeSet<(i64, W)>) {
    if dim(w) > 660 * (1 + (w[4] != 0) as i64) {
        return;
    }
    if w[4] >= 0 && dim(w) <= 660 {
        s.insert((dim(w), w));
    }
    let a = [
        [2, 0, 0, 0, 0],
        [2, 2, 0, 0, 0],
        [2, 2, 2, 0, 0],
        [1, 1, 1, 1, -1],
        [1; 5],
    ];
    for j in i..5 {
        visit(std::array::from_fn(|t| w[t] + a[j][t]), j, s);
    }
}
fn main() {
    let mut f = Ch::new();
    let masks = (0..32usize)
        .filter(|x| x.count_ones() % 2 == 1)
        .collect::<Vec<_>>();
    for x in 0..65536usize {
        let mut u = [0; 5];
        for (i, &k) in masks.iter().enumerate() {
            if x >> i & 1 == 1 {
                u = sum(u, wt(k));
            }
        }
        plus(&mut f, u, 1);
    }
    let mut packs = std::collections::BTreeSet::new();
    visit([0; 5], 0, &mut packs);
    println!("packages {packs:?}");
    let packs = packs.into_iter().collect::<Vec<_>>();
    let mut rows = M::<W, [i64; 12]>::new();
    for (i, &(_, v)) in packs.iter().enumerate() {
        let mut s = Ch::from([(v, 1)]);
        if v[4] > 0 {
            let mut u = v;
            u[4] *= -1;
            s.insert(u, 1);
        }
        let c = invert(prod(&s, &f));
        for (u, n) in c {
            rows.entry(u).or_default()[i] = n;
        }
    }
    let price = |w: W| rows.get(&w).copied().unwrap_or_default();
    let pred = [
        [4, 2, 0, 0, 0],
        [4, 4, 0, 0, 0],
        [6, 6, 0, 0, 0],
        [10, 0, 0, 0, 0],
        [4, 4, 4, 4, 0],
        [2; 5],
        [10, 2, 0, 0, 0],
        [2, 0, 0, 0, 0],
        [0; 5],
    ];
    assert_eq!(price([4, 2, 0, 0, 0])[0], -1);
    let mut tests: Vec<_> = pred.map(price).to_vec();
    tests.extend(rows.values().copied());
    for (p, q) in [([3, 1, 1, 1, 1], [2, 0, 0, 0, 0]), ([1; 5], [0; 5])] {
        tests.push(std::array::from_fn(|i| price(p)[i] - price(q)[i]));
    }
    let mut a = [0i64; 12];
    let mut left = vec![];
    let mut count = 0;
    fn walk(packs: &[(i64, W)], a: &mut [i64; 12], d: i64, cb: &mut impl FnMut(i64, &[i64; 12])) {
        if packs.len() == 1 {
            cb(d, a);
            return;
        }
        let j = packs.len() - 1;
        let n = packs[j].0;
        for m in 0..=(660 - d) / n {
            a[j] = m;
            walk(&packs[..j], a, d + n * m, cb);
        }
    }
    walk(&packs, &mut a, 0, &mut |d, a| {
        let cost = |r: &[i64; 12]| (1..12).map(|i| r[i] * a[i]).sum::<i64>();
        let mut lo = 0.max(331 - d);
        let mut hi = 660 - d;
        count += hi - lo + 1;
        for r in &tests {
            let m = cost(r);
            match r[0].cmp(&0) {
                std::cmp::Ordering::Greater => lo = lo.max(-m.div_euclid(r[0])),
                std::cmp::Ordering::Less => hi = hi.min(m.div_euclid(-r[0])),
                _ => {
                    if m < 0 {
                        return;
                    }
                }
            }
            if lo > hi {
                return;
            }
        }
        for i in lo..=hi {
            let read = |w| {
                let v = price(w);
                cost(&v) + i * v[0]
            };
            let s = [
                [0; 5],
                [2, 0, 0, 0, 0],
                [3, 1, 1, 1, 1],
                [1; 5],
                [3, 3, 1, 1, 1],
                [3; 5],
                [4; 5],
                [2; 5],
                [4, 4, 4, 4, 2],
            ]
            .map(read);
            if s[4].max(s[5]) < 2 {
                continue;
            }
            let mut b = *a;
            b[0] = i;
            left.push((d + i, b, s));
        }
    });
    left.sort();
    let mut hist = vec![Ch::new(); 17];
    for m in 0..65536usize {
        let mut w = [0; 5];
        for (i, &x) in masks.iter().enumerate() {
            if m >> i & 1 == 1 {
                w = sum(w, wt(x));
            }
        }
        plus(&mut hist[m.count_ones() as usize], w, 1);
    }
    let mut bins = M::<W, [[i64; 12]; 17]>::new();
    for (i, &(_, v)) in packs.iter().enumerate() {
        let mut s = Ch::from([(v, 1)]);
        if v[4] != 0 {
            let mut u = v;
            u[4] *= -1;
            s.insert(u, 1);
        }
        for (j, t) in hist.iter().enumerate() {
            for (u, n) in prod(&s, t) {
                bins.entry(u).or_default()[j][i] = n;
            }
        }
    }
    for (d, a, b) in left {
        let read = |v: &[i64; 12]| (0..12).map(|i| v[i] * a[i]).sum::<i64>();
        let mut src = M::<W, Ch>::new();
        for (w, t) in &rows {
            let m = read(t);
            if m == 0 {
                continue;
            }
            let mut s = Ch::new();
            back(*w, &mut s, -m, 0, &mut [0; 5]);
            for (u, n) in s {
                src.entry(u).or_default().insert(*w, n);
            }
        }
        let mut fails = vec![];
        for (u, t) in &src {
            let zero = read(&bins[u][8]);
            if t.values().any(|&n| n != 1) || u[4] != 0 {
                continue;
            }
            let mut r = 0;
            for v in t.keys() {
                if !t
                    .keys()
                    .any(|w| (0..5).map(|i| (w[i] - v[i]).abs()).sum::<i32>() == 2)
                {
                    r += 1;
                }
            }
            if r > zero {
                fails.push((*u, r, zero));
            }
        }
        let mm = [[2, 2, 2, 0, 0], [2, 2, 2, 2, 0], [3, 3, 1, 1, 1]].map(|w| read(&price(w)));
        let ok = mm.iter().all(|v| *v >= b[0]) && fails.is_empty();
        let site = src
            .get(&[0; 5])
            .map(|t| t.iter().map(|(w, n)| (w[0] / 2, *n)).collect::<Vec<_>>());
        println!(
            "{d} {} {:?} {:?} sing {:?} zero {} fail {} {:?}",
            if ok { "yes" } else { "no" },
            b,
            mm,
            site,
            read(&bins[&[0; 5]][8]),
            fails.len(),
            fails.first()
        );
    }
}
