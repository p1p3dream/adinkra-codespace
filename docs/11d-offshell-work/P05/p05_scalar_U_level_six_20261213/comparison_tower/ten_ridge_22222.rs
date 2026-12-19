mod check {
    include!("ten_sparse.rs");
    fn dimension(w: W) -> i64 {
        let mut n = 1i128;
        let mut d = 1i128;
        for i in 0..5 {
            for j in i + 1..5 {
                for b in [1, -1] {
                    let r = (8 - 2 * i as i64) + b * (8 - 2 * j as i64);
                    n *= (w[i] + b * w[j] + r) as i128;
                    d *= r as i128;
                }
            }
        }
        assert_eq!(n % d, 0);
        (n / d) as i64 * if w[4] > 0 { 2 } else { 1 }
    }

    fn layers(a: &Table, n: i64, x: &Row) -> M<W, i64> {
        let mut r = M::new();
        for (w, c) in &a.rows {
            if w[0] != n {
                continue;
            }
            let d = c.iter().zip(x).map(|(u, v)| u * v).sum::<i64>();
            if d != 0 {
                r.insert(*w, d);
            }
        }
        r
    }
    fn decide(a: &Table, n: i64, x: &Row, c: i64) -> &'static str {
        let m = n + 8;
        let top = layers(a, m, x);
        let u = layers(a, m - 1, x);
        if top.values().chain(u.values()).any(|&d| d < 0) {
            return "negative";
        }
        let at = |row: &M<W, i64>, w: W| row.get(&w).copied().unwrap_or(0);
        let b = |w| at(&u, w);
        let k = x.iter().filter(|&&d| d > 0).count();
        let mut unused: Vec<_> = a
            .keys
            .iter()
            .enumerate()
            .filter(|(i, w)| w[0] <= n && x[*i] == 0)
            .map(|(_, &w)| dimension(w))
            .collect();
        unused.sort();
        if c + unused.iter().take(8usize.saturating_sub(k)).sum::<i64>() >= 22222 {
            return "fill";
        }
        match n {
            6 => {
                if !a
                    .keys
                    .iter()
                    .enumerate()
                    .any(|(i, w)| w[0] == 5 && w[1] >= 3 && x[i] > 0)
                {
                    return "ridge";
                }
                let (g, t) = (at(&top, [14, 2, 2, 0, 0]), at(&top, [14, 2, 2, 2, 0]));
                assert!(t + g > 0);
                assert!(top.keys().all(|w| w[4] == 0 && w[1] <= 2));
                let allowed = |w: &W| {
                    w[1..] == [1, 1, 1, 1]
                        || w[1..] == [3, 1, 1, 1]
                        || w[1..] == [3, 3, 1, 1]
                        || w[1..] == [3, 3, 3, 1]
                };
                if u.keys().any(|w| !allowed(w)) {
                    assert_eq!(
                        (x[32], g, t, b([13, 3, 1, 1, 1]), b([13, 3, 3, 1, 1])),
                        (1, 1, 0, 0, 1)
                    );
                    return "32 no Z";
                }
                assert_eq!(b([13, 3, 3, 1, 1]), t + g);
                assert_eq!(b([13, 3, 3, 3, 1]), t);
                if t > 0 {
                    assert_eq!(g, 0);
                    "G3 high tight"
                } else {
                    "G2 short"
                }
            }
            7 => {
                let t = x[77];
                let (u1, u2, u3, u4) = (
                    b([14, 2, 0, 0, 0]),
                    b([14, 2, 2, 0, 0]),
                    b([14, 2, 2, 2, 0]),
                    b([14, 2, 2, 2, 2]),
                );
                if u3 < t {
                    return "D3";
                }
                if u4 == t && (u3 < 2 * t || u2 < 2 * t) {
                    return "tight G4";
                }
                println!("remaining 7 {c} {t} {u1} {u2} {u3} {u4} {:?}", &x[42..=47]);
                "open 7"
            }
            8 | 10 => {
                if n == 8 && x[105] > 0 {
                    assert!(b([m - 1, 3, 1, 1, 1]) < 2 * x[105]);
                    return "short vector";
                }
                let d = at(&top, [m, 0, 0, 0, 0]);
                assert!(d > 0 && d < 16 && u.len() == 1);
                let d1 = b([m - 1, 1, 1, 1, 1]);
                let p = layers(a, m - 2, x);
                let g = |w| at(&p, w);
                if g([m - 2, 2, 2, 2, 0]) + g([m - 2, 2, 2, 2, 2]) < 2 * d1 {
                    "singlet 34"
                } else {
                    assert!(g([m - 2, 2, 2, 0, 0]) < 3 * d);
                    "singlet 2"
                }
            }
            9 => {
                assert!(
                    b([16, 2, 2, 0, 0]) + b([16, 2, 2, 2, 0]) + b([16, 2, 2, 2, 2]) < 4 * x[134]
                );
                "spin 234"
            }
            _ => unreachable!(),
        }
    }
    fn walk(
        a: &Table,
        n: i64,
        x: &mut Row,
        j: &[usize],
        cost: i64,
        counts: &mut M<&'static str, usize>,
    ) {
        if j.is_empty() {
            if !a
                .keys
                .iter()
                .enumerate()
                .any(|(i, w)| w[0] == n - 1 && x[i] != 0)
            {
                return;
            }
            let key = decide(a, n, x, cost);
            *counts.entry(key).or_default() += 1;
            return;
        }
        let i = j[0];
        let d = dimension(a.keys[i]);
        for v in 0..=a.cap[i].min((22221 - cost) / d) {
            x[i] = v;
            walk(a, n, x, &j[1..], cost + d * v, counts);
        }
        x[i] = 0;
    }
    pub fn run() {
        let a = data();
        for (n, peak) in [
            (6, 45usize),
            (7, 77),
            (8, 104),
            (8, 105),
            (9, 134),
            (10, 148),
        ] {
            let mut x = [0; N];
            x[peak] = 1;
            let mut ids: Vec<_> = a
                .keys
                .iter()
                .enumerate()
                .filter(|(i, w)| {
                    w[0] >= n - if n % 2 == 0 && n >= 8 { 2 } else { 1 }
                        && *i <= peak
                        && dimension(**w) < 22222
                })
                .map(|(i, _)| i)
                .collect();
            ids.reverse();
            let mut counts = M::new();
            // Enumerate only extra copies of the forced peak.
            for t in 1..=a.cap[peak].min(22221 / dimension(a.keys[peak])) {
                x[peak] = t;
                walk(
                    &a,
                    n,
                    &mut x,
                    &ids[1..],
                    t * dimension(a.keys[peak]),
                    &mut counts,
                );
            }
            println!("n {n} peak {peak} ids {ids:?} counts {counts:?}");
        }
    }
}
fn main() {
    check::run()
}
