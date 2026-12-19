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
        if c + unused.iter().take(8usize.saturating_sub(k)).sum::<i64>() >= 16224 {
            return "fill";
        }
        match n {
            5 => {
                let z = x[28];
                let s = x[27] - z;
                assert!(z > 0 && s >= 0 && top.len() == 1 + usize::from(s > 0));
                if b([12, 4, 2, 2, 0]) == z && b([12, 4, 2, 2, 2]) == z {
                    return "two tight hooks";
                }
                assert_eq!((z, s, x[19]), (1, 0, 1));
                assert_eq!(b([12, 2, 2, 2, 0]), 0);
                assert_eq!(b([12, 2, 2, 2, 2]), 1);
                "G3 gap"
            }
            6 => {
                let t = x[44];
                assert!(t > 0 && x[43] >= t);
                assert_eq!(b([13, 3, 3, 1, 1]), t);
                assert!(u.keys().all(|w| w[1..] == [1, 1, 1, 1]
                    || w[1..] == [3, 1, 1, 1]
                    || w[1..] == [3, 3, 1, 1]));
                "short G2"
            }
            7 => {
                let t = x[77];
                let (u1, u2, u3, u4) = (
                    b([14, 2, 0, 0, 0]),
                    b([14, 2, 2, 0, 0]),
                    b([14, 2, 2, 2, 0]),
                    b([14, 2, 2, 2, 2]),
                );
                if u4 == t {
                    assert!(u3 < 2 * t || u2 < t);
                    "tight G4"
                } else {
                    assert!(u3 == 0 && u1 == 0);
                    "missing G1,G3"
                }
            }
            8 => {
                if x[105] > 0 {
                    assert!(b([15, 3, 1, 1, 1]) < 2 * x[105]);
                    return "short vector";
                }
                let d = x[104];
                assert!(d > 0 && d < 16 && u.len() == 1);
                let p = layers(a, 14, x);
                let g = |w| at(&p, w);
                if g([14, 2, 2, 2, 0]) + g([14, 2, 2, 2, 2]) < 2 * (d + x[77]) {
                    "singlet 34"
                } else {
                    assert!(g([14, 2, 2, 0, 0]) < 2 * d);
                    "singlet 2"
                }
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
        for v in 0..=a.cap[i].min((16223 - cost) / d) {
            x[i] = v;
            walk(a, n, x, &j[1..], cost + d * v, counts);
        }
        x[i] = 0;
    }
    pub fn run() {
        let a = data();
        for (n, peak) in [(5, 28usize), (6, 44), (7, 77), (8, 104), (8, 105)] {
            let mut x = [0; N];
            x[peak] = 1;
            let mut ids: Vec<_> = a
                .keys
                .iter()
                .enumerate()
                .filter(|(i, w)| {
                    w[0] >= n - if n == 8 { 2 } else { 1 } && *i <= peak && dimension(**w) < 16224
                })
                .map(|(i, _)| i)
                .collect();
            ids.reverse();
            let mut counts = M::new();
            // Enumerate only extra copies of the forced peak.
            for t in 1..=a.cap[peak].min(16223 / dimension(a.keys[peak])) {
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
