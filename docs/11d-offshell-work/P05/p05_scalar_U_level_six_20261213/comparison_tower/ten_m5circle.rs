// Rank-one character tests, indexing ten_m5flat.log (one-based).
fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.abs()
}
fn profile(m: &[i64], u: i64, n: i64) -> Vec<i64> {
    let mut x: Vec<_> = m
        .iter()
        .map(|t| {
            let s = (t * u) % n;
            s.min(n - s)
        })
        .collect();
    x.sort();
    x
}
fn det(a: &[[i64; 5]; 4]) -> i64 {
    let mut ans = 0;
    for i in 1..5 {
        for j in 1..5 {
            for k in 1..5 {
                if i == j || i == k || k == j {
                    continue;
                }
                let l = 10 - i - j - k;
                let p = [i, j, k, l];
                let mut v = 1;
                for t in 0..4 {
                    v *= a[t][p[t]];
                    for u in 0..t {
                        if p[u] > p[t] {
                            v = -v;
                        }
                    }
                }
                ans += v;
            }
        }
    }
    ans
}
fn main() {
    let mut cnt = 0;
    let mut miss = 0;
    for (idx, l) in include_str!("ten_m5flat.log").lines().enumerate() {
        if !l.starts_with("k1 ") {
            continue;
        }
        let a: Vec<_> = l
            .split("rows=")
            .nth(1)
            .unwrap()
            .split(|c| ", []".contains(c))
            .filter_map(|x| x.parse::<i64>().ok())
            .collect();
        let mut m = vec![];
        for k in 1..=64 {
            if (0..4).all(|i| k * a[i * 5 + 4] % a[i * 6] == 0) {
                m = (0..4)
                    .map(|i| (k * a[i * 5 + 4] / a[i * 6]).abs())
                    .collect();
                m.push(k);
                break;
            }
        }
        assert_eq!(m.len(), 5);
        assert_eq!(m.iter().copied().fold(0, gcd), 1);
        m.sort();
        let mut ns = vec![];
        for (p, n) in [
            (3, 3),
            (5, 5),
            (7, 7),
            (3, 9),
            (11, 11),
            (13, 13),
            (17, 17),
            (19, 19),
        ] {
            if m.iter().any(|&x| x % n == 0) {
                continue;
            }
            if !m.iter().any(|x| m.iter().any(|y| (x + y) % n == 0)) {
                continue;
            }
            let c = profile(&m, 1, n);
            if (2..=(n / 2)).any(|t| profile(&m, t, n) == c) {
                continue;
            }
            ns.push((p, n));
        }
        assert!(!ns.is_empty());
        cnt += 1;
        let mut rows = vec![];
        for v in 1..243 {
            let mut z = v;
            let r: [i64; 5] = std::array::from_fn(|_| {
                let x = z % 3;
                z /= 3;
                [0, 1, -1][x]
            });
            if r.iter().find(|&&y| y != 0) == Some(&1)
                && r.iter().zip(&m).map(|(x, y)| x * y).sum::<i64>() == 0
            {
                rows.push(r);
            }
        }
        let mut ind = std::collections::BTreeSet::new();
        for i in 0..rows.len() {
            for j in 0..i {
                for k in 0..j {
                    for b in 0..k {
                        let r = [rows[i], rows[j], rows[k], rows[b]];
                        if !r
                            .iter()
                            .any(|a| a.iter().filter(|&&t| t != 0).count() % 2 == 1)
                        {
                            continue;
                        }
                        let d = det(&r).abs();
                        if d == 0 {
                            continue;
                        }
                        assert_eq!(d % m[0], 0);
                        ind.insert(d / m[0]);
                    }
                }
            }
        }
        assert!(!ind.is_empty());
        let fail = ind.iter().any(|d| ns.iter().all(|(p, _)| d % p == 0));
        miss += fail as usize;
        println!(
            "{} line {} {:?} {:?} index {:?}",
            if fail { "check" } else { "pass" },
            idx + 1,
            m,
            ns,
            ind
        );
    }
    println!("{cnt} circles, {miss} index exceptions");
}
