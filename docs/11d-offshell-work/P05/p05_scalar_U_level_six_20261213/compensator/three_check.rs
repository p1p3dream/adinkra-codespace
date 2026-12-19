#[allow(dead_code)]
mod audit {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/audit.rs");
    fn d_highest(a: W) -> Option<(W, i64)> {
        let mut w = a.map(i32::abs);
        let mut sign = 1;
        for i in 1..5 {
            for j in (1..=i).rev() {
                if w[j - 1] == w[j] {
                    return None;
                }
                if w[j - 1] > w[j] {
                    break;
                }
                w.swap(j, j - 1);
                sign *= -1;
            }
        }
        if a.iter().filter(|&&x| x < 0).count() % 2 == 1 {
            w[4] *= -1;
        }
        Some((plus(w, [-8, -6, -4, -2, 0]), sign))
    }
    fn product(s: &C, w: W) -> C {
        let mut d = C::new();
        for (&v, &n) in s {
            if let Some((u, k)) = d_highest(plus(plus(w, [8, 6, 4, 2, 0]), v)) {
                put(&mut d, u, n * k)
            }
        }
        assert!(d.values().all(|&x| x >= 0));
        d
    }
    // For strict positivity at the first six rows, use Fourier-Motzkin
    // with strict flags and variables normalized to (1,b,c).
    use std::collections::BTreeSet as Set;
    type R = [i64; 3];
    fn possible(mut rows: Set<(R, bool)>) -> bool {
        for i in [2, 1] {
            let mut out = Set::new();
            for &(p, k) in &rows {
                if p[i] == 0 {
                    out.insert((p, k));
                }
                if p[i] <= 0 {
                    continue;
                }
                for &(q, l) in &rows {
                    if q[i] < 0 {
                        let t: R = std::array::from_fn(|j| p[i] * q[j] - q[i] * p[j]);
                        if t.iter().all(|&v| v <= 0) && (k || l || t != [0; 3]) {
                            return false;
                        }
                        out.insert((t, k || l));
                    }
                }
            }
            rows = out;
        }
        rows.iter().all(|(q, f)| q[0] >= i64::from(*f))
    }
    pub fn run() {
        let mut s = C::new();
        put(&mut s, [0; 5], 1);
        for i in (0u32..32).filter(|a| a.count_ones() % 2 == 0) {
            let u = std::array::from_fn(|j| 1 - 2 * ((i >> j) & 1) as i32);
            for (w, n) in s.clone() {
                put(&mut s, plus(w, u), n)
            }
        }
        let anchors = product(&s, [0; 5])
            .into_iter()
            .filter(|(k, v)| *v > 0 && k[4] >= 0)
            .map(|(k, _)| k)
            .collect::<Set<_>>();
        assert_eq!(anchors.len(), 15);
        let mut cols = Map::new();
        let mut need = Map::new();
        for i in 0..10000 {
            let t: [i32; 4] = std::array::from_fn(|j| i / 10i32.pow(j as u32) % 10);
            if t.windows(2).any(|p| p[0] < p[1] || (p[0] - p[1]) % 2 != 0) {
                continue;
            }
            for n in (t[0]..=18).step_by(2) {
                if n >= 10 && t[0] > 5 {
                    continue;
                }
                let v = [n, t[0], t[1], t[2], t[3]];
                let mut p = product(&s, v);
                if t[3] > 0 {
                    let mut w = v;
                    w[4] *= -1;
                    for (j, k) in product(&s, w) {
                        put(&mut p, j, k)
                    }
                }
                let f = lift(p);
                let neg = f
                    .iter()
                    .filter(|(w, k)| **w != [2, 2, 0, 0, 0] && **k < 0)
                    .map(|(&w, _)| w)
                    .collect::<Vec<_>>();
                assert!(neg.iter().all(|w| w[0] >= n - 10));
                if anchors.contains(&v) {
                    assert!(neg.iter().any(|w| w[0] <= 7))
                }
                need.insert(v, neg);
                cols.insert(v, f);
            }
        }
        let mut count = 0;
        let mut live = 0;
        let mut rec = Set::new();
        for line in include_str!("three.log")
            .lines()
            .filter(|s| s.starts_with("types "))
        {
            let a = line
                .split(" rays")
                .next()
                .unwrap()
                .split(|c: char| !c.is_ascii_digit())
                .filter_map(|x| x.parse::<i32>().ok())
                .collect::<Vec<_>>();
            let mut types: Vec<W> = a.chunks(5).map(|u| u.try_into().unwrap()).collect();
            types.sort();
            assert!(rec.insert(types));
        }
        for &x in &anchors {
            for &y in cols.keys() {
                if y == x {
                    continue;
                }
                for &z in cols
                    .range((std::ops::Bound::Excluded(y), std::ops::Bound::Unbounded))
                    .map(|(w, _)| w)
                {
                    if z == x || z[0] >= 10 && y[0] + 1 < z[0] {
                        continue;
                    }
                    let mut a = vec![x, y, z];
                    a.sort();
                    if a.iter().find(|v| anchors.contains(*v)) != Some(&x) {
                        continue;
                    }
                    count += 1;
                    let vals = [&cols[&x], &cols[&y], &cols[&z]];
                    let row = |w: W| vals.map(|f| f.get(&w).copied().unwrap_or(0));
                    if a.iter()
                        .any(|u| need[u].iter().any(|&w| row(w).iter().all(|&c| c <= 0)))
                    {
                        continue;
                    }
                    let mut tests =
                        Set::from([([1, 0, 0], true), ([0, 1, 0], true), ([0, 0, 1], true)]);
                    for w in [[4, 0, 0, 0, 0], [2, 2, 2, 0, 0], [3, 1, 1, 1, 1]] {
                        tests.insert((row(w), true));
                    }
                    for u in &a {
                        for &w in &need[u] {
                            tests.insert((row(w), false));
                        }
                    }
                    if possible(tests) {
                        assert!(rec.remove(&a), "{a:?}");
                        live += 1;
                    }
                }
            }
        }
        assert!(rec.is_empty());
        assert_eq!(live, 14);
        println!("expanded tail alphabet: {} labels; {count} unordered triples; all {live} matched using strict elimination",cols.len());
    }
}
fn main() {
    audit::run()
}
