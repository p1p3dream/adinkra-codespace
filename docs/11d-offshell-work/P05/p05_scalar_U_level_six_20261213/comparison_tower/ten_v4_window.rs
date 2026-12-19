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
    type V = [i64; 4];
    fn branches(t: V) -> Vec<V> {
        let mut b = vec![];
        for a in (t[1]..=t[0]).step_by(2) {
            for c in (t[2]..=t[1]).step_by(2) {
                for d in (t[3]..=t[2]).step_by(2) {
                    for e in (t[3] % 2..=t[3]).step_by(2) {
                        b.push([a, c, d, e]);
                    }
                }
            }
        }
        b
    }

    fn opts(a: &Table, n: i64) -> Vec<(usize, i64, Vec<usize>)> {
        let mut v = vec![];
        for (i, w) in a.keys.iter().enumerate().filter(|(_, w)| w[0] == n) {
            let t = w[1..].try_into().unwrap();
            let mut ids = vec![];
            for [p, q, r, s] in branches(t) {
                let Ok(id) = a.keys.binary_search(&[n, p, q, r, s]) else {
                    ids.clear();
                    break;
                };
                ids.push(id)
            }
            if !ids.is_empty() {
                let cost = ids.iter().map(|&i| dimension(a.keys[i])).sum::<i64>();
                if cost < LIM {
                    v.push((i, cost, ids));
                }
            }
        }
        v
    }
    const LIM: i64 = 65537;
    pub fn run() {
        let a = data();
        let tops = opts(&a, 6);
        let delta = opts(&a, 5);
        for s in [&tops, &delta] {
            for (id, c, keys) in s {
                println!("{id} {:?} {c} {keys:?}", a.keys[*id]);
            }
        }
        for base in [vec![46], vec![44, 45]] {
            let price = |v: &[usize]| {
                v.iter()
                    .map(|&i| tops.iter().find(|r| r.0 == i).unwrap().1)
                    .sum::<i64>()
            };
            let d = |i| delta.iter().find(|r| r.0 == i).unwrap().1;
            let p = price(&base);
            println!(
                "base {base:?} {p} plus W {} V3 {} V4 {} W+Z {}",
                p + d(29),
                p + d(30),
                p + d(31),
                p + d(29) + d(28)
            );
            assert!(p + d(30) > 51809 && p + d(29) + d(28) >= 51809);
            assert!(p + d(31) + price(&[44]) > 51809);
            assert!(p + d(31) + d(28) > 51809);
        }
        for (supp, j) in [(19, 1), (19, 2), (19, 3), (19, 4), (15, 1), (15, 2)] {
            for log in [
                include_str!("ten_d14_direct.log"),
                include_str!("ten_d14_control.log"),
            ] {
                let mut n = 0;
                for l in log
                    .lines()
                    .filter(|l| l.starts_with(&format!("support {supp} V{j} ")))
                {
                    let z = nums(l);
                    assert_eq!(z.len(), 6);
                    assert_eq!(z[3], z[5]);
                    if supp == 19 && j == 2 {
                        assert_eq!(z[4], z[5])
                    }
                    n += 1;
                }
                assert_eq!(n, 2);
            }
        }
        println!("6 joint checks at both heads and both primes; F2 full for support 19");
    }
}
fn main() {
    check::run()
}
