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
    const LIM: i64 = 40000;

    fn go(a: &Table, x: &mut Row, i: usize, s: i64, b: usize, v: &mut M<String, i64>) {
        if i >= 27 {
            let row = |w| {
                a.rows.get(&w).map_or(0, |r| {
                    r.iter().zip(x.iter()).map(|(a, b)| a * b).sum::<i64>()
                })
            };
            let high = [
                [4, 0, 0, 0],
                [4, 2, 0, 0],
                [4, 2, 2, 0],
                [4, 2, 2, 2],
                [4, 4, 0, 0],
                [4, 4, 2, 0],
                [4, 4, 2, 2],
                [4, 4, 4, 0],
                [4, 4, 4, 2],
                [4, 4, 4, 4],
            ]
            .map(|[i, j, k, l]| row([12, i, j, k, l]));
            if high.iter().any(|&z| z < 0) || x[17..27].iter().sum::<i64>() == 0 {
                return;
            }
            let k = format!("{b} {:?} {:?}", &x[17..27], high);
            v.entry(k).and_modify(|p| *p = s.min(*p)).or_insert(s);
            return;
        }
        let d = dimension(a.keys[i]);
        for t in 0..=(LIM - 1 - s) / d {
            x[i] = t;
            go(a, x, i + 1, s + d * t, b, v);
        }
        x[i] = 0;
    }
    pub fn run() {
        let a = data();
        let mut v = M::new();
        for (b, ids, s) in [
            (0, vec![28, 29], 24992),
            (1, vec![27, 28, 28, 29], 33824),
            (2, vec![30, 31], 32736),
        ] {
            let mut x = [0; N];
            for i in ids {
                x[i] += 1
            }
            go(&a, &mut x, 17, s, b, &mut v);
        }
        for (k, s) in v {
            println!("{k} {s}")
        }
    }
}
fn main() {
    check::run()
}
