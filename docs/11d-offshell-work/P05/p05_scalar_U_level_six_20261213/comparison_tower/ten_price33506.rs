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
    const LIM: i64 = 33506;
    pub fn run() {
        let a = data();
        for n in 5..=11 {
            let tops = opts(&a, n);
            let below = opts(&a, n - 1);
            for &(i, c, ref ids) in &tops {
                if [27, 28, 42, 43].contains(&i) {
                    continue;
                }
                let t = a.keys[i][1];
                if t == n {
                    continue;
                }
                let valid = |j: usize| t <= n - 6 || a.keys[j][1] > t;
                let mut pairs: Vec<_> = if n % 2 == 0 {
                    below
                        .iter()
                        .filter(|(j, d, _)| valid(*j) && c + d < LIM)
                        .map(|(j, d, _)| (*j, *d + c))
                        .collect()
                } else {
                    a.keys
                        .iter()
                        .enumerate()
                        .filter(|(j, w)| w[0] == n - 1 && valid(*j) && c + dimension(**w) < LIM)
                        .map(|(j, w)| (j, dimension(*w) + c))
                        .collect()
                };
                pairs.sort_by_key(|k| k.1);
                if !pairs.is_empty() {
                    println!("n{n} type {i} cost {c} ids {ids:?} sum {pairs:?}");
                }
            }
        }
        for n in 4..=8 {
            println!(
                "cheap n{n} {:?}",
                a.keys
                    .iter()
                    .enumerate()
                    .filter(|(_, w)| w[0] == n && dimension(**w) < LIM)
                    .map(|(i, w)| (i, dimension(*w)))
                    .collect::<Vec<_>>()
            )
        }
        for (n, id) in [(7, 77usize), (8, 104)] {
            let m = n + 8;
            let g = |j: usize| {
                let mut k = [14, 0, 0, 0, 0];
                k[1..1 + j].fill(2);
                a.rows[&k]
            };
            let v = a.rows[&[13, 3, 3, 1, 1]];
            for (i, &w) in a
                .keys
                .iter()
                .enumerate()
                .filter(|(i, w)| *i <= id && dimension(**w) < LIM)
            {
                let a2 = g(2)[i];
                let a3 = g(3)[i];
                let a4 = g(4)[i];
                let rho = v[i] - a2 - a3 - a4;
                let b3 = a.rows[&[13, 3, 3, 3, 1]][i];
                if a2 != 0 || a3 != 0 || a4 != 0 || rho != 0 || b3 != 0 {
                    println!("m{m} i{i} [{a2},{a3},{a4}] rho {rho} b3 {b3}")
                }
                if w[0] < 5 {
                    assert_eq!((a2, a3, a4, rho), (0, 0, 0, 0));
                }
            }
        }
        for j in 12..=31 {
            let slice: Vec<_> = a
                .rows
                .iter()
                .filter(|(w, r)| w[0] == 12 && r[j] != 0)
                .map(|(w, r)| (*w, r[j]))
                .collect();
            println!("height12 {j} {slice:?}")
        }
    }
}
fn main() {
    check::run()
}
