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
    pub fn run() {
        let table = data();
        for n in 3..=11 {
            let mut v = vec![];
            for (i, k) in table.keys.iter().enumerate().filter(|(_, w)| w[0] == n) {
                let t: V = k[1..].try_into().unwrap();
                if t[0] == n || (n == 4 && i != 16) || (n == 5 && i == 27) || (n == 6 && i <= 43) {
                    continue;
                }
                let mut ids = vec![];
                let mut cost = 0;
                for [a, b, c, d] in branches(t) {
                    let w = [n, a, b, c, d];
                    let Ok(j) = table.keys.binary_search(&w) else {
                        cost = i64::MAX / 2;
                        break;
                    };
                    cost += dimension(w);
                    ids.push(j);
                }
                if cost > 10000000 {
                    continue;
                }
                let min = if t[0] > n - 6 { t[0] + 1 } else { 0 };
                let neighbour = table
                    .keys
                    .iter()
                    .enumerate()
                    .filter(|(_, w)| w[0] == n - 1 && w[1] >= min)
                    .map(|(j, &w)| (dimension(w), j))
                    .min();
                if let Some((c, j)) = neighbour {
                    ids.push(j);
                    let mut fill: Vec<_> = table
                        .keys
                        .iter()
                        .enumerate()
                        .filter(|(l, w)| !ids.contains(l) && w[0] <= n)
                        .map(|(_, &w)| dimension(w))
                        .collect();
                    fill.sort();
                    v.push((
                        cost + c
                            + fill
                                .iter()
                                .take(8usize.saturating_sub(ids.len()))
                                .sum::<i64>(),
                        i,
                        ids,
                    ));
                }
            }
            v.sort();
            println!("n {n} {} first {:?}", v.len(), &v[..v.len().min(3)]);
        }
    }
}
fn main() {
    check::run()
}
