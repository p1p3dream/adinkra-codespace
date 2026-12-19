#![allow(dead_code)]
include!("algebra.inc");
fn gcd(mut x: i128, mut y: i128) -> i128 {
    while y != 0 {
        (x, y) = (y, x % y)
    }
    x.abs()
}
fn solve(rows: impl IntoIterator<Item = Vec<i128>>, n: usize) -> (usize, bool) {
    let mut piv = Fmap::<usize, Vec<i128>>::new();
    for mut row in rows {
        for i in 0..=n {
            if row[i] == 0 {
                continue;
            }
            if let Some(p) = piv.get(&i) {
                let a = row[i];
                for j in i..=n {
                    row[j] = row[j] * p[i] - a * p[j];
                }
                let d = row.iter().fold(0, |a, &x| gcd(a, x));
                if d > 0 {
                    for h in &mut row {
                        *h /= d;
                    }
                }
            } else {
                if i == n {
                    return (piv.len(), false);
                }
                piv.insert(i, row);
                break;
            }
        }
    }
    (piv.len(), true)
}
fn main() {
    let a = 3u32;
    for (allowed, den, weights) in [
        (vec![0, 2, 3], 4, vec![4i128, 1, 1]),
        (vec![1, 2, 4], 14, vec![11i128, 6, 2, -1]),
    ] {
        let mut channels = Fmap::<(u32, u32), Vec<u32>>::new();
        for j in 0..512u32 {
            let m = j ^ a;
            if allowed.contains(&j.count_ones()) && [2, 3].contains(&(m.count_ones() % 4)) {
                channels
                    .entry((j.count_ones(), (j & a).count_ones()))
                    .or_default()
                    .push(m);
            }
        }
        let mut rows = vec![];
        for g in (0u32..512).filter(|m| [0, 1, 4].contains(&m.count_ones())) {
            let mut row = vec![];
            for v in channels.values() {
                row.push(
                    v.iter()
                        .map(|m| {
                            (-1i128).pow(m.count_ones() * g.count_ones() - (m & g).count_ones())
                        })
                        .sum::<i128>(),
                );
            }
            row.push(if g == 0 { 15 } else { -1 });
            rows.push(row);
        }
        let n = channels.len();
        assert_eq!(n, weights.len());
        let r = solve(rows.clone(), n);
        println!(
            "{allowed:?} keys {:?}, rank {r:?} first rows {:?}",
            channels.keys(),
            &rows[..4]
        );
        assert_eq!(r, (n, true));
        for i in 0..n {
            let mut w = weights.clone();
            w[i] += 1;
            assert!(rows
                .iter()
                .any(|x| x.iter().zip(&w).map(|(a, b)| a * b).sum::<i128>() != den * x[n]));
        }
        for x in &rows {
            assert_eq!(
                x.iter().zip(&weights).map(|(a, b)| a * b).sum::<i128>(),
                den * x[n]
            );
        }
        println!(
            "{} symmetric axes: d={weights:?}/{den}, all unit mutations rejected",
            rows.len()
        );
    }
}
