use std::collections::BTreeMap;
type W = [i32; 4];
type Ch = BTreeMap<W, i32>;
fn add(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn put(c: &mut Ch, w: W, x: i32) {
    *c.entry(w).or_default() += x;
}
fn fold(mut w: W) -> Option<(W, i32)> {
    let mut s = 1;
    for i in 0..4 {
        if w[i] == 0 {
            return None;
        }
        if w[i] < 0 {
            w[i] = -w[i];
            s = -s;
        }
        for j in (1..=i).rev() {
            if w[j] == w[j - 1] {
                return None;
            }
            if w[j] < w[j - 1] {
                break;
            }
            w.swap(j, j - 1);
            s = -s;
        }
    }
    Some((add(w, [-7, -5, -3, -1]), s))
}
fn main() {
    let weights = include_str!("../mixed/sieve.log")
        .lines()
        .filter(|l| l.starts_with("weights"))
        .map(|l| nums(l))
        .collect::<Vec<_>>();
    let vec9: Vec<W> = (0..9)
        .map(|i| {
            std::array::from_fn(|j| {
                if i / 2 == j {
                    2 - 4 * (i % 2) as i32
                } else {
                    0
                }
            })
        })
        .collect();
    let mut part = [vec![], vec![], vec![]];
    for i in 0..9 {
        for j in i..9 {
            if i + j != 16 {
                part[0].push(add(vec9[i], vec9[j]));
            }
            if j > i {
                for k in j + 1..9 {
                    part[1].push(add(add(vec9[i], vec9[j]), vec9[k]));
                }
            }
        }
        if i != 8 {
            for j in 0..16 {
                part[2].push(add(
                    vec9[i],
                    std::array::from_fn(|r| 1 - 2 * ((j >> r) & 1)),
                ));
            }
        }
    }
    let mut lim = [Ch::new(), Ch::new(), Ch::new()];
    let top = [[4, 0, 0, 0], [2, 2, 2, 0], [3, 1, 1, 1]];
    for omit in 0..3 {
        for i in 0..3 {
            for j in 0..3 {
                if omit == i || omit == j {
                    continue;
                }
                for &v in &part[i] {
                    if let Some((w, s)) = fold(add(add(top[j], [7, 5, 3, 1]), v)) {
                        put(&mut lim[omit], w, s);
                    }
                }
            }
        }
    }
    let mut t = 0;
    let mut left = 0;
    let mut bins = BTreeMap::new();
    for l in include_str!("one_side.log")
        .lines()
        .filter(|l| l.starts_with("pass "))
    {
        let z = nums(l);
        if z[15] == 0 || (0..=8).any(|k| !(0..15).any(|i| weights[i][5] == k && z[i + 1] != 0)) {
            continue;
        }
        t += 1;
        let mut missing = Ch::new();
        for i in 0..15 {
            let w = &weights[i];
            let count = if w[5] == 8 { 1 } else { 2 } - z[i + 1] * if w[4] == 0 { 1 } else { 2 };
            assert!(count >= 0);
            let mut x = [0; 4];
            fn branch(j: usize, w: &[i32], x: &mut W, c: &mut Ch, count: i32) {
                if j == 4 {
                    put(c, *x, count);
                    return;
                }
                for q in (w[j + 1]..=w[j]).step_by(2) {
                    x[j] = q;
                    branch(j + 1, w, x, c, count);
                }
            }
            branch(0, w, &mut x, &mut missing, count);
        }
        let fits = (0..3)
            .filter(|&i| {
                missing
                    .iter()
                    .all(|(w, m)| *m <= *lim[i].get(w).unwrap_or(&0))
            })
            .map(|i| [44, 84, 128][i])
            .collect::<Vec<_>>();
        if !fits.is_empty() {
            left += 1;
        }
        *bins.entry(fits).or_insert(0) += 1;
    }
    println!("omitted-character test, {t} height-eight inventories: {bins:?}, survive {left}, cumulative {}",141-t+left);
    assert_eq!((t, left), (36, 13));
}
fn nums(s: &str) -> Vec<i32> {
    s.split(|c: char| !c.is_ascii_digit())
        .filter_map(|x| x.parse().ok())
        .collect()
}
