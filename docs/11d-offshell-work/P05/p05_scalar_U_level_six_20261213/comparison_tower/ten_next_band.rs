include!("c1_layer.rs");
fn dim(w: W) -> i64 {
    let r = [8i128, 6, 4, 2, 0];
    let mut a = 1;
    let mut b = 1;
    for i in 0..5 {
        for j in i + 1..5 {
            a *= (w[i] as i128 + r[i]).pow(2) - (w[j] as i128 + r[j]).pow(2);
            b *= r[i] * r[i] - r[j] * r[j];
        }
    }
    assert_eq!(a % b, 0);
    (a / b) as i64 * if w[4] == 0 { 1 } else { 2 }
}
// Iterate all Dynkin labels until the individual dimension (not the pair) is too large.
fn visit(w: W, i: usize, s: &mut S<(i64, W)>) {
    if dim(w) > 659 * (1 + (w[4] != 0) as i64) {
        return;
    }
    if w[4] >= 0 && dim(w) <= 659 {
        s.insert((dim(w), w));
    }
    let a = [
        [2, 0, 0, 0, 0],
        [2, 2, 0, 0, 0],
        [2, 2, 2, 0, 0],
        [1, 1, 1, 1, -1],
        [1; 5],
    ];
    for j in i..5 {
        visit(std::array::from_fn(|t| w[t] + a[j][t]), j, s);
    }
}
fn main() {
    let mut s = S::new();
    visit([0; 5], 0, &mut s);
    let pk = s.into_iter().collect::<Vec<_>>();
    assert_eq!(pk.len(), 11);
    let mut rows = M::new();
    for (&w, v) in &prices().1 {
        let c: [i64; 11] = std::array::from_fn(|i| v.get(&pk[i].1).copied().unwrap_or(0));
        rows.insert(w, c);
    }
    let mut prices = vec![];
    for w in [[4, 2, 0, 0, 0], [4, 4, 0, 0, 0], [6, 6, 0, 0, 0]] {
        prices.push(rows[&w]);
    }
    prices.extend(rows.values().copied().collect::<S<_>>());
    fn walk(pk: &[(i64, W)], a: &mut [i64; 11], left: i64, cb: &mut impl FnMut(&[i64; 11])) {
        let i = pk.len() - 1;
        if i == 0 {
            a[0] = left;
            cb(a);
            return;
        }
        for j in 0..=left / pk[i].0 {
            a[i] = j;
            walk(&pk[..i], a, left - j * pk[i].0, cb);
        }
    }
    let mut total = 0;
    let mut left = vec![];
    for d in 510..=659 {
        walk(&pk, &mut [0; 11], d, &mut |a| {
            total += 1;
            let read = |c: &[i64; 11]| (0..11).map(|j| a[j] * c[j]).sum::<i64>();
            if prices.iter().any(|c| read(c) < 0) {
                return;
            }
            let h = [
                [0; 5],
                [2, 0, 0, 0, 0],
                [3, 1, 1, 1, 1],
                [1; 5],
                [3, 3, 1, 1, 1],
                [3; 5],
                [4; 5],
                [2; 5],
                [4, 4, 4, 4, 2],
            ]
            .map(|w| read(&rows[&w]));
            if h[0] > h[3] || h[1] > h[2] || h[4].max(h[5]) < 2 {
                return;
            }
            let mut b = a.to_vec();
            b.push(0);
            left.push(format!("{d} {b:?} => {h:?}"));
            let m = [
                [2, 2, 2, 0, 0],
                [2, 2, 2, 2, 0],
                [4, 4, 0, 0, 0],
                [3, 3, 3, 1, 1],
            ]
            .map(|w| read(&rows[&w]));
            let mut sing = vec![];
            for (u, c) in &rows {
                if u[1] == 0 {
                    for _ in 0..read(c) {
                        sing.push(u[0] / 2);
                    }
                }
            }
            println!("{d} {a:?} m {h:?} pairs/1144/3520 {m:?} sing {sing:?}");
        });
    }
    left.sort();
    let mut expected = include_str!("ten_band.log")
        .lines()
        .skip(2)
        .filter(|s| (510..=659).contains(&nums(s)[0]))
        .map(String::from)
        .collect::<Vec<_>>();
    expected.sort();
    assert_eq!(left, expected);
    println!("{total} cases, {} matches", left.len());
}
