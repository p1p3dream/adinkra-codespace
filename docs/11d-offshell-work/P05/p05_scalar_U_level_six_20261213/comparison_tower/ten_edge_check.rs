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
    if dim(w) > 509 * (1 + (w[4] != 0) as i64) {
        return;
    }
    if w[4] >= 0 && dim(w) <= 509 {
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
    println!("complete {s:?}");
    assert_eq!(s.len(), 11);
    let (_, p) = prices();
    let mut rows = M::<Vec<i64>, W>::new();
    let mut by_weight = M::new();
    for (&w, v) in &p {
        let cost = s
            .iter()
            .map(|(_, u)| v.get(u).copied().unwrap_or(0))
            .collect::<Vec<_>>();
        rows.insert(cost.clone(), w);
        by_weight.insert(w, cost);
    }
    let mut sets = vec![(0, vec![])];
    for &(d, _) in &s {
        let mut next = vec![];
        for (q, v) in sets {
            for m in 0..=(509 - q) / d {
                let mut w = v.clone();
                w.push(m);
                next.push((q + m * d, w));
            }
        }
        sets = next;
    }
    sets.retain(|(n, _)| *n > 0);
    println!("inventories {}", sets.len());
    let read = |r: &[i64], v: &[i64]| r.iter().zip(v).map(|(x, y)| x * y).sum::<i64>();
    loop {
        let (r, w) = rows
            .iter()
            .max_by_key(|(r, _)| sets.iter().filter(|(_, v)| read(r, v) < 0).count())
            .unwrap();
        let old = sets.len();
        sets.retain(|(_, v)| read(r, v) >= 0);
        if old == sets.len() {
            break;
        }
        println!("use {w:?} {r:?}, left {}", sets.len());
    }
    sets.sort();
    let mut left = vec![];
    for (n, v) in sets {
        if n < 331 {
            continue;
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
        .map(|w| read(&by_weight[&w], &v));
        if h[0] > h[3] || h[1] > h[2] || h[4].max(h[5]) < 2 {
            continue;
        }
        println!("D{n}: {h:?}");
        let mut sing = vec![];
        for (u, z) in &by_weight {
            if u[1] == 0 {
                for _ in 0..read(z, &v) {
                    sing.push(u[0] / 2);
                }
            }
        }
        let m = [[2, 2, 2, 0, 0], [2, 2, 2, 2, 0]].map(|w| read(&by_weight[&w], &v));
        println!("  singlets {sing:?} pairs {m:?}");
        left.push(n);
        let mut a = v;
        a.push(0);
        let line = format!("{n} {a:?} => {h:?}");
        assert!(include_str!("ten_band.log").lines().any(|l| l == line));
    }
    assert_eq!(
        left,
        [
            341, 352, 352, 363, 372, 383, 440, 450, 451, 461, 472, 472, 483, 485, 486, 492, 495,
            496, 497, 503, 506, 508, 508, 509
        ]
    );
    println!("509 size: {}", 509 * 65536);
}
