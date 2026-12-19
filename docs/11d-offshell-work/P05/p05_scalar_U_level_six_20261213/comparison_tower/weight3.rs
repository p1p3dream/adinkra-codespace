use std::collections::BTreeMap;
type W = [i128; 5];
fn dim(w: W) -> i128 {
    let r = [9, 7, 5, 3, 1];
    let y: W = std::array::from_fn(|i| r[i] + w[i]);
    let (mut a, mut b) = (1, 1);
    for j in 0..5 {
        a *= y[j];
        b *= r[j];
        for i in 0..j {
            a *= y[i] * y[i] - y[j] * y[j];
            b *= r[i] * r[i] - r[j] * r[j];
        }
    }
    assert_eq!(a % b, 0);
    a / b
}
type Char = BTreeMap<W, i128>;
fn add(a: &mut Char, w: W, n: i128) {
    *a.entry(w).or_default() += n;
}
fn sum(k: &[(i128, &Char)]) -> Char {
    let mut a = Char::new();
    for &(n, c) in k {
        for (&w, &v) in c {
            add(&mut a, w, n * v);
        }
    }
    a.retain(|_, x| *x != 0);
    a
}
fn weight(x: W, y: W) -> W {
    std::array::from_fn(|j| x[j] + y[j])
}
fn fold(x: W) -> Option<(W, i128)> {
    let rho = [9, 7, 5, 3, 1];
    let mut w = weight(x, rho);
    let mut sign = 1;
    for i in 0..5 {
        if w[i] == 0 {
            return None;
        }
        if w[i] < 0 {
            sign = -sign;
            w[i] = -w[i];
        }
        for j in (1..=i).rev() {
            if w[j - 1] == w[j] {
                return None;
            }
            if w[j - 1] > w[j] {
                break;
            }
            w.swap(j - 1, j);
            sign = -sign;
        }
    }
    Some((std::array::from_fn(|i| w[i] - rho[i]), sign))
}
fn tensor(high: &Char, weights: &Char) -> Char {
    let mut a = Char::new();
    for (&h, &n) in high {
        for (&x, &m) in weights {
            if let Some((w, s)) = fold(weight(h, x)) {
                add(&mut a, w, s * n * m);
            }
        }
    }
    a.retain(|_, n| *n != 0);
    assert!(a.values().all(|&x| x > 0));
    assert_eq!(size(&a), size(high) * weights.values().sum::<i128>());
    a
}
fn size(r: &Char) -> i128 {
    r.iter().map(|(&w, n)| n * dim(w)).sum()
}
fn powers(ws: Vec<W>, ext: bool) -> Vec<Char> {
    let mut r = vec![Char::new(); 7];
    r[0].insert([0; 5], 1);
    for w in ws {
        for i in 1..=6 {
            let j = if ext { 7 - i } else { i };
            let (l, h) = r.split_at_mut(j);
            for (&x, &m) in &l[j - 1] {
                add(&mut h[0], weight(x, w), m);
            }
        }
    }
    r
}
fn chars(ws: &[W]) -> Char {
    ws.iter().map(|&x| (x, 1)).collect()
}
fn main() {
    let spin = (0..32)
        .map(|m| std::array::from_fn(|j| 1 - 2 * ((m >> j) & 1) as i128))
        .collect::<Vec<W>>();
    let v = (0..11)
        .map(|m| {
            std::array::from_fn(|j| {
                if m / 2 == j {
                    2 - 4 * (m % 2) as i128
                } else {
                    0
                }
            })
        })
        .collect::<Vec<W>>();
    let sym = powers(spin.clone(), false);
    let e = powers(spin, true);
    let v = powers(v, true);
    let g0 = chars(&[[0; 5]]);
    let g1 = chars(&[[1; 5]]);
    let g2 = chars(&[[2; 5], [2, 2, 0, 0, 0]]);
    let g3 = chars(&[[3; 5], [3, 3, 1, 1, 1]]);
    let g4 = chars(&[[4; 5], [4, 4, 2, 2, 2], [4, 4, 0, 0, 0]]);
    let g5 = chars(&[[5; 5], [5, 5, 3, 3, 3], [5, 5, 1, 1, 1]]);
    let metric = chars(&[[0; 5], [4, 0, 0, 0, 0], [2, 2, 2, 0, 0]]);
    let vector = chars(&[[2, 0, 0, 0, 0]]);
    let gauge = chars(&[[2, 2, 0, 0, 0], [2, 0, 0, 0, 0]]);
    let g6 = sum(&[
        (1, &tensor(&g0, &sym[6])),
        (-1, &tensor(&vector, &sym[4])),
        (1, &tensor(&gauge, &sym[2])),
        (-1, &tensor(&g1, &sym[1])),
        (-1, &metric),
    ]);
    assert!(g6.values().all(|&n| n > 0));
    println!("Gamma6 {g6:?} {}", size(&g6));
    let a = sum(&[
        (1, &tensor(&g3, &e[3])),
        (-1, &tensor(&g2, &e[4])),
        (1, &tensor(&g1, &e[5])),
        (-1, &tensor(&g0, &e[6])),
        (-1, &metric),
    ]);
    let b = sum(&[
        (1, &tensor(&g4, &e[2])),
        (-1, &tensor(&g5, &e[1])),
        (1, &g6),
    ]);
    assert_eq!(a, b);
    assert!(a.values().all(|&n| n > 0));
    let tail = tensor(&g4, &v[1]);
    let all = sum(&[(1, &a), (1, &tail)]);
    let mut hist = BTreeMap::new();
    for (&w, &n) in &all {
        let leading = a.get(&w).copied().unwrap_or(0);
        *hist.entry(n).or_insert(0) += 1;
        println!(
            "type {w:?} dim {} leading {leading} momentum {} total {n}",
            dim(w),
            n - leading
        );
    }
    assert_ne!(a, sum(&[(1, &b), (1, &metric)]));
    assert_ne!(a, all);
    println!(
        "leading {} lower {} all {} distinct {} counts {hist:?}",
        size(&a),
        size(&tail),
        size(&all),
        all.len()
    );
}
