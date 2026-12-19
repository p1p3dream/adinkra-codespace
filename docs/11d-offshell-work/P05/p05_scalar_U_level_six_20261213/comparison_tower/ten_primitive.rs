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
    let mut r = vec![Char::new(); 17];
    r[0].insert([0; 5], 1);
    for w in ws {
        for i in 1..=16 {
            let j = if ext { 17 - i } else { i };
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
fn cas(w: W) -> i128 {
    (0..5).map(|j| w[j] * (w[j] + 18 - 4 * j as i128)).sum()
}
fn main() {
    let f = include_str!("ten_shapes.log")
        .lines()
        .map(|s| {
            let v = s
                .split(|c: char| !c.is_ascii_digit())
                .filter(|s| !s.is_empty())
                .map(|x| x.parse::<i128>().unwrap())
                .collect::<Vec<_>>();
            (std::array::from_fn(|j| v[j]), v[5])
        })
        .collect::<Char>();
    assert_eq!(size(&f), 165 * 65536);
    let spin = (0..32)
        .map(|m| std::array::from_fn(|j| 1 - 2 * ((m >> j) & 1) as i128))
        .collect::<Vec<W>>();
    let e = powers(spin, true);
    for j in 0..=16 {
        let mut r = tensor(&chars(&[[0; 5]]), &e[j]);
        if j >= 2 {
            r = sum(&[(1, &r), (-1, &tensor(&chars(&[[0; 5]]), &e[j - 2]))]);
        }
        println!(
            "{j} {:?}",
            r.iter()
                .filter(|(w, _)| f.contains_key(*w))
                .map(|(&w, &n)| (dim(w), n))
                .collect::<Vec<_>>()
        );
    }
}
