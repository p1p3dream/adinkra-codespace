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
    let rho = [
        1i64, 0, -11, 0, 66, -32, -231, 352, 0, -352, 231, 32, -66, 0, 11, 0, -1,
    ];
    let mut v = rho.to_vec();
    for _ in 0..9 {
        let mut a = 0;
        for x in &mut v {
            a += *x;
            *x = a;
        }
        assert_eq!(v.pop(), Some(0));
    }
    assert_eq!(v, [1, 9, 34, 66, 66, 34, 9, 1]);
    println!(
        "h {v:?} cumulative {:?}",
        v.iter()
            .scan(0, |a, &v| {
                *a += v;
                Some(*a)
            })
            .collect::<Vec<_>>()
    );
    let spin = chars(
        &(0..32)
            .map(|m| std::array::from_fn(|j| 1 - 2 * ((m >> j) & 1) as i128))
            .collect::<Vec<W>>(),
    );
    for y in [
        chars(&[[3, 3, 1, 1, 1]]),
        chars(&[[3; 5]]),
        chars(&[[3, 3, 1, 1, 1], [3; 5]]),
    ] {
        let c = size(&y);
        let types = tensor(&y, &spin);
        let mut vals = Char::new();
        let mut sums = BTreeMap::from([(0i128, 1i128)]);
        for (&w, &n) in &types {
            let d = dim(w);
            vals.insert(w, d);
            let mut next = BTreeMap::new();
            for i in 0..=n {
                for (&b, &t) in &sums {
                    *next.entry(b + i * d).or_default() += t;
                }
            }
            sums = next;
        }
        println!("head {c} types {types:?} dims {vals:?}");
        for (&b, &t) in &sums {
            let u = b - 10 * c;
            if u >= 0 && u % 220 == 0 && (1024 * c + 512 * u) % 65536 == 0 {
                println!(
                    "C1 {b}, m {} choices {t}, Cliff {}",
                    u / 220,
                    (1024 * c + 512 * u) / 65536
                );
            }
        }
    }
}
