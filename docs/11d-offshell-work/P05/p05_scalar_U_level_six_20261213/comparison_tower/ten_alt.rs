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
    let v = powers(
        (0..11)
            .map(|i| {
                std::array::from_fn(|j| {
                    if j == i / 2 {
                        2 - 4 * (i % 2) as i128
                    } else {
                        0
                    }
                })
            })
            .collect(),
        true,
    );
    let mut prices = BTreeMap::<W, [i128; 3]>::new();
    for total in 0usize..=10 {
        for b in total.saturating_sub(5)..=total / 2 {
            let a = total - b;
            let hi: W = std::array::from_fn(|j| if j < a { 2 } else { 0 });
            let u: W = std::array::from_fn(|j| hi[j] + if j < b { 2 } else { 0 });
            let mut r = tensor(&chars(&[hi]), &v[b]);
            assert_eq!(r.remove(&u), Some(1));
            let tr = |n: usize, m: usize| {
                v[n].iter()
                    .map(|(w, x)| {
                        if w[..m].iter().sum::<i128>() % 4 != 0 {
                            -x
                        } else {
                            *x
                        }
                    })
                    .sum::<i128>()
            };
            let y = std::array::from_fn(|i| {
                let m = [0, 2, 3][i];
                tr(a, m) * tr(b, m) - r.iter().map(|(k, n)| n * prices[k][i]).sum::<i128>()
            });
            assert_eq!(y[0], dim(u));
            prices.insert(u, y);
        }
    }
    println!("table {prices:?}");
    for (head, c, test) in [
        (vec![[3, 3, 1, 1, 1]], 1408, [5, 0, 0, 0]),
        (vec![[3; 5]], 4224, [0, 0, 0, 0]),
        (vec![[3; 5], [3, 3, 1, 1, 1]], 5632, [41, 1, 5, 0]),
    ] {
        let mut inventory = Char::new();
        for y in head {
            for mask in 0..32 {
                let w: W = std::array::from_fn(|i| y[i] + 1 - 2 * ((mask >> i) & 1) as i128);
                if w.windows(2).all(|a| a[0] >= a[1]) {
                    add(&mut inventory, w, 1);
                }
            }
        }
        assert_eq!(size(&inventory), 32 * c);
        for dropped in [true, false] {
            let mut z = BTreeMap::from([([0i128; 3], 1i64)]);
            for (&w, &n) in inventory.iter().rev() {
                let mut r = BTreeMap::new();
                let b = n - if dropped && c == 5632 && (w == [2; 5] || w == [2, 2, 0, 0, 0]) {
                    1
                } else {
                    0
                };
                for (k, num) in z {
                    for m in 0..=b {
                        *r.entry(std::array::from_fn(|i| k[i] + m * prices[&w][i]))
                            .or_default() += num;
                    }
                }
                z = r;
            }
            let mut sums = [0; 4];
            for ([d, a, b], m) in z {
                if d < 10 * c || (d - 10 * c) % 7040 != 0 {
                    continue;
                }
                sums[0] += m;
                if a == 0 {
                    sums[1] += m
                }
                if b == 0 {
                    sums[2] += m
                }
                if a == 0 && b == 0 {
                    sums[3] += m
                }
            }
            if dropped {
                assert_eq!(sums, test);
            }
            println!("head {c} gauge subtraction {dropped} counts {sums:?}");
        }
    }
}
