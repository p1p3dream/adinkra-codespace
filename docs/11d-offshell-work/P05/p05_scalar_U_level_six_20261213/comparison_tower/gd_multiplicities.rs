use std::collections::BTreeMap as M;
type W = [i32; 4];
type Ch = M<W, i64>;
const R: W = [7, 5, 3, 1];
fn add(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] + y[i])
}
fn sub(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] - y[i])
}
fn dom(x: W) -> bool {
    x[3] >= 0 && (0..3).all(|i| x[i] >= x[i + 1])
}
fn s(i: usize) -> W {
    std::array::from_fn(|j| 2 * ((i >> j) & 1) as i32 - 1)
}
fn put(x: &mut Ch, w: W, n: i64) {
    *x.entry(w).or_default() += n
}
fn fold(z: &mut Ch, w: W, mut n: i64) {
    let mut w = add(w, R);
    for i in 0..4 {
        if w[i] == 0 {
            return;
        }
        if w[i] < 0 {
            n = -n;
            w[i] *= -1
        }
        for j in 0..i {
            if w[j] == w[i] {
                return;
            }
            if w[j] < w[i] {
                n = -n
            }
        }
    }
    w.sort();
    w.reverse();
    put(z, sub(w, R), n)
}
fn alt(mut z: Ch) -> Ch {
    for i in 0..4 {
        for j in i..4 {
            for b in [-2, 2] {
                if i == j && b < 0 {
                    continue;
                }
                let mut a = [0; 4];
                a[j] = b;
                a[i] = 2;
                for (w, n) in z.clone() {
                    if n != 0 {
                        put(&mut z, sub(w, a), -n)
                    }
                }
                z.retain(|_, n| *n != 0)
            }
        }
    }
    z.retain(|&w, _| dom(w));
    z
}
fn tensor(a: &Ch, b: &Ch) -> Ch {
    let mut c = Ch::new();
    for (&x, &n) in a {
        for (&y, &m) in b {
            fold(&mut c, add(x, y), n * m)
        }
    }
    c.retain(|_, m| *m != 0);
    c
}
fn main() {
    let one = Ch::from([([0; 4], 1)]);
    let mut f = Ch::from([([0, 0, 0, -4], 1)]);
    for i in 8..16 {
        for (w, n) in f.clone() {
            put(&mut f, add(w, s(i)), n)
        }
    }
    let mut z = vec![Ch::new(); 17];
    z[0] = one.clone();
    for i in 0..16 {
        for k in (1..=i + 1).rev() {
            for (w, n) in z[k - 1].clone() {
                put(&mut z[k], add(w, s(i)), n)
            }
        }
    }
    for (k, a) in z.into_iter().take(9).enumerate() {
        let m = tensor(&alt(a), &f);
        println!(
            "k {k} {} {} {}",
            m.get(&[1; 4]).unwrap_or(&0),
            m.get(&[3, 1, 1, 1]).unwrap_or(&0),
            m.get(&[3, 3, 1, 1]).unwrap_or(&0)
        );
    }
}
