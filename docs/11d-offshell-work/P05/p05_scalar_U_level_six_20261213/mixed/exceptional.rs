use std::collections::BTreeMap as Map;
type W = [i32; 4];
type M = Map<W, i64>;
const R: W = [7, 5, 3, 1];
fn add(a: W, b: W, s: i32) -> W {
    std::array::from_fn(|i| a[i] + s * b[i])
}
fn add_char(a: &mut M, b: &M, s: i64) {
    for (&w, &c) in b {
        *a.entry(w).or_default() += c * s;
    }
}
fn product(a: &M, b: &M) -> M {
    let mut z = M::new();
    for (&x, &m) in a {
        for (&y, &n) in b {
            *z.entry(add(x, y, 1)).or_default() += m * n
        }
    }
    z
}
// Signed B4 alternant for the multiplicity of tau in A tensor V_lambda.
fn mult(a: &M, lambda: W, tau: W) -> i64 {
    fn alt(v: W, j: usize, x: W, a: &M) -> i64 {
        if j == 4 {
            return a.get(&add(x, v, -1)).copied().unwrap_or(0);
        }
        let mut s = 0;
        for k in j..4 {
            let mut w = v;
            w.swap(k, j);
            let mut n = alt(w, j + 1, x, a);
            w[j] *= -1;
            n -= alt(w, j + 1, x, a);
            s += if k == j { n } else { -n };
        }
        s
    }
    alt(add(lambda, R, 1), 0, add(tau, R, 1), a)
}
fn main() {
    let spin: Vec<W> = (0..16)
        .map(|j| std::array::from_fn(|i| if j >> i & 1 == 1 { 1 } else { -1 }))
        .collect();
    let mut vec = vec![[0; 4]];
    for i in 0..4 {
        for b in [-2, 2] {
            let mut x = [0; 4];
            x[i] = b;
            vec.push(x)
        }
    }
    let mut a = M::new();
    for (i, &x) in vec.iter().enumerate() {
        for (j, &y) in vec.iter().enumerate() {
            if j >= i {
                *a.entry(add(x, y, 1)).or_default() += 1
            }
            if j > i {
                for &z in &vec[j + 1..] {
                    *a.entry(add(add(x, y, 1), z, 1)).or_default() += 1
                }
            }
        }
        for &u in &spin {
            *a.entry(add(x, u, 1)).or_default() += 1
        }
    }
    for &u in &spin {
        *a.get_mut(&u).unwrap() -= 1;
    }
    *a.get_mut(&[0; 4]).unwrap() -= 1;
    assert_eq!(a.values().sum::<i64>(), 256);
    let mut low = vec![M::new(); 5];
    low[0].insert([0; 4], 1);
    for x in spin {
        for k in (1..=4).rev() {
            for (w, c) in low[k - 1].clone() {
                *low[k].entry(add(w, x, 1)).or_default() += c
            }
        }
    }
    let tau = [4; 4];
    let b = mult(&a, [3; 4], tau);
    let v: Vec<_> = low
        .iter()
        .map(|g| mult(&product(&a, g), [0; 4], tau))
        .collect();
    let mut bound = M::new();
    for i in 0..=4 {
        add_char(&mut bound, &low[i], if i == 4 { 1 } else { 2 });
    }
    let max = mult(&product(&a, &bound), [0; 4], tau);
    println!("Opposite character cut: tau {tau:?}, per 672 {b}, layers 0..4 {v:?}, max {max}");
    assert!(b * 2 > max);
}
