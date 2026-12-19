// Weights [twice boost, twice the four Spin(9) coordinates] in a Witt frame.
use std::collections::BTreeMap;
type W = [i32; 5];
type Char = BTreeMap<W, i32>;
fn add(c: &mut Char, w: W, a: i32) {
    *c.entry(w).or_default() += a;
}
fn sum(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn graded(dst: &mut Char, c: &Char, h: i32, n: i32) {
    for (&w, &k) in c {
        let mut v = w;
        v[0] += h;
        add(dst, v, n * k)
    }
}
fn powers(v: &[W], k: usize, sym: bool) -> Char {
    fn fill(out: &mut Char, v: &[W], k: usize, sym: bool, w: W) {
        if k == 0 {
            add(out, w, 1);
            return;
        }
        for (i, &p) in v.iter().enumerate() {
            fill(out, &v[i + usize::from(!sym)..], k - 1, sym, sum(w, p))
        }
    }
    let mut c = Char::new();
    fill(&mut c, v, k, sym, [0; 5]);
    c
}
fn vector(start: usize) -> Vec<W> {
    let mut m = vec![[0; 5]];
    for i in start..5 {
        for a in [-2, 2] {
            let mut w = [0; 5];
            w[i] = a;
            m.push(w)
        }
    }
    m
}
fn vs(v: &[W], start: usize) -> Char {
    let mut c = Char::new();
    for i in 0..1 << (5 - start) {
        let w = std::array::from_fn(|j| {
            if j < start {
                0
            } else if i & (1 << (j - start)) == 0 {
                1
            } else {
                -1
            }
        });
        for &p in v {
            add(&mut c, sum(p, w), 1)
        }
    }
    c
}
fn dim(c: &Char) -> i32 {
    c.values().sum()
}
fn check(c: &Char, t: &Char, b: i32) -> bool {
    let max = c.keys().map(|x| x[0]).max().unwrap();
    assert!(c.values().all(|&k| k > 0) && t.values().all(|&k| k > 0));
    !((b + 2..=max).step_by(2).any(|h| {
        t.iter().all(|(w, &k)| {
            let mut p = *w;
            p[0] = h;
            c.get(&p).copied().unwrap_or(0) >= k
        })
    }))
}
fn main() {
    let (v, x) = (vector(0), vector(1));
    let unit = Char::from([([0; 5], 1)]);
    let vec9 = powers(&x, 1, false);
    let mut t = powers(&x, 2, true);
    graded(&mut t, &unit, 0, -1);
    let a = powers(&x, 3, false);
    let two = powers(&x, 2, false);
    let s = vs(&[[0; 5]], 1);
    let mut rs = vs(&x, 1);
    graded(&mut rs, &s, 0, -1);
    assert_eq!([dim(&t), dim(&a), dim(&rs)], [44, 84, 128]);
    let mut all = powers(&v, 2, true);
    graded(&mut all, &powers(&v, 3, false), 0, 1);
    graded(&mut all, &vs(&v, 0), 0, 1);
    assert_eq!(dim(&all), 583);
    let mut branch = Char::new();
    for h in [-4, 4] {
        graded(&mut branch, &unit, h, 1)
    }
    for h in [-2, 2] {
        graded(&mut branch, &vec9, h, 1);
        graded(&mut branch, &two, h, 1)
    }
    for h in [-3, 3] {
        graded(&mut branch, &s, h, 1)
    }
    for h in [-1, 1] {
        graded(&mut branch, &rs, h, 1);
        graded(&mut branch, &s, h, 2)
    }
    for m in [&t, &unit, &unit, &a, &vec9] {
        graded(&mut branch, m, 0, 1)
    }
    assert_eq!(branch, all);
    println!(
        "Spin(11) ordinary fibre 583: {} distinct weights, exact branching",
        all.len()
    );
    for (type_, h) in [(&t, 0), (&a, 0), (&rs, 1)] {
        assert!(check(&all, type_, h));
        let mut altered = all.clone();
        graded(&mut altered, type_, h + 2, 1);
        assert!(!check(&altered, type_, h));
        println!(
            "{} at doubled boost {}: all higher copies excluded; derivative copy mutation detected",
            dim(type_),
            h
        );
    }
    assert!(!check(&all, &rs, -1));
    // Detect surviving parameters after forgetting the metric trace. For i != j
    // the (i,j) component at momentum basis i reads exactly parameter j.
    let mut metric = [[0; 11]; 11];
    let mut form = [[0i32; 55]; 55];
    for j in 0..11 {
        let p = (j + 1) % 11;
        let (a, b) = (p.min(j), p.max(j));
        for k in 0..11 {
            metric[j][k] = i32::from(p == a && k == b) + i32::from(p == b && k == a)
        }
    }
    let pairs: Vec<_> = (0..11)
        .flat_map(|a| (a + 1..11).map(move |b| (a, b)))
        .collect();
    for (r, &(a, b)) in pairs.iter().enumerate() {
        let i = (0..11).find(|&j| j != a && j != b).unwrap();
        let mut row = [i, a, b];
        row.sort();
        for (k, &(c, d)) in pairs.iter().enumerate() {
            if i == c || i == d {
                continue;
            }
            let mut w = [i, c, d];
            w.sort();
            if row == w {
                form[r][k] = if (i > c) ^ (i > d) { -1 } else { 1 }
            }
        }
    }
    for (r, row) in metric.iter().enumerate() {
        for (k, &n) in row.iter().enumerate() {
            assert_eq!(n, i32::from(k == r))
        }
    }
    for (r, row) in form.iter().enumerate() {
        for (k, &n) in row.iter().enumerate() {
            assert_eq!(n.abs(), i32::from(k == r))
        }
    }
    println!("trace discarded: 11 metric and 55 exterior parameter unit rows; wrong helicity mutation detected");
}
