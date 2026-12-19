// Triality Spin(7) character check via the spin weights of its eight.
// Coordinates doubled. Extract singlets by a signed B3 denominator.
use std::collections::BTreeMap;
type W = [i32; 3];
type C = BTreeMap<W, i64>;
fn add(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sum(a: &C, k: i64, b: &C) -> C {
    let mut d = a.clone();
    for (w, n) in b {
        *d.entry(*w).or_default() += k * n;
    }
    d.retain(|_, v| *v != 0);
    d
}
fn prod(a: &C, b: &C) -> C {
    let mut c = C::new();
    for (&w, &m) in a {
        for (&v, &n) in b {
            *c.entry(add(w, v)).or_default() += m * n;
        }
    }
    c
}
fn weight(v: &[W]) -> C {
    let mut c = C::new();
    for &w in v {
        *c.entry(w).or_default() += 1;
    }
    c
}
fn wedge2(v: &[W]) -> C {
    let mut c = C::new();
    for i in 0..v.len() {
        for j in 0..i {
            *c.entry(add(v[i], v[j])).or_default() += 1;
        }
    }
    c
}
fn sing(c: &C) -> i64 {
    let mut z = c.clone();
    for i in 0..3 {
        let mut r = [0; 3];
        r[i] = -2;
        z = sum(&z, -1, &prod(&z, &weight(&[r])));
        for j in i + 1..3 {
            for s in [-2, 2] {
                r[j] = s;
                z = sum(&z, -1, &prod(&z, &weight(&[r])));
            }
            r[j] = 0;
        }
    }
    z.get(&[0; 3]).copied().unwrap_or(0)
}
fn report(id: &str, c: &C, d: i64, n: i64) {
    assert!(c.values().all(|x| *x >= 0));
    assert_eq!(c.values().sum::<i64>(), d);
    assert_eq!(sing(c), n);
    println!("{id}: dim {d}, fixed {n}");
}
fn main() {
    let one = weight(&[[0; 3]]);
    let mut v7 = vec![[0; 3]];
    for i in 0..3 {
        for j in [-2, 2] {
            let mut w = [0; 3];
            w[i] = j;
            v7.push(w);
        }
    }
    let v7 = weight(&v7);
    let sp: Vec<W> = (0..8)
        .map(|m| std::array::from_fn(|i| if m >> i & 1 == 1 { 1 } else { -1 }))
        .collect();
    let e = weight(&sp);
    report("natural", &v7, 7, 0);
    report("spin", &e, 8, 0);
    // The fixed half-spin eight becomes 1+7, the two others both become 8.
    let s = sum(&sum(&one, 1, &v7), 1, &e);
    let mut ten = sp.clone();
    ten.extend([[0; 3]; 2]);
    let v = weight(&ten);
    let l = wedge2(&ten);
    report("D5 half spin", &s, 16, 1);
    let a = sum(&prod(&v, &s), -1, &s);
    let b = sum(&prod(&l, &s), -1, &prod(&v, &s));
    report("gamma-traceless vector spinor", &a, 144, 2);
    report("gamma-traceless two-form spinor", &b, 560, 1);
    assert_eq!(sing(&sum(&sum(&b, 1, &b), -2, &a)), -2);
    // A pair of tensor satellites cannot repair a negative singlet budget.
    assert_ne!(sing(&prod(&l, &s)), sing(&b));
    assert!(sing(&a) <= 2 && 2 * sing(&a) > 2);
    println!(
        "twice (560 minus 144): virtual singlet count -2; omission of trace or descent detected"
    );
}
