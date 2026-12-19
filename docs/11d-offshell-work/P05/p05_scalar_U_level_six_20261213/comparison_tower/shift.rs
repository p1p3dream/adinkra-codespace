// All torus multiplicities, in doubled orthogonal Spin(11) weights.
use std::collections::BTreeMap;
type W = [i32; 5];
type Char = BTreeMap<W, i32>;
const X: W = [1; 5];
fn add(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] + y[i])
}
fn times(n: i32, x: W) -> W {
    x.map(|i| n * i)
}
fn basis(i: usize) -> W {
    std::array::from_fn(|j| if j == i { 2 } else { 0 })
}
fn dim(c: &Char) -> i32 {
    c.values().sum()
}
fn push(c: &mut Char, w: W, n: i32) {
    let a = c.entry(w).or_default();
    *a += n;
    assert!(*a >= 0);
    if *a == 0 {
        c.remove(&w);
    }
}
fn weight(w: W) -> i32 {
    w.iter().sum()
}
fn origin() -> Char {
    // Shift each Tor_i by -i*x: zig-zag to Tor_i followed backwards, then connecting map.
    let v: Vec<_> = std::iter::once([0; 5])
        .chain((0..5).flat_map(|i| [basis(i), times(-1, basis(i))]))
        .collect();
    let mut c = Char::new();
    push(&mut c, times(-3, X), 1);
    for (j, &a) in v.iter().enumerate() {
        push(&mut c, add(a, times(-2, X)), 1);
        push(&mut c, add(a, times(-1, X)), 1);
        for &b in &v[..j] {
            push(&mut c, add(add(a, b), times(-1, X)), 1);
        }
    }
    for mask in 0u32..32 {
        let w = std::array::from_fn(|j| 1 - 2 * ((mask >> j) & 1) as i32);
        if mask.count_ones() <= 2 {
            push(&mut c, add(w, times(-1, X)), 1);
        } else {
            push(&mut c, w, -1);
        }
    }
    assert_eq!(dim(&c), 78);
    c
}
fn slots() -> Vec<W> {
    let mut p = vec![times(-1, X), times(2, X)];
    for i in 0..5 {
        p.extend([basis(i), add(X, times(-1, basis(i)))]);
    }
    p
}
#[allow(dead_code)]
mod symbol {
    include!("symbol.rs");
}
fn main() {
    let c = origin();
    let mut n = BTreeMap::new();
    for (&w, &v) in &c {
        *n.entry(weight(w) - 5).or_insert(0) += v;
    }
    println!("Reference H_N {n:?}");
    assert_eq!(n[&-20], 1);
    assert_eq!(n[&-15], 1);
    assert_eq!(
        (*n.keys().next().unwrap(), *n.keys().last().unwrap()),
        (-20, -5)
    );
    let w = symbol::table();
    assert!(w.keys().all(|&v| weight(v).abs() <= 7));
    // Check the two singlet offsets from the complementary-coordinate torus.
    let mut vac = BTreeMap::new();
    for p in slots() {
        if p[3] != p[4] {
            continue;
        } // remove two doublets
        *vac.entry(p[3] + p[4]).or_insert(0) += 1;
    }
    assert_eq!(vac, BTreeMap::from([(-2, 1), (0, 3), (2, 3), (4, 1)]));
    println!("Ray remainder at central shift zero {vac:?}");
    let deriv: Vec<_> = std::iter::once(X)
        .chain((0..5).map(|i| add(X, times(-1, basis(i)))))
        .collect();
    let mut k = BTreeMap::new();
    let mut ten = vec![];
    for p in slots() {
        let mut a = vec![add(p, times(-2, X))];
        for &d in &deriv {
            for w in a.clone() {
                a.push(add(w, d));
            }
        }
        for (mask, w) in a.into_iter().enumerate() {
            *k.entry(weight(w)).or_insert(0) += 1;
            if weight(w) == -10 {
                ten.push((p, mask));
            }
        }
    }
    println!("Kernel at shift -2 {k:?}");
    assert_eq!(k.values().sum::<i32>(), 768);
    assert_eq!(
        (*k.keys().next().unwrap(), *k.keys().last().unwrap()),
        (-15, 20)
    );
    assert_eq!(ten, [(times(-1, X), 1)]); // scalar creator, contracts to bottom
    let total = |j| k.get(&j).unwrap_or(&0) + n.get(&j).unwrap_or(&0);
    let mut naive = vec![];
    for d15 in 0..=1 {
        for d10 in 0..=1 {
            if total(20) == total(-20) - d15 && total(15) == total(-15) - d15 - d10 {
                naive.push((d15, d10));
            }
        }
    }
    assert_eq!(naive, [(0, 1)]);
    assert!(!naive.iter().any(|&(a, b)| b <= a));
    println!("Without contraction D(-15,-10)={naive:?}; no solution with contraction.");
}
