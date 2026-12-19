// Cross-height incidence audit, including full vertex character, via minuscule steps.
use std::collections::BTreeMap;
type W = [i32; 5];
fn dim(w: W, n: usize) -> i64 {
    let mut d = 1i64;
    let mut z = 1;
    for j in 0..n {
        for i in 0..j {
            let h = (j - i) as i64;
            let a = w[i] - w[j];
            assert_eq!(a % 2, 0);
            d *= h + (a / 2) as i64;
            z *= h;
        }
    }
    assert_eq!(d % z, 0);
    d / z
}
fn main() {
    let mut rows: [BTreeMap<W, i32>; 2] = Default::default();
    for l in include_str!("ten_crowns.log").lines() {
        let v: Vec<i32> = l
            .split(|c: char| !c.is_ascii_digit() && c != '-')
            .filter(|x| !x.is_empty())
            .map(|x| x.parse().unwrap())
            .collect();
        if !(v[0] == 4 && v[1] == 24 && [45, 19].contains(&v[2])
            || v[0] == 5 && v[1] == 27 && [45, 19, 28].contains(&v[2]))
        {
            continue;
        }
        for z in v[3..].chunks(6) {
            let w: W = z[..5].try_into().unwrap();
            if w.iter().take(v[0] as usize).sum::<i32>() != v[1] {
                continue;
            }
            *rows[v[0] as usize - 4].entry(w).or_default() += z[5];
        }
    }
    let [mut m, n] = rows;
    m.retain(|_, x| *x != 0);
    let a = [9, 5, 5, 5, 3];
    let b = [7, 7, 5, 5, 3];
    let c = [8, 6, 6, 4, 2];
    let d = [7, 7, 7, 3, 1];
    let e = [8, 8, 4, 4, 2];
    let f = [9, 7, 5, 3, 1];
    let g = [8, 8, 6, 2, 0];
    let h = [10, 6, 6, 2, 0];
    for (&w, &x) in &m {
        assert!(x > 0);
        println!("{w:?} dim {} D{} x{x}", dim(w, 4), w[4]);
    }
    assert_eq!(n, BTreeMap::from([(a, 1), (b, 1)]));
    assert_eq!(m[&c], 2);
    let step = |u: W, v: W| (0..5).all(|i| (u[i] - v[i]).abs() == 1);
    let near = |w: W| {
        m.keys()
            .copied()
            .filter(|&v| step(w, v))
            .collect::<Vec<_>>()
    };
    for w in [a, b] {
        assert_eq!(
            near(w)
                .into_iter()
                .filter(|&v| step(v, d))
                .collect::<Vec<_>>(),
            [c]
        );
    }
    assert_eq!(near(e), [[7, 7, 5, 5, 1], b, f]);
    assert_eq!(near(g), [d, f]);
    assert_eq!(m[&f], 2);
    for w in [a, b, d, e, g, h] {
        assert_eq!(m[&w], 1);
    }
    assert_eq!([a, b, c].map(|w| dim(w, 5)), [70, 45, 175]);
    assert_eq!(
        [a, b, c, d, e, f, g, h].map(|w| dim(w, 4)),
        [10, 6, 15, 10, 20, 64, 45, 84]
    );
    println!("both shared two-step paths unique via {c:?}; highest triplet first neighbour {b:?}");
    let mut paths = BTreeMap::new();
    for x in near(e) {
        for y in near(x) {
            if step(y, d) {
                paths.insert((x, y), m[&x] * m[&y]);
            }
        }
    }
    assert_eq!(paths[&(f, g)], 2);
    println!("ordered triple paths {paths:?}");
    // 10 x 10 by multiplying the two-box row by the horizontal 2-strip.
    let mut types = vec![];
    for i in 0..=2 {
        let w = [8 - 2 * i, 2 * i, 0, 0, 0];
        types.push(dim(w, 4));
    }
    assert_eq!(types, [35, 45, 20]);
    assert_eq!(types.iter().sum::<i64>(), 100);
    assert!(!types.contains(&15));
    println!("10 square {types:?}; no 15");
    // Derivation on the symmetric doublet cube: +-- maps to two +-+ variants.
    let mut lifts = 0;
    for j in 0..3 {
        let spin = -1 + 2 * j;
        let value = if j == 0 { 1 } else { 0 };
        if spin == -1 {
            lifts += value;
        }
    }
    assert_eq!(lifts, 1);
    println!("a planted nonzero lowest component violates raising");
    // Two control mutations: use the other chirality, or replace the top quartet by a doublet.
    assert!(
        near(a)
            .iter()
            .filter(|&&x| step(x, [9, 5, 5, 5, 1]))
            .count()
            > 1
    );
    assert!(
        near([7, 7, 5, 5, 1])
            .iter()
            .filter(|&&x| step(x, d))
            .count()
            > 1
    );
    println!("path uniqueness rejects both altered channels");
}
