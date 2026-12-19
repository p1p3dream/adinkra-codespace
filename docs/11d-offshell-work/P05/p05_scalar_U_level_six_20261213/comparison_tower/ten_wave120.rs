// Geometric character check. Units: twice the orthogonal weights.
use std::collections::BTreeMap;
type W = [i32; 4];
type Ch = BTreeMap<W, i64>;
fn add(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn tensor(a: &Ch, b: &Ch) -> Ch {
    let mut v = Ch::new();
    for (&x, &i) in a {
        for (&y, &j) in b {
            *v.entry(add(x, y)).or_default() += i * j;
        }
    }
    v
}
fn plus(mut a: Ch, b: &Ch, scale: i64) -> Ch {
    for (&w, &n) in b {
        *a.entry(w).or_default() += scale * n;
    }
    a.retain(|_, x| *x != 0);
    a
}
fn powers(w: &[W]) -> Vec<Ch> {
    let mut v = vec![Ch::new(); w.len() + 1];
    v[0].insert([0; 4], 1);
    for (i, &t) in w.iter().enumerate() {
        for j in (0..=i).rev() {
            let (a, b) = v.split_at_mut(j + 1);
            for (&x, &n) in &a[j] {
                *b[0].entry(add(t, x)).or_default() += n;
            }
        }
    }
    v
}
fn dim(a: &Ch) -> i64 {
    a.values().sum()
}
fn inv(a: &Ch) -> i64 {
    let rho = [7, 5, 3, 1];
    let mut v = 0;
    for (&w, &m) in a {
        let mut x = add(w, rho);
        let mut c = m;
        for y in &mut x {
            if *y < 0 {
                *y = -*y;
                c = -c;
            }
        }
        for i in 0..4 {
            for j in i + 1..4 {
                if x[i] < x[j] {
                    x.swap(i, j);
                    c = -c;
                }
            }
        }
        if x == rho {
            v += c;
        }
    }
    v
}
fn main() {
    let s: Vec<W> = (0..16)
        .map(|i| std::array::from_fn(|j| if i & (1 << j) == 0 { 1 } else { -1 }))
        .collect();
    let v: Vec<W> = (-4i32..=4)
        .map(|i| {
            std::array::from_fn(|j| {
                if i.abs() == 1 + j as i32 {
                    2 * i.signum()
                } else {
                    0
                }
            })
        })
        .collect();
    let p = powers(&v);
    let q = powers(&s);
    // Spin(10) chiral sixteen has these sixteen first four signs, fifth by parity.
    let d: Vec<[i32; 5]> = s
        .iter()
        .map(|w| [w[0], w[1], w[2], w[3], w.iter().product()])
        .collect();
    let mut pairs = BTreeMap::new();
    for (i, a) in d.iter().enumerate() {
        for b in &d[..i] {
            let w: [i32; 5] = std::array::from_fn(|j| a[j] + b[j]);
            *pairs.entry(w).or_insert(0) += 1;
        }
    }
    let v10: Vec<[i32; 5]> = (-5i32..=5)
        .filter(|i| *i != 0)
        .map(|i| {
            std::array::from_fn(|j| {
                if i.abs() == 1 + j as i32 {
                    2 * i.signum()
                } else {
                    0
                }
            })
        })
        .collect();
    let mut triples = BTreeMap::new();
    for (i, a) in v10.iter().enumerate() {
        for (j, b) in v10[..i].iter().enumerate() {
            for c in &v10[..j] {
                let w: [i32; 5] = std::array::from_fn(|j| a[j] + b[j] + c[j]);
                *triples.entry(w).or_insert(0) += 1;
            }
        }
    }
    assert_eq!(pairs, triples);
    let g = plus(p[2].clone(), &p[3], 1);
    let a = plus(plus(tensor(&p[1], &p[1]), &p[2], -1), &p[0], -1);
    let b = p[3].clone();
    let z = plus(tensor(&p[1], &q[1]), &q[1], -1);
    let f = plus(plus(a.clone(), &b, 1), &z, 1);
    let u = q.iter().fold(Ch::new(), |a, b| plus(a, b, 1));
    assert_eq!(u, tensor(&f, &f));
    assert_eq!(q[2], g);
    assert_eq!(
        [dim(&a), dim(&b), dim(&z), dim(&f), dim(&g), dim(&u)],
        [44, 84, 128, 256, 120, 65536]
    );
    let mult = [a, b, z].map(|c| inv(&tensor(&g, &c)));
    assert_eq!(mult, [0, 1, 0]);
    assert_eq!(inv(&tensor(&f, &g)), 1);
    println!(
        "D5 exterior2 of 16 = exterior3 of 10; B4 restriction 36+84. U=F x F, dimension {}",
        dim(&u)
    );
    println!(
        "singlets per 120 via 44,84,128: {mult:?}; rank per copy {}, units {}",
        dim(&u) * 120,
        dim(&u) * 120 - 256
    );
}
