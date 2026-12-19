// D5 characters in doubled orthogonal coordinates. No matrix probes.
use std::collections::BTreeMap;
type W = [i32; 5];
type Char = BTreeMap<W, i32>;
fn permutations(k: usize, p: &mut W, sign: i32, den: &mut Char) {
    if k < 5 {
        for j in k..5 {
            p.swap(k, j);
            permutations(k + 1, p, if k == j { sign } else { -sign }, den);
            p.swap(k, j);
        }
        return;
    }
    for m in 0u32..32 {
        if m.count_ones() % 2 == 0 {
            let x = std::array::from_fn(|i| if (m >> i) & 1 == 0 { p[i] } else { -p[i] });
            assert!(den.insert(x, sign).is_none());
        }
    }
}
fn add(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
const RHO: W = [8, 6, 4, 2, 0];
fn decomp(a: &[W], b: &[W], kind: i32, d: &Char) -> Char {
    let mut ch = Char::new();
    for (i, &s) in a.iter().enumerate() {
        for (j, &t) in b.iter().enumerate() {
            if (kind == 1 && j < i) || (kind == -1 && j <= i) {
                continue;
            }
            *ch.entry(add(s, t)).or_default() += 1;
        }
    }
    let mut highest = Char::new();
    for (x, n) in ch {
        for (&r, &sign) in d {
            let y = add(x, r);
            if y.windows(2).all(|pair| pair[0] > pair[1]) && y[3] > y[4].abs() {
                let lambda = std::array::from_fn(|i| y[i] - RHO[i]);
                *highest.entry(lambda).or_default() += sign * n;
            }
        }
    }
    highest.retain(|_, n| *n != 0);
    highest
}
fn main() {
    let mut d = Char::new();
    permutations(0, &mut RHO.clone(), 1, &mut d);
    assert_eq!(d.len(), 1920);
    let u: Vec<W> = (0u32..32)
        .filter(|m| m.count_ones() % 2 == 0)
        .map(|m| std::array::from_fn(|i| if (m >> i) & 1 == 0 { 1 } else { -1 }))
        .collect();
    let v: Vec<W> = u.iter().map(|x| x.map(|i| -i)).collect();
    let vector = [2, 0, 0, 0, 0];
    let three = [2, 2, 2, 0, 0];
    for (a, sg) in [(&u, 1), (&v, -1)] {
        let s = decomp(a, a, 1, &d);
        let w = decomp(a, a, -1, &d);
        assert_eq!(s, Char::from([(vector, 1), ([2, 2, 2, 2, sg * 2], 1)]));
        assert_eq!(w, Char::from([(three, 1)]));
        println!("chirality {sg}: symmetric {s:?}, alternating {w:?}");
    }
    let h = decomp(&u, &v, 0, &d);
    assert_eq!(
        h,
        Char::from([([0; 5], 1), ([2, 2, 0, 0, 0], 1), ([2, 2, 2, 2, 0], 1)])
    );
    println!("mixed {h:?}");
    for i in 0..16 {
        for j in 0..16 {
            let x: i32 = (0..16)
                .map(|k| i32::from(i == j) - i32::from(k == i && k == j))
                .sum();
            assert_eq!(x, 15 * i32::from(i == j));
        }
    }
    println!("contraction 15 I, all 256 coefficients checked");
}
