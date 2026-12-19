// Exact injectivity on the extreme face, modulo a prime as a lower bound.
// Basis of Spin9 spinors: four exterior bits. Adjoint realised by operators.
use std::collections::{BTreeMap as Map, HashMap};
type W = [i16; 4];
type Mat = [[i64; 16]; 16];
fn wt(i: usize) -> W {
    std::array::from_fn(|j| 2 * ((i >> j) & 1) as i16 - 1)
}
fn sum(x: W, y: W) -> W {
    std::array::from_fn(|j| x[j] + y[j])
}
fn op(j: usize, creation: bool) -> Mat {
    let mut a = [[0; 16]; 16];
    for i in 0usize..16 {
        if (i >> j & 1 == 0) == creation {
            a[i ^ (1 << j)][i] = (-1i64).pow((i & ((1 << j) - 1)).count_ones());
        }
    }
    a
}
fn prod(x: Mat, y: Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..16).map(|k| x[i][k] * y[k][j]).sum()))
}
fn sub(a: Mat, b: Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] - b[i][j]))
}
fn tr(a: Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| a[j][i]))
}
fn bracket(x: Mat, y: Mat) -> Mat {
    sub(prod(x, y), prod(y, x))
}
fn s(i: usize) -> i64 {
    (-1i64).pow((i & 5).count_ones())
}
fn base() -> (Vec<Mat>, Vec<Mat>) {
    let mut ad = vec![];
    let mut up = vec![];
    for j in 0..4 {
        let a = op(j, true);
        let b = tr(a);
        ad.extend([a, b, bracket(a, b)]);
        up.push(if j == 3 { a } else { prod(a, op(j + 1, false)) });
        for k in 0..j {
            for x in [a, b] {
                for y in [op(k, true), op(k, false)] {
                    ad.push(prod(x, y));
                }
            }
        }
    }
    let mut c = [[0; 16]; 16];
    for i in 0..16 {
        c[15 - i][i] = s(i);
    }
    assert_eq!(tr(c), c);
    for &x in &ad {
        assert_eq!(prod(tr(x), c), sub([[0; 16]; 16], prod(c, x)));
    }
    assert_eq!(ad.len(), 36);
    (
        up.into_iter()
            .map(|a| a.map(|r| r.map(|q| 2 * q)))
            .collect(),
        ad,
    )
}
fn dot(x: &Mat, y: &Mat) -> i64 {
    (0..16)
        .flat_map(|i| (0..16).map(move |j| x[i][j] * y[i][j]))
        .sum()
}
fn weight(x: &Mat) -> W {
    let mut t = None;
    for i in 0..16 {
        for j in 0..16 {
            if x[i][j] != 0 {
                let w = sum(wt(i), wt(15 - j));
                if let Some(v) = t {
                    assert_eq!(v, w);
                }
                t = Some(w);
            }
        }
    }
    t.unwrap()
}
const P: i64 = 65521;
fn pivot(mut v: Map<u32, i64>, base: &mut HashMap<u32, Vec<(u32, i64)>>) -> bool {
    while let Some((i, x)) = v.pop_first() {
        let x = x % P;
        if x == 0 {
            continue;
        }
        if let Some(row) = base.get(&i) {
            for &(j, y) in row {
                *v.entry(j).or_default() -= y * x;
            }
        } else {
            let mut inv = 1;
            let mut y = x;
            let mut d = P - 2;
            while d != 0 {
                if d & 1 != 0 {
                    inv = inv * y % P
                }
                d /= 2;
                y = y * y % P
            }
            assert_eq!((x * inv).rem_euclid(P), 1);
            base.insert(
                i,
                v.into_iter()
                    .filter_map(|(j, z)| {
                        let k = z % P * inv % P;
                        if k == 0 {
                            None
                        } else {
                            Some((j, k))
                        }
                    })
                    .collect(),
            );
            return true;
        }
    }
    false
}
fn sig(b: u32, i: usize) -> i64 {
    (-1i64).pow((b & ((1 << i) - 1)).count_ones())
}
