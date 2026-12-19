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
fn main() {
    let (up, ad) = base();
    let norms: Vec<_> = ad.iter().map(|a| dot(a, a)).collect();
    for (i, x) in ad.iter().enumerate() {
        assert!(norms[i] > 0);
        for y in &ad[..i] {
            assert_eq!(dot(x, y), 0);
        }
    }
    // Orthogonal complement in End(S) of all gamma grades below four.
    // 1+9+36+84 = scalars, vector, adjoint, and skew-adjoint complement.
    let mut gs = vec![];
    let mut vol = [[0; 16]; 16];
    for i in 0usize..16 {
        vol[i][i] = (-1i64).pow(i.count_ones());
    }
    for i in 0..4 {
        for q in [true, false] {
            gs.push(prod(op(i, q), vol))
        }
    }
    gs.push(vol);
    let mut basis = vec![];
    let mut unit = [[0; 16]; 16];
    for j in 0..16 {
        unit[j][j] = 1;
    }
    basis.push(unit);
    basis.extend(gs);
    for (n, x) in basis.iter().enumerate() {
        for i in 0..16 {
            for j in 0..16 {
                assert_eq!(x[i][j], s(i) * s(j) * x[15 - j][15 - i]);
            }
        }
        for y in &basis[..n] {
            assert_eq!(dot(x, y), 0);
        }
    }
    for (k, spin, tgt) in [(10, true, [1; 4]), (11, true, [2, 0, 0, 0])] {
        let ws: Vec<W> = if spin {
            (0..16).map(|j| wt(15 - j)).collect()
        } else {
            ad.iter().map(weight).collect()
        };
        let act: Vec<Vec<Vec<(usize, i64)>>> = up
            .iter()
            .map(|&e| {
                (0..ws.len())
                    .map(|j| {
                        if spin {
                            return (0..16)
                                .filter_map(|i| (e[j][i] != 0).then_some((i, -e[j][i])))
                                .collect();
                        }
                        let m = bracket(e, ad[j]);
                        let mut tmp = m;
                        let mut terms = vec![];
                        for (i, x) in ad.iter().enumerate() {
                            let z = dot(&m, x);
                            if z != 0 {
                                assert_eq!(z % norms[i], 0);
                                let a = z / norms[i];
                                terms.push((i, a));
                                for h in 0..16 {
                                    for l in 0..16 {
                                        tmp[h][l] -= a * x[h][l];
                                    }
                                }
                            }
                        }
                        assert_eq!(tmp, [[0; 16]; 16]);
                        terms
                    })
                    .collect()
            })
            .collect();
        let mut cols = vec![];
        for mask in (0u32..65536).filter(|m| m.count_ones() == k) {
            let v = (0..16)
                .filter(|&i| mask >> i & 1 != 0)
                .fold([0; 4], |x, i| sum(x, wt(i)));
            for (j, &w) in ws.iter().enumerate() {
                if sum(v, w) == tgt {
                    cols.push((mask, j));
                }
            }
        }
        let mut rows = Map::<u32, Map<u32, i64>>::new();
        for (h, &(mask, j)) in cols.iter().enumerate() {
            let mut add = |r: u32, b: u32, i: usize, q: i64| {
                if q != 0 {
                    *rows
                        .entry((r << 24) + (b << 6) + i as u32)
                        .or_default()
                        .entry(h as u32)
                        .or_default() += q;
                }
            };
            for (r, &e) in up.iter().enumerate() {
                for &(l, z) in &act[r][j] {
                    add(r as u32, mask, l, z)
                }
                for i in 0..16 {
                    if mask >> i & 1 != 0 {
                        let a = mask ^ (1 << i);
                        for l in 0..16 {
                            if e[l][i] != 0 && a >> l & 1 == 0 {
                                add(
                                    r as u32,
                                    a | (1 << l),
                                    j,
                                    e[l][i] * sig(mask, i) * sig(a, l),
                                );
                            }
                        }
                    }
                }
            }
            for i in 0..16 {
                if mask >> i & 1 != 0 {
                    let a = mask ^ (1 << i);
                    for r in 0..16 {
                        for l in 0..16 {
                            let z = 8 * i64::from((r, l) == (i, j))
                                + 8 * s(i) * s(j) * i64::from((r, l) == (15 - j, 15 - i))
                                - basis
                                    .iter()
                                    .map(|x| 16 / dot(x, x) * x[r][l] * x[i][j])
                                    .sum::<i64>();
                            add(5 + r as u32, a, l, z * sig(mask, i));
                        }
                    }
                }
            }
        }
        let mut base = HashMap::new();
        let mut count = [0; 3];
        for (r, v) in rows {
            let q = match r >> 24 {
                0..=3 => 0,
                4 => 1,
                _ => 2,
            };
            if q == 1 && tgt == [0; 4] {
                continue;
            }
            if pivot(v, &mut base) {
                count[q] += 1;
            }
            if base.len() == cols.len() {
                break;
            }
        }
        println!("k={k}, source {}, target {tgt:?}, columns {}, raising rank {}, HW {}, extra ranks via unused,462 = {:?}; kernel left {}",ws.len(),cols.len(),count[0],cols.len()-count[0],&count[1..],cols.len()-base.len());
    }
}
