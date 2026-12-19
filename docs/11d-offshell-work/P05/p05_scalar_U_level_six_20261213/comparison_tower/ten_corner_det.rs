// Independent minuscule basis: every simple spin step has coefficient +1.
use std::collections::BTreeSet;
fn det(mut a: Vec<Vec<i128>>) -> i128 {
    let mut scale = 1;
    let mut sign = 1;
    for i in 0..18 {
        let Some(k) = (i..18).find(|&j| a[j][i] != 0) else {
            return 0;
        };
        if k != i {
            sign = -sign;
            a.swap(k, i);
        }
        let d = a[i][i];
        for j in i + 1..18 {
            for k in i + 1..18 {
                let x = a[j][k] * d - a[j][i] * a[i][k];
                assert_eq!(x % scale, 0);
                a[j][k] = x / scale;
            }
        }
        scale = d;
    }
    scale * sign
}
fn main() {
    let mut columns = Vec::new();
    for a in 0u8..8 {
        for b in a + 1..8 {
            for c in b + 1..8 {
                let occupied: Vec<u8> = (0..8).filter(|i| ![a, b, c].contains(i)).collect();
                for i in 0..8 {
                    for j in i..8 {
                        for k in j..8 {
                            let w: [usize; 3] = std::array::from_fn(|u| {
                                occupied
                                    .iter()
                                    .chain([i, j, k].iter())
                                    .filter(|&&z| z & (1 << u) != 0)
                                    .count()
                            });
                            if w == [6, 6, 4] {
                                columns.push([
                                    occupied[0],
                                    occupied[1],
                                    occupied[2],
                                    occupied[3],
                                    occupied[4],
                                    i,
                                    j,
                                    k,
                                ]);
                            }
                        }
                    }
                }
            }
        }
    }
    assert_eq!(columns.len(), 18);
    let mut pre = BTreeSet::new();
    for c in &columns {
        for (r, pairs) in [[(2, 1), (6, 5)], [(4, 2), (5, 3)], [(0, 4), (1, 5)]]
            .iter()
            .enumerate()
        {
            let steps = if r == 2 {
                vec![(0, 4), (1, 5), (2, 6), (3, 7)]
            } else {
                pairs.to_vec()
            };
            for (a, b) in steps {
                for j in 0..8 {
                    if c[j] != a || j < 5 && c[..5].contains(&b) {
                        continue;
                    }
                    let mut x = *c;
                    x[j] = b;
                    x[..5].sort();
                    x[5..].sort();
                    pre.insert((r, x));
                }
            }
        }
    }
    let mut rows = Vec::new();
    let mut bad = 0;
    for (r, x) in pre {
        let mut row = vec![0i128; 18];
        for j in 0..8 {
            let from = x[j];
            let to = match r {
                0 => match from {
                    1 => 2,
                    5 => 6,
                    _ => continue,
                },
                1 => match from {
                    2 => 4,
                    3 => 5,
                    _ => continue,
                },
                _ => {
                    if from >= 4 {
                        from - 4
                    } else {
                        continue;
                    }
                }
            };
            if j < 5 && x[..5].contains(&to) {
                continue;
            }
            let mut y = x;
            y[j] = to;
            y[..5].sort();
            y[5..].sort();
            let k = columns.iter().position(|w| *w == y).unwrap();
            let coeff =
                if j < 5 && j.abs_diff(y[..5].iter().position(|&u| u == to).unwrap()) % 2 == 1 {
                    -1
                } else {
                    1
                };
            row[k] += coeff;
            if coeff < 0 {
                bad += 1
            }
        }
        rows.push(row);
    }
    let k = columns
        .iter()
        .position(|w| *w == [0, 1, 2, 3, 7, 7, 7, 7])
        .unwrap();
    let mut piv = vec![];
    let mut base = vec![];
    for i in (0..rows.len()).rev() {
        let mut y = rows[i].clone();
        for (p, v) in &base {
            let v: &Vec<i128> = v;
            let d: i128 = y[*p];
            for j in 0..18 {
                y[j] = (v[*p] * y[j] - d * v[j]) % 65521;
            }
        }
        if let Some(p) = y.iter().position(|&z| z != 0) {
            piv.push(i);
            base.push((p, y));
        }
    }
    assert_eq!(piv.len(), 17);
    let mut a: Vec<_> = piv.iter().map(|&i| rows[i].clone()).collect();
    let mut w = vec![0; 18];
    w[k] = 1;
    a.push(w);
    let d = det(a.clone());
    assert_eq!(d, -62208);
    println!("{} lowering rows, {bad} negative wedge steps; pivots {piv:?}, witness {:?} determinant {d}",rows.len(),columns[k]);
    a[17] = a[0].clone();
    assert_eq!(det(a), 0);
}
