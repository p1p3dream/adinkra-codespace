include!("../minimal_tower/edge641/nucleus.inc");
fn dir(mask: usize, i: usize) -> i64 {
    if (mask & ((1 << i) - 1)).count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn element(mut a: usize, g: &[G], mut w: i32) -> i32 {
    while a != 0 {
        let j = a.ilog2() as usize;
        w = w.signum() * g[j][w.unsigned_abs() as usize - 1];
        a -= 1 << j
    }
    w
}
fn det(a: &[[i64; 7]], j: usize, mask: usize) -> i64 {
    if a.is_empty() {
        assert_eq!(mask, 0);
        return 1;
    }
    (0..7)
        .filter(|&i| mask >> i & 1 == 1)
        .map(|i| dir(mask, i) * a[0][i] * det(&a[1..], j + 1, mask - (1 << i)))
        .sum()
}
fn main() {
    let g = gamma();
    let mut table = Fmap::new();
    for v in 0..9usize {
        for w in 2..=16 {
            let mut outputs = [[[0i64; 16]; 9]; 7];
            outputs[6][v][w as usize - 1] = 1;
            for k in 2..=3 {
                for c in
                    (0usize..512).filter(|a| a.count_ones() == k - 1 || a.count_ones() == k + 1)
                {
                    let b = c ^ (1 << v);
                    if b.count_ones() != k {
                        continue;
                    }
                    let y = element(b, &g, 1);
                    if y.abs() != w {
                        continue;
                    }
                    let id = c.count_ones() as usize - 1;
                    let normalization = match id {
                        0 => 8,
                        1 => 7,
                        2 => 3,
                        3 => 4,
                        _ => unreachable!(),
                    };
                    for l in 0..9 {
                        let m = c ^ (1 << l);
                        if m.count_ones() != k {
                            continue;
                        }
                        let z = element(m, &g, 1);
                        let s = z.unsigned_abs() as usize - 1;
                        let coeff = i64::from(y.signum() * z.signum()) * dir(c, l) * dir(c, v);
                        outputs[id][l][s] += coeff;
                        outputs[k as usize + 2][l][s] +=
                            coeff * (168 * i64::from(v == l) - 168 / normalization);
                    }
                }
            }
            // Direct orthogonal projection 9 I - gamma^t gamma
            for j in 0..9 {
                for u in 1..=16 {
                    let r: [i64; 7] = std::array::from_fn(|b| {
                        9 * outputs[b][j][u - 1]
                            - (0..9)
                                .map(|i| {
                                    let z = g[j][u - 1];
                                    let t = z.signum() * g[i][z.unsigned_abs() as usize - 1];
                                    t.signum() as i64 * outputs[b][i][t.unsigned_abs() as usize - 1]
                                })
                                .sum::<i64>()
                    });
                    if r != [0; 7] {
                        table.entry(r).or_insert((v, w - 1, j, u - 1));
                    }
                }
            }
        }
    }
    let mut done = [false; 6];
    let rows: Vec<_> = table.keys().copied().collect();
    for a in 3..rows.len() {
        for b in 2..a {
            for c in 1..b {
                for d in 0..c {
                    let sel = [rows[d], rows[c], rows[b], rows[a]];
                    for i in [1, 2, 4, 5] {
                        if !done[i] {
                            let n = det(&sel, 0, 1 + 8 + 64 + (1 << i));
                            if n != 0 {
                                done[i] = true;
                                println!("extra column {i}, det {n}: {:?}", sel.map(|r| table[&r]));
                                for r in sel {
                                    println!("  {r:?}")
                                }
                            }
                        }
                    }
                    if [1, 2, 4, 5].iter().all(|&i| done[i]) {
                        println!("all four augmented 4x4 minors nonzero; all six channels usable");
                        return;
                    }
                }
            }
        }
    }
    panic!("rank failure")
}
