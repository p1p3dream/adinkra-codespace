// Momentum jets of the 4D gauge presentation only. Integer, no kinetic samples.
#[allow(dead_code)]
mod a {
    include!("../../p05_117_transverse_restriction_20261212/regular/controls4/gauge.rs");
    type W = Vec<i128>;
    type Rows = std::collections::BTreeMap<usize, W>;
    fn unit(n: usize, i: usize) -> W {
        let mut w = vec![0; n];
        w[i] = 1;
        w
    }
    fn plusrow(v: &mut W, w: &[i128], k: i128) {
        for (x, y) in v.iter_mut().zip(w) {
            *x += k * y
        }
    }
    fn reduce(v: &mut W, b: &Rows) {
        for (&i, w) in b {
            let c = v[i];
            assert_eq!(w[i], 1);
            plusrow(v, w, -c)
        }
    }
    fn kernel(rows: Vec<W>) -> (Rows, Vec<W>) {
        let n = rows[0].len();
        let d = rows.len();
        let mut b = Rows::new();
        let mut k = vec![];
        for (j, mut v) in rows.into_iter().enumerate() {
            v.extend(unit(d, j).into_iter().map(|x| x * (1i128 << 48) * 3));
            reduce(&mut v, &b);
            if let Some(i) = v[..n].iter().position(|&x| x != 0) {
                let z = v[i];
                assert!(v.iter().all(|x| x % z == 0), "n={n} j={j} z={z}");
                for x in &mut v {
                    *x /= z;
                }
                b.insert(i, v);
            } else {
                let mut q = v[n..].to_vec();
                let d = q.iter().fold(0, |mut a, b| {
                    let mut r = b.abs();
                    while r != 0 {
                        (a, r) = (r, a % r);
                    }
                    a
                });
                for x in &mut q {
                    *x /= d;
                }
                k.push(q);
            }
        }
        for w in b.values_mut() {
            w.truncate(n);
        }
        (b, k)
    }
    fn ell(x: &[i128]) -> [V; 4] {
        std::array::from_fn(|i| x[16 * i..16 * i + 16].try_into().unwrap())
    }
    fn gate(p: P, x: &[i128]) -> W {
        let w = old(p, ell(x));
        let mut a = w[..4].concat();
        a.extend((0..4).map(|i| w[4][i]));
        a.extend((0..4).map(|i| w[5][4 * i]));
        a
    }
    fn axis(j: usize, v: i128) -> P {
        let mut p = [[0; 2]; 2];
        p[j / 2][j % 2] = v;
        p
    }
    fn jet(x: &W, b: &Rows, j: usize) -> W {
        // cubic polynomial, 12 times the linear coefficient
        let mut w = vec![0; 72];
        for t in [1, -1, 2, -2] {
            plusrow(
                &mut w,
                &gate(axis(j, t), x),
                if t.abs() == 1 { 8 * t } else { -t / 2 },
            );
        }
        reduce(&mut w, b);
        w
    }
    pub fn run() {
        let z = [[0; 2]; 2];
        let (b, ker) = kernel((0..64).map(|i| gate(z, &unit(64, i))).collect());
        assert_eq!((b.len(), ker.len()), (40, 24));
        let dropped = (0..64)
            .filter(|i| if *i < 32 { i & 12 == 0 } else { i & 3 == 0 })
            .collect::<Vec<_>>();
        let (mut params, empty) = kernel(dropped.iter().map(|&i| unit(64, i)).collect());
        assert!(empty.is_empty());
        for &i in &dropped {
            assert_eq!(gate(z, &unit(64, i)), vec![0; 72]);
        }
        let mut active = vec![];
        for mut w in ker {
            reduce(&mut w, &params);
            if let Some(i) = w.iter().position(|&c| c != 0) {
                let c = w[i];
                assert_eq!(c.abs(), 1);
                for x in &mut w {
                    *x *= c;
                }
                params.insert(i, w.clone());
                active.push((i, w));
            }
        }
        assert_eq!(active.len(), 8);
        let mut hits_count = 0;
        for (i, w) in &active {
            let mut hits = vec![];
            for j in 0..4 {
                let mut v = ell(w).map(|x| op(z, j, 1, x)).concat();
                for (&k, r) in &params {
                    let c = v[k];
                    plusrow(&mut v, r, -c);
                    if c != 0 && !dropped.contains(&k) {
                        hits.push((j, k, c));
                    }
                }
                assert_eq!(v, vec![0; 64]);
            }
            hits_count += hits.len();
            println!(
                "{}: {:?} Q targets {:?}",
                i,
                w.iter()
                    .enumerate()
                    .filter(|(_, x)| **x != 0)
                    .collect::<Vec<_>>(),
                hits
            );
        }
        let jac = active
            .iter()
            .map(|(_, w)| (0..4).map(|j| jet(w, &b, j)).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let mut v = vec![];
        let mut s = vec![];
        for (i, (k, _)) in active.iter().enumerate() {
            if (k % 16).count_ones() % 2 == 1 {
                v.push(i)
            } else {
                s.push(i)
            }
        }
        assert_eq!((v.len(), s.len()), (4, 4));
        let block = |idx: &Vec<usize>| idx.iter().flat_map(|&i| jac[i].clone()).collect::<Vec<_>>();
        let g = block(&v);
        let h = block(&s);
        println!(
            "metric,spinor {:?} {:?}; symbol ranks {}, {} ",
            v,
            s,
            rank(g.clone()),
            rank(h.clone())
        );
        assert_eq!((rank(g), rank(h)), (10, 16));
        assert_eq!(hits_count, 8);
        let mut found = vec![];
        for a in 0usize..256 {
            let order = (0..4).map(|i| (a >> (2 * i)) & 3).collect::<Vec<_>>();
            if (0..4).any(|i| !order.contains(&i)) {
                continue;
            }
            for sign in 0usize..8 {
                let sym = (0..4).all(|i| {
                    (0..i).all(|j| {
                        let mut z = jac[v[order[i]]][j].clone();
                        plusrow(
                            &mut z,
                            &jac[v[order[j]]][i],
                            if ((sign >> i) ^ (sign >> j)) & 1 == 0 {
                                -1
                            } else {
                                1
                            },
                        );
                        z.iter().all(|&t| t == 0)
                    })
                });
                if sym {
                    found.push((order.clone(), sign));
                }
            }
        }
        println!(
            "momentum order and sign mask for metric symmetry {:?}",
            found
        );
        assert_eq!(found.len(), 1);
        assert_eq!(found[0], (vec![0, 2, 1, 3], 0));
        let mut flipped = 0;
        for i in 0..4 {
            for j in 0..i {
                let mut t = jac[v[found[0].0[i]]][j].clone();
                plusrow(&mut t, &jac[v[found[0].0[j]]][i], 1);
                if t.iter().any(|k| *k != 0) {
                    flipped += 1;
                }
            }
        }
        assert_eq!(flipped, 6);
        // After gamma trace use ids 0,1 for left and 2,3 for right.
        // Each same-chirality anticommutator must vanish.
        let mut rows = vec![];
        for a in 0..2 {
            for b in 0..2 {
                let action = |i: usize| {
                    if i < 2 {
                        if a == i {
                            None
                        } else {
                            Some((b + 2, if a == 0 { 1 } else { -1 }))
                        }
                    } else {
                        if b == i - 2 {
                            None
                        } else {
                            Some((a, if b == 0 { 1 } else { -1 }))
                        }
                    }
                };
                for x in 0..4 {
                    for y in x..4 {
                        if x / 2 != y / 2 {
                            continue;
                        }
                        let mut row = vec![0; 16];
                        for (i, j) in [(x, y), (y, x)] {
                            if let Some((z, c)) = action(i) {
                                row[4 * z + j] += c;
                            }
                        }
                        rows.push(row);
                    }
                }
            }
        }
        let first = rank(rows.clone());
        assert_eq!(first, 8);
        for d in [0, 2] {
            let mut row = vec![0; 16];
            row[4 * d + d + 1] = 1;
            row[4 * (d + 1) + d] = -1;
            rows.push(row);
        }
        assert_eq!(rank(rows), 10);
        let relations = 16 - 4 + (16 - first) - 6;
        let reference = (relations - 4) * 16;
        let actual = 72 - 16 * 4 + 16;
        let kernel = actual + 16 * relations - reference;
        assert_eq!((relations, reference, actual, kernel), (14, 160, 24, 88));
        println!("vertex pivots 40; identities 16; residual columns 8; momentum axes rank 8 each; wrong signs rejected {flipped}/6");
        println!("quadratic ranks 8,10; H4 relation generators {relations}; ranks M={actual}, N={reference}, K={kernel}, K mod 16={}",kernel%16);
        for j in 0..4 {
            assert_eq!(rank(jac.iter().map(|u| u[j].clone()).collect()), 8);
        }
    }
}
fn main() {
    a::run();
}
