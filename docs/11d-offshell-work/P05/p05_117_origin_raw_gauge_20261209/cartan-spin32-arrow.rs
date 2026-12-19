type Z = (i64, i64);
fn plus((a, b): Z, (c, d): Z) -> Z {
    (a + c, b + d)
}
fn times((a, b): Z, (c, d): Z) -> Z {
    (a * c - b * d, a * d + b * c)
}
fn sc(k: i64, (a, b): Z) -> Z {
    (k * a, k * b)
}
fn gamma(a: usize, s: usize) -> (usize, Z) {
    if a == 10 {
        return (s, (1 - 2 * (s.count_ones() % 2) as i64, 0));
    }
    let k = a / 2;
    let t = 1 - 2 * ((s & ((1 << k) - 1)).count_ones() % 2) as i64;
    (
        s ^ (1 << k),
        if a % 2 == 0 {
            (t, 0)
        } else {
            (0, t * (1 - 2 * ((s >> k) & 1) as i64))
        },
    )
}
fn word(w: &[usize], mut s: usize) -> (usize, Z) {
    let mut c = (1, 0);
    for &a in w.iter().rev() {
        let (t, b) = gamma(a, s);
        s = t;
        c = times(c, b)
    }
    (s, c)
}
fn bil(a: usize, w: &[usize], b: usize) -> Z {
    let (s, c) = word(w, b);
    let (t, d) = word(&[0, 2, 4, 6, 8, 10], s);
    if a == t {
        times(c, d)
    } else {
        (0, 0)
    }
}
fn f(kind: usize, a: usize, b: usize, x: usize, s: usize, u: usize, v: usize) -> Z {
    let mut z = (0, 0);
    match kind {
        0 => {
            let (t, c) = word(&[a, b], x);
            z = times(c, times(bil(t, &[], s), bil(u, &[], v)));
        }
        1 => {
            for k in 0..11 {
                if k != a && k != b {
                    let (t, c) = gamma(k, x);
                    z = plus(z, times(c, times(bil(t, &[], s), bil(u, &[a, b, k], v))));
                }
            }
        }
        _ => {
            for k in 0..11 {
                for l in k + 1..11 {
                    if ![a, b].contains(&k) && ![a, b].contains(&l) {
                        let (t, c) = word(&[k, l], x);
                        z = plus(z, times(c, times(bil(t, &[], s), bil(u, &[a, b, k, l], v))));
                    }
                }
            }
        }
    }
    z
}
fn main() {
    for a in 0..11 {
        for b in 0..11 {
            for s in 0..32 {
                let (t, c) = word(&[a, b], s);
                let (u, d) = word(&[b, a], s);
                assert_eq!(t, u);
                assert_eq!(plus(c, d), (if a == b { 2 } else { 0 }, 0));
            }
        }
    }
    for i in 0..32 {
        for j in 0..32 {
            assert_eq!(bil(i, &[], j), sc(-1, bil(j, &[], i)));
            for a in 0..11 {
                assert_eq!(bil(i, &[a], j), bil(j, &[a], i));
            }
        }
    }
    let ps: Vec<_> = (0..11)
        .flat_map(|a| (a + 1..11).map(move |b| [a, b]))
        .collect();
    let mut first = None;
    let mut nz = 0usize;
    for u in 0..32 {
        for v in u + 1..32 {
            let val: Vec<_> = ps
                .iter()
                .map(|&[a, b]| {
                    let mut ar = [[(0, 0); 3]; 32];
                    for s in 0..32 {
                        if s == u || s == v {
                            continue;
                        }
                        // Literal coefficient with output theta pair u<v: insertion/deletion sign
                        // is absorbed by taking the alternating triple in order (s,u,v).
                        let (t, c) = word(&[a, b], s);
                        let c = sc(if a % 2 == b % 2 { 1 } else { -1 }, c); // word on S*, gamma-dual = -gamma^T
                        for k in 0..3 {
                            let g = plus(
                                plus(f(k, a, b, 0, s, u, v), f(k, a, b, 0, u, v, s)),
                                f(k, a, b, 0, v, s, u),
                            );
                            ar[t][k] = times(sc(-1, c), g);
                        }
                    }
                    ar
                })
                .collect();
            for (i, ab) in ps.iter().enumerate() {
                for s in 0..32 {
                    let mut ar = [(0, 0); 3];
                    for (j, cd) in ps.iter().enumerate() {
                        let p = 90 * (i == j) as i64
                            - 10 * ab.iter().filter(|a| cd.contains(a)).count() as i64
                            + 2;
                        for k in 0..3 {
                            ar[k] = plus(ar[k], sc(p, val[j][s][k]));
                        }
                    }
                    if ar == [(0, 0); 3] {
                        continue;
                    }
                    nz += 1;
                    if let Some((rr, aa)) = first {
                        let aa: [Z; 3] = aa;
                        for k in 0..3 {
                            for l in k + 1..3 {
                                let d = plus(times(aa[k], ar[l]), sc(-1, times(aa[l], ar[k])));
                                if d != (0, 0) {
                                    println!("rank 2 minor columns {k},{l}; row {rr:?} {aa:?}; row {:?} {ar:?}; det {d:?}",(u,v,i,s));
                                    return;
                                }
                            }
                        }
                    } else {
                        first = Some(((u, v, i, s), ar))
                    }
                }
            }
        }
    }
    println!("rank ≤1 on these candidates, first {first:?}, nonzeros {nz}");
}
