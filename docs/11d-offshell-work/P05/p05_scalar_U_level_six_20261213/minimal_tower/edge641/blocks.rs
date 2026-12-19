#![allow(dead_code)]
include!("four.inc");
type Z = i64;
type Mat = [[Z; 16]; 16];
fn product(a: Mat, b: Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..16).map(|k| a[i][k] * b[k][j]).sum()))
}
fn alternate() -> Vec<G> {
    let mut gamma = [[[0; 16]; 16]; 9];
    // Symmetric real Clifford frame from binary X,Z products found by a
    // small consistency search on F2^6: seven skew matrices on 8.
    let skew: Vec<usize> = (1usize..64)
        .filter(|&t| ((t & 7) & (t >> 3)).count_ones() % 2 == 1)
        .collect();
    let mut chosen = vec![];
    fn pick(allow: &[usize], w: &mut Vec<usize>) -> bool {
        if w.len() == 7 {
            return true;
        }
        for (i, &t) in allow.iter().enumerate() {
            let ok: Vec<_> = allow[i + 1..]
                .iter()
                .copied()
                .filter(|&u| (((t & 7) & (u >> 3)) ^ ((u & 7) & (t >> 3))).count_ones() % 2 == 1)
                .collect();
            w.push(t);
            if pick(&ok, w) {
                return true;
            }
            w.pop();
        }
        false
    }
    assert!(pick(&skew, &mut chosen));
    chosen.push(0);
    for j in 0..8 {
        let t = chosen[j];
        for k in 0..8 {
            let s = (-1i64).pow((k & (t >> 3)).count_ones());
            let i = k ^ (t & 7);
            gamma[j][i + 8][k] = s;
            gamma[j][k][i + 8] = s;
        }
    }
    for k in 0..16 {
        gamma[8][k][k] = if k < 8 { 1 } else { -1 };
    }
    for i in 0..9 {
        for j in 0..9 {
            let a = product(gamma[i], gamma[j]);
            let b = product(gamma[j], gamma[i]);
            for r in 0..16 {
                for s in 0..16 {
                    assert_eq!(a[r][s] + b[r][s], 2 * Z::from(i == j && r == s));
                }
            }
        }
    }
    gamma
        .iter()
        .map(|g| std::array::from_fn(|j| (0..16).map(|i| (i as i32 + 1) * g[i][j] as i32).sum()))
        .collect()
}
fn main() {
    let gs = alternate();
    let delta = |g: G| {
        let t = im(g, 0);
        assert!((0..16).all(|i| im(g, i) == (i ^ t)));
        t
    };
    let p = 65521i64;
    for d in [2u32, 3] {
        let n = if d == 2 { 240 } else { 1120 };
        let mut ix = Fmap::new();
        for m in (0..65536u32).filter(|m| m.count_ones() == d) {
            ix.insert(m, 2 * ix.len());
        }
        assert_eq!(ix.len() * 2, n);
        let mut base = vec![];
        let mut ext = vec![];
        for id in 0..16usize {
            let mut piv = vec![None::<Vec<i64>>; n];
            let mut used = 0;
            for mode in 0..2 {
                let mut rows = vec![];
                if mode == 0 {
                    for m in (0..512u32).filter(|m| (2..=4).contains(&m.count_ones())) {
                        let g = prod(&gs, m);
                        let t = delta(g);
                        for f in (0..65536u32).filter(|f| {
                            f.count_ones() == d - 1
                                && (0..16).filter(|&i| f >> i & 1 == 1).fold(t, |a, i| a ^ i) == id
                        }) {
                            let mut row = vec![0; n];
                            for j in 0..16 {
                                let i = im(g, j);
                                if f >> i & 1 != 0 {
                                    continue;
                                }
                                let k = ix[&(f | 1 << i)];
                                let a = sign(f, i) * sg(g, j);
                                match m.count_ones() {
                                    2 => row[k + 1] = a,
                                    3 => row[k] = a,
                                    _ => {
                                        row[k] = a;
                                        row[k + 1] = -a;
                                    }
                                }
                            }
                            rows.push(row);
                        }
                    }
                } else {
                    for f in (0..65536u32).filter(|f| f.count_ones() == d - 2) {
                        let j = if f == 0 {
                            id
                        } else {
                            id ^ f.trailing_zeros() as usize
                        };
                        for i in 0..8 {
                            for b in 0..2 {
                                let mut row = vec![0; n];
                                for r in 0..2 {
                                    let g = gs[i + r];
                                    let x = im(g, j);
                                    delta(g);
                                    if f >> x & 1 != 0 {
                                        continue;
                                    }
                                    let h = f | 1 << x;
                                    for y in 0..16 {
                                        if h >> y & 1 != 0 {
                                            continue;
                                        }
                                        let k = ix[&(h | 1 << y)] + b;
                                        row[k] += sg(g, j)
                                            * sg(g, y)
                                            * sign(f, x)
                                            * sign(h, y)
                                            * (1 - 2 * r as i64);
                                    }
                                }
                                rows.push(row);
                            }
                        }
                    }
                }
                for mut row in rows {
                    for i in (0..n).rev() {
                        let t = row[i] % p;
                        if t == 0 {
                            continue;
                        }
                        if let Some(z) = &piv[i] {
                            for (x, &v) in row.iter_mut().zip(z) {
                                *x -= v * t;
                            }
                        } else {
                            let mut f = t;
                            let mut a = p - 2;
                            let mut s = 1;
                            while a > 0 {
                                if a % 2 != 0 {
                                    s = s * f % p;
                                }
                                f = f * f % p;
                                a /= 2;
                            }
                            assert_eq!((t * s).rem_euclid(p), 1);
                            piv[i] = Some(row[..i].iter().map(|&x| x % p * s % p).collect());
                            used += 1;
                            break;
                        }
                    }
                }
                if mode == 0 {
                    base.push(n - used)
                } else {
                    ext.push(n - used)
                }
            }
        }
        println!("degree {d}: base {base:?}, no128 {ext:?}");
        assert_eq!(base.iter().sum::<usize>(), if d == 2 { 576 } else { 231 });
        assert_eq!(ext.iter().sum::<usize>(), if d == 2 { 448 } else { 0 });
    }
}
