#![allow(dead_code)]
include!("algebra.inc");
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
fn altseed() -> (Vec<G>, Form, Vec<Form>) {
    let g = alternate();
    let mut f = vec![vec![Form::new(); 9]; 9];
    for i in 0..9 {
        for j in 0..9 {
            if i != j {
                let a = mul(g[i], g[j]);
                for k in 0..16 {
                    let l = a[k].unsigned_abs() as usize - 1;
                    if l > k {
                        f[i][j].insert((1 << l) | (1 << k), i64::from(a[k].signum()));
                    }
                }
            }
        }
    }
    let mut om = Form::new();
    for i in 0..9 {
        for j in 0..9 {
            let mut sq = Form::new();
            for k in 0..9 {
                plus(&mut sq, &wedge(&f[i][k], &f[k][j]), 1);
            }
            plus(&mut om, &wedge(&sq, &sq), 1);
        }
    }
    let gcd = om.values().fold(0i64, |mut a, &b| {
        let mut y = b.abs();
        while y != 0 {
            (a, y) = (y, a % y)
        }
        a
    });
    assert!(gcd > 0);
    for x in om.values_mut() {
        *x /= gcd;
    }
    for i in 0..9 {
        for j in 0..i {
            assert!(act(mul(g[i], g[j]), &om).is_empty());
        }
    }
    let psi: Vec<_> = g.iter().map(|&x| act(x, &om)).collect();
    (g, om, psi)
}
// Each coefficient here is computed by moving the charge through the creation operator.
const P: i64 = 32003;
fn rank(v: &[Form]) -> usize {
    let mut piv = Fmap::<u32, Form>::new();
    for t in v {
        let mut a = t.clone();
        while let Some((n, s)) = a.pop_last() {
            let s = s % P;
            if s == 0 {
                continue;
            }
            if let Some(w) = piv.get(&n) {
                for (&k, &x) in w {
                    *a.entry(k).or_default() -= s * x
                }
            } else {
                let inv = (1..P).find(|z| (z * s).rem_euclid(P) == 1).unwrap();
                piv.insert(
                    n,
                    a.iter()
                        .filter(|(_, x)| **x % P != 0)
                        .map(|(&i, x)| (i, x % P * inv % P))
                        .collect(),
                );
                break;
            }
        }
    }
    piv.len()
}
fn main() {
    let (g, om, _) = altseed();
    let mut f = vec![];
    for m in (0u32..512).filter(|x| [0, 1, 3, 4].contains(&x.count_ones())) {
        let h = prod(&g, m);
        let mut t = if m == 0 { om.clone() } else { act(h, &om) };
        t.retain(|_, x| *x != 0);
        f.push((m.count_ones(), h, t));
    }
    // One final spin column, or selected adjoint components.
    for spin in [true, false] {
        let n = if spin { 4 } else { 7 };
        let mut ranks = vec![];
        for k in [2u32, 3, 4, 0, 1] {
            let mask = match k {
                2 => 0b100100,
                3 => 0b101100,
                4 => 0b101110,
                1 => 0b1000,
                _ => 0,
            };
            let charge = prod(&g, mask);
            let mut columns = vec![Form::new(); n];
            for y in if spin {
                vec![1, 4, 9]
            } else {
                vec![3, 5, 9, 17, 65, 129, 257, 6, 12, 24, 48, 96, 192, 384]
            } {
                let b = prod(&g, y);
                for &(r, h, ref a) in &f {
                    let tag = match r {
                        0 => 0,
                        1 => 1,
                        3 => {
                            if spin {
                                2
                            } else {
                                3
                            }
                        }
                        _ => {
                            if spin {
                                3
                            } else {
                                4
                            }
                        }
                    };
                    let modes = if spin {
                        vec![(tag, h)]
                    } else if r == 0 {
                        vec![(tag, b)]
                    } else {
                        vec![
                            (tag, mul(h, b)),
                            (if r == 1 { 2 } else { tag + 2 }, mul(b, h)),
                        ]
                    };
                    for (l, u) in modes {
                        for t in 0..16 {
                            let (i, j) = (im(charge, t), im(u, t));
                            let s = sg(charge, t) * sg(u, t);
                            let enc = |a: u32| y * 65536 + a;
                            if spin {
                                if j == y as usize {
                                    for (&m, &v) in a {
                                        if m >> i & 1 != 0 {
                                            *columns[l].entry(enc(m ^ (1 << i))).or_default() +=
                                                s * v * sign(m, i);
                                        }
                                    }
                                }
                            } else {
                                // iota_i (e_j wedge a) = delta_ij a - e_j wedge iota_i a
                                for (&m, &v) in a {
                                    if i == j {
                                        *columns[l].entry(enc(m)).or_default() += s * v;
                                    }
                                    if m >> i & 1 != 0 {
                                        let z = m ^ (1 << i);
                                        if z >> j & 1 == 0 {
                                            *columns[l].entry(enc(z | (1 << j))).or_default() -=
                                                s * v * sign(m, i) * sign(z, j);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            let d = rank(&columns);
            println!("spin={spin} grade {k}: {d}");
            ranks.push(d);
        }
        assert_eq!(&ranks[..2], if spin { &[3, 4] } else { &[3, 3] });
    }
}
