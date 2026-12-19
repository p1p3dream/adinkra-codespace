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
// Exact rank on tiny signed rows; normalization by a common gcd is a row unit over Q.
fn exact(a: Vec<Vec<i64>>) -> usize {
    let mut rows = Fmap::<usize, Vec<i128>>::new();
    for r in a {
        let mut v = r.into_iter().map(i128::from).collect::<Vec<_>>();
        for i in 0..v.len() {
            if v[i] == 0 {
                continue;
            }
            if let Some(t) = rows.get(&i) {
                let m = v[i];
                for j in i..v.len() {
                    v[j] = v[j] * t[i] - t[j] * m;
                }
                let d = v.iter().fold(0i128, |mut x, &y| {
                    let mut u = y.abs();
                    while u != 0 {
                        (x, u) = (u, x % u)
                    }
                    x
                });
                if d > 0 {
                    for h in &mut v {
                        *h /= d;
                    }
                }
            } else {
                rows.insert(i, v);
                break;
            }
        }
    }
    rows.len()
}
fn addrow(piv: &mut Fmap<u32, Form>, mut r: Form, p: i64) {
    while let Some((i, t)) = r.pop_last() {
        let t = t % p;
        if t == 0 {
            continue;
        }
        if let Some(row) = piv.get(&i) {
            for (&k, &b) in row {
                *r.entry(k).or_default() -= b * t;
            }
        } else {
            let (mut a, mut b, mut c) = (t, p - 2, 1);
            while b > 0 {
                if b & 1 != 0 {
                    c = c * a % p;
                }
                a = a * a % p;
                b >>= 1;
            }
            assert_eq!((t * c).rem_euclid(p), 1);
            piv.insert(
                i,
                r.into_iter()
                    .filter_map(|(k, x)| (x % p != 0).then_some((k, x % p * c % p)))
                    .collect(),
            );
            break;
        }
    }
}
fn main() {
    for (gs, p) in [(gamma(), 65521), (alternate(), 32003)] {
        let mut base = Fmap::new();
        // Words X(q) times the image of a skew two-form.
        for i in 0..9 {
            for j in 0..i {
                for x in 0..16 {
                    for y in 0..=x {
                        let mut row = Form::new();
                        for (k, l) in [(x, y), (y, x)] {
                            for (a, b, s) in [(i, j, 1), (j, i, -1)] {
                                *row.entry(((k * 10 + a) * 16 + im(gs[b], l)) as u32)
                                    .or_default() += s * sg(gs[b], l);
                            }
                        }
                        addrow(&mut base, row, p);
                    }
                }
            }
        }
        let mut no = base.clone();
        for k in 0..16 {
            for l in 0..16 {
                let mut row = Form::new();
                for i in 0..9 {
                    row.insert(((k * 10 + i) * 16 + im(gs[i], l)) as u32, sg(gs[i], l));
                }
                addrow(&mut no, row, p);
            }
        }
        assert_eq!(2304 - no.len(), 44);
        println!(
            "{p}: two-form alone without trace: dim <= {}",
            2304 - no.len()
        );
        for mode in 0..2 {
            let mut piv = base.clone();
            for j in 0..9 {
                for x in 0..16 {
                    for y in 0..=x {
                        let mut row = Form::new();
                        for (k, l) in [(x, y), (y, x)] {
                            let mut term = |i: usize, g: G, s: i64| {
                                *row.entry(((k * 10 + i) * 16 + im(g, l)) as u32)
                                    .or_default() += s * sg(g, l)
                            };
                            if mode == 0 {
                                term(j, eye(), 2);
                                for i in 0..9 {
                                    term(i, mul(gs[i], gs[j]), -1);
                                }
                            } else {
                                term(j, eye(), 1);
                                term(9, gs[j], 1);
                            }
                        }
                        addrow(&mut piv, row, p);
                    }
                }
            }
            let n = if mode == 0 { 2304 } else { 2560 };
            assert_eq!(n - piv.len(), mode * 136);
            println!("mode {mode} rank {}/{n}", piv.len());
        }
        let mut rows = vec![];
        let mut basis = vec![];
        for m in (0u32..512).filter(|m| m.count_ones() == 4) {
            let g = prod(&gs, m);
            assert_eq!(mul(g, g), eye());
            let mut v = vec![0; 160];
            let mut u = vec![0; 256];
            for j in 0..16 {
                u[16 * im(g, j) + j] = sg(g, j);
            }
            basis.push(u);
            for i in 0..10 {
                let z = if i == 9 { g.map(|s| -s) } else { mul(gs[i], g) };
                for j in 0..16 {
                    if im(z, j) == 0 {
                        v[i * 16 + j] = sg(z, j);
                    }
                }
            }
            rows.push(v);
        }
        assert_eq!(exact(basis), 126);
        let r = exact(rows);
        assert_eq!(r, 99);
        println!(
            "126 independent four-forms, q=e0 evaluation rank {r} over Q; total <= {}",
            136 - (126 - r)
        );
        let mut trace = vec![];
        for j in 0..9 {
            for i in 0..j {
                let mut a = [0; 144];
                a[i * 16 + im(gs[j], 0)] = sg(gs[j], 0);
                a[j * 16 + im(gs[i], 0)] = -sg(gs[i], 0);
                let mut v = [0; 16];
                for k in 0..9 {
                    for l in 0..16 {
                        v[im(gs[k], l)] += sg(gs[k], l) * a[16 * k + l];
                    }
                }
                trace.push(
                    (0..144)
                        .map(|s| 9 * a[s] - sg(gs[s / 16], s % 16) * v[im(gs[s / 16], s % 16)])
                        .collect::<Vec<_>>(),
                );
            }
        }
        assert_eq!(exact(trace), 36);
        println!("fixed gamma-traceless map on 36 injective");
    }
}
