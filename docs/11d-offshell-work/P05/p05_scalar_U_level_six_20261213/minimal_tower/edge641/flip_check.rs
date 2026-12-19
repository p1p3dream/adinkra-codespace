#![allow(dead_code)]
include!("algebra.inc");
type C = (i64, i64);
fn add(z: &mut C, w: C, s: i64) {
    z.0 += s * w.0;
    z.1 += s * w.1
}
fn ii(w: C) -> C {
    (-w.1, w.0)
}
fn run(gs: &[G]) {
    for q in 0..=3usize {
        // Highest spinor: kill gamma_{2j}+i gamma_{2j+1}.
        let mut v = [(0, 0); 16];
        for a in 0..16 {
            v[a] = (1, 0);
            for j in 0..4 {
                let g = mul(gs[2 * j], gs[2 * j + 1]);
                let old = v;
                for b in 0..16 {
                    add(&mut v[im(g, b)], ii(old[b]), -sg(g, b));
                }
            }
            if v.iter().any(|&x| x != (0, 0)) {
                break;
            }
        }
        assert_ne!(v, [(0, 0); 16]);
        for j in 0..4 {
            for a in 0..16 {
                let mut x = (0, 0);
                for b in 0..16 {
                    if im(gs[2 * j], b) == a {
                        add(&mut x, v[b], sg(gs[2 * j], b))
                    }
                    if im(gs[2 * j + 1], b) == a {
                        add(&mut x, ii(v[b]), sg(gs[2 * j + 1], b))
                    }
                }
                assert_eq!(x, (0, 0));
            }
        }
        let mut rows = vec![];
        for r in q..=4 {
            let mut t = vec![(0, 0); 4096];
            for m in (0u32..512).filter(|x| x.count_ones() == r as u32) {
                let mut h = [(0, 0); 16];
                for choice in 0..1usize << q {
                    let w = (0..q).fold(0u32, |x, j| x | (1 << (2 * j + ((choice >> j) & 1))));
                    if w & m != w {
                        continue;
                    }
                    let rest = m ^ w;
                    let s = (0..9)
                        .filter(|i| w >> i & 1 != 0)
                        .map(|i| sign(rest, i))
                        .product::<i64>();
                    let u = prod(gs, rest);
                    for j in 0..16 {
                        let z = (0..choice.count_ones()).fold(v[j], |z, _| ii(z));
                        add(&mut h[im(u, j)], z, s * sg(u, j));
                    }
                }
                let g = prod(gs, m);
                for i in 0..16 {
                    for j in 0..16 {
                        add(&mut t[256 * i + 16 * im(g, j) + j], h[i], sg(g, j));
                    }
                }
            }
            rows.push(t);
        }
        let mut f = vec![];
        let mut norms = vec![];
        for a in &rows {
            let d = a.iter().map(|(x, y)| x * x + y * y).sum::<i64>();
            assert!(d > 0);
            norms.push(d);
            let mut row = vec![];
            for b in &rows {
                let mut x = (0, 0);
                for i in 0..4096 {
                    let (r, s) = a[i];
                    let (t, u) = b[(i % 256 / 16) * 256 + i / 256 * 16 + i % 16];
                    x.0 += r * t + s * u;
                    x.1 += r * u - s * t;
                }
                assert_eq!(x.1, 0);
                row.push(x.0);
            }
            f.push(row);
        }
        let n = f.len();
        for i in 0..n {
            for j in 0..n {
                let z = (0..n)
                    .map(|l| {
                        let p = f[i][l] * f[l][j];
                        assert_eq!(p % norms[l], 0);
                        p / norms[l]
                    })
                    .sum::<i64>();
                assert_eq!(z, if i == j { norms[i] } else { 0 });
            }
        }
        println!("q{q} D={norms:?} flip Gram {f:?}");
        let mut a = f.clone();
        for i in 0..n {
            a[i][i] -= norms[i];
        }
        let mut b = a.clone();
        let k = reduce(&mut b, 32003);
        let mut c = f.clone();
        for i in 0..n {
            c[i][i] += norms[i];
        }
        assert_eq!(k + reduce(&mut c, 32003), n);
        assert_eq!(k, if q == 3 { 1 } else { 2 });
        for i in 0..n {
            for j in i + 1..n {
                let minor = a[i][i] * a[j][j] - a[i][j] * a[j][i];
                if k == 2 {
                    assert_eq!(minor == 0, (q, q + i, q + j) == (1, 1, 4));
                    if minor == 0 {
                        println!("dependent grades {},{}", q + i, q + j);
                    }
                } else {
                    assert_ne!(a[i][i] * a[j][j], 0)
                }
            }
        }
        if q == 2 {
            let det = f[0][0] * f[1][2] - f[1][0] * f[0][2];
            assert_ne!(det, 0);
            println!("mixed 23/24 determinant {det}");
        }
    }
}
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
    run(&alternate());
}
