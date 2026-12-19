type V = [i64; 16];
fn basis(i: usize) -> V {
    std::array::from_fn(|j| i64::from(i == j))
}
fn sign(x: usize) -> i64 {
    1 - 2 * (x.count_ones() as i64 % 2)
}
fn g(i: usize, u: V) -> V {
    let mut z = [0; 16];
    for (j, v) in u.into_iter().enumerate() {
        if i == 8 {
            z[j] += v * sign(j);
            continue;
        }
        let b = 1 << (i % 4);
        if (j & b != 0) == (i >= 4) {
            z[j ^ b] += v * sign(j & (b - 1));
        }
    }
    z
}
fn pair(a: V, b: V) -> i64 {
    (0..16).map(|j| sign(j & 10) * a[j] * b[15 - j]).sum()
}
fn prod(w: &[usize], q: V) -> V {
    w.iter().rev().fold(q, |s, &i| g(i, s))
}
fn main() {
    let q: V = std::array::from_fn(|j| i64::from(j == 0 || j == 14));
    assert_eq!(pair(q, q), 0);
    for i in 0..9 {
        for j in 0..16 {
            let x = basis(j);
            for k in 0..16 {
                assert_eq!(pair(g(i, x), basis(k)), pair(x, g(i, basis(k))));
            }
            for l in 0..9 {
                let f = g(i, g(l, x));
                let z = g(l, g(i, x));
                let d = if i == 8 && l == 8 {
                    2
                } else {
                    i64::from(i < 8 && l == (i ^ 4))
                };
                for b in 0..16 {
                    assert_eq!(f[b] + z[b], x[b] * d)
                }
            }
        }
    }
    let t = [4, 1, 6];
    assert_eq!(prod(&t, q), [0; 16]);
    for v in 0..9 {
        let mut c = [0; 16];
        for (a, &x) in t.iter().enumerate() {
            if x ^ 4 != v {
                continue;
            }
            let mut w = t.to_vec();
            w.remove(a);
            let r = prod(&w, q);
            for j in 0..16 {
                c[j] += (1 - 2 * (a as i64 % 2)) * r[j]
            }
        }
        assert_eq!(c, [0; 16]);
    }
    let eval = |i: usize, j: usize, w: &[usize]| pair(g(i, q), prod(w, g(j, q)));
    for (i, w, ans) in [(2, vec![0, 1, 6], 1), (7, vec![0, 6], -1)] {
        let a = eval(i, 5, &w);
        let b = eval(5, i, &w);
        assert_eq!((a, b), (ans, -ans));
        assert_eq!(eval(i, i, &w), 0);
        // Independent sparse matrix units for the alternating two-slot inclusion.
        let mut total = 0;
        for u in 0..16 {
            for v in u + 1..16 {
                let y = g(i, q);
                let z = g(5, q);
                total += (y[u] * z[v] - y[v] * z[u]) * pair(basis(u), prod(&w, basis(v)));
            }
        }
        assert_eq!(total, ans);
        println!("axes {i},5 blade {w:?}: {a}, reverse {b}, wedge {total}");
    }
    assert_ne!(prod(&[1, 6], basis(4)), [0; 16]);
    assert_eq!(prod(&[0, 1, 6], basis(12)), basis(11));
    assert_eq!(prod(&[0, 6], basis(12)), basis(9));
    println!("CAR, transpose, 9 contractions and both hook probes passed");
}
