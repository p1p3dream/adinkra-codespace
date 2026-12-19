// Independent octonion frame. Products act right to left on signed basis indices.
fn g(i: usize, x: usize) -> (usize, i64) {
    if i == 8 {
        return (x, if x < 8 { 1 } else { -1 });
    }
    if i == 7 {
        return (x ^ 8, 1);
    }
    let a = i + 1;
    let b = x % 8;
    let mut sign = if x >= 8 { 1 } else { -1 };
    if a == b {
        sign = -sign
    } else if b != 0 {
        let mut n = 0;
        for [j, k, l] in [
            [1, 2, 3],
            [1, 4, 5],
            [1, 7, 6],
            [2, 4, 6],
            [2, 5, 7],
            [3, 4, 7],
            [3, 6, 5],
        ] {
            for (u, v) in [(j, k), (k, l), (l, j)] {
                if (u, v) == (a, b) {
                    n += 1
                }
                if (u, v) == (b, a) {
                    n += 1;
                    sign = -sign
                }
            }
        }
        assert_eq!(n, 1);
    }
    ((x ^ 8) ^ a, sign)
}
fn chain(w: &[usize], mut x: usize) -> (usize, i64) {
    let mut t = 1;
    for &i in w.iter().rev() {
        let (y, s) = g(i, x);
        x = y;
        t *= s;
    }
    (x, t)
}
fn main() {
    for i in 0..9 {
        for j in 0..=i {
            for x in 0..16 {
                let (y, t) = chain(&[i, j], x);
                let (z, u) = chain(&[j, i], x);
                assert_eq!(y, z);
                assert_eq!(t + u, if i == j { 2 } else { 0 });
                if i == j {
                    assert_eq!(x, y);
                }
            }
        }
    }

    let mut all = 0;
    for i in 0..9 {
        for j in 0..i {
            for k in 0..j {
                let mut y = vec![[0i64; 2]; 65536];
                let mut e = vec![[0i64; 3]; 9 * 256];
                {
                    for mask in 0u32..512 {
                        let jset: Vec<usize> = (0..9).filter(|h| mask >> h & 1 != 0).collect();
                        let shared = jset.iter().filter(|h| [i, j, k].contains(*h)).count();
                        let d = match (jset.len(), shared) {
                            (2, 0) => 0,
                            (2, 1) => 1,
                            (3, 0) => 2,
                            _ => continue,
                        };
                        let mut ji = jset.clone();
                        ji.extend([i, j, k]);
                        for r in 0..16 {
                            let (v, t) = chain(&ji, r);
                            for h in 0..9 {
                                let (n, p) = chain(&[&jset[..], &[h]].concat(), v);
                                e[256 * h + 16 * r + n][d] += t * p;
                            }
                            for u in 0..16 {
                                let (w, p) = chain(&jset, u);
                                if u == v || w == v {
                                    continue;
                                }
                                let mut s = t * p;
                                let mut l = [v, w, u];
                                for q in [0, 1, 0] {
                                    if l[q] > l[q + 1] {
                                        l.swap(q, q + 1);
                                        s = -s;
                                    }
                                }
                                for m in 0..2 {
                                    y[((l[0] * 16 + l[1]) * 16 + l[2]) * 16 + r][m] +=
                                        s * [[4, 0, 3], [0, 10, 3]][m][d];
                                }
                            }
                        }
                    }
                }
                for h in 0..9 {
                    for r in 0..16 {
                        let (n, t) = chain(&[h, i, j, k], r);
                        for z in 0..16 {
                            let row = e[256 * h + 16 * r + z];
                            let exp = if [i, j, k].contains(&h) {
                                [-15, -6, 20]
                            } else {
                                [-15, -6, 20]
                            };
                            if i == 2 && r == 0 && z == n {
                                println!("h {h} {row:?} sign {t}");
                            }
                            if [i, j, k].contains(&h) {
                                assert_eq!(row, exp.map(|x| if z == n { x * t } else { 0 }));
                            } else if z != n {
                                assert_eq!(row, [0; 3])
                            }
                        }
                    }
                }
                let mut q = [0i64; 3];
                for [a, b] in y {
                    q[0] += a * a;
                    q[1] += a * b;
                    q[2] += b * b
                }
                assert!(q[0] * q[2] > q[1] * q[1]);
                if i == 2 {
                    println!("Gram {q:?}");
                }
                all += 1;
            }
        }
    }
    println!("all {all} external triples detected; 2 independent primitive paths");
}
