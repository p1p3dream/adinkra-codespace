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
    for i in 0..9 {
        let mut y = vec![0i64; 65536];
        let mut miss = vec![0i64; 65536];
        let mut raised = vec![0i64; 9 * 256];
        let mut wrong = raised.clone();
        for j in 0..9 {
            if i == j {
                continue;
            }
            for k in 0..j {
                if i == k {
                    continue;
                }
                for l in 0..=k {
                    if i == l {
                        continue;
                    }
                    let mut a = vec![k, j];
                    if l != k {
                        a.push(l)
                    }
                    for r in 0..=1 {
                        if l != k && r == 0 {
                            continue;
                        }
                        let mut b = a.clone();
                        b.insert(0, i);
                        let mut a = a.clone();
                        if r == 0 {
                            std::mem::swap(&mut a, &mut b);
                        }
                        let coeff = if r == 0 {
                            1
                        } else if l == k {
                            3
                        } else {
                            -2
                        };
                        for x in 0..16 {
                            let (v, t) = chain(&b, x);
                            for h in 0..9 {
                                let (m, d) = g(h, v);
                                let (n, e) = chain(&a, m);
                                let idx = h * 256 + n * 16 + x;
                                raised[idx] += coeff * t * d * e;
                                wrong[idx] += coeff * t * d * e * if l == k { 1 } else { -1 };
                            }
                            for u in 0..16 {
                                let (w, e) = chain(&a, u);
                                if w == v || u == v {
                                    continue;
                                }
                                let mut slots = [w, u, v];
                                let mut t = t * e;
                                for k in [0, 1, 0] {
                                    if slots[k] > slots[k + 1] {
                                        slots.swap(k, k + 1);
                                        t = -t
                                    }
                                }
                                let idx = ((slots[0] * 16 + slots[1]) * 16 + slots[2]) * 16 + x;
                                y[idx] += coeff * t;
                                if r == 1 {
                                    miss[idx] += coeff * t;
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(raised.iter().all(|&x| x == 0));
        assert!(wrong.iter().any(|&x| x != 0));
        assert_ne!(miss, y);
        let n = y.iter().filter(|&&x| x != 0).count();
        let q = y.iter().map(|x| x * x).sum::<i64>();
        assert!(q > 0);
        println!(
            "axis {i} E=0 wedge nonzero {n} norm2 {q} wrong E entries {}",
            wrong.iter().filter(|&&x| x != 0).count()
        );
    }
}
