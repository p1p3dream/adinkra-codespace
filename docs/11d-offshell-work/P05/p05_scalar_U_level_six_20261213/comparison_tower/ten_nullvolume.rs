mod check {
    include!("ten_sparse.rs");
    fn dimension(w: W) -> i64 {
        let mut n = 1i128;
        let mut d = 1i128;
        for i in 0..5 {
            for j in i + 1..5 {
                for b in [1, -1] {
                    let r = (8 - 2 * i as i64) + b * (8 - 2 * j as i64);
                    n *= (w[i] + b * w[j] + r) as i128;
                    d *= r as i128;
                }
            }
        }
        assert_eq!(n % d, 0);
        (n / d) as i64 * if w[4] > 0 { 2 } else { 1 }
    }
    type V = [i64; 4];
    fn branches(t: V) -> Vec<V> {
        let mut b = vec![];
        for a in (t[1]..=t[0]).step_by(2) {
            for c in (t[2]..=t[1]).step_by(2) {
                for d in (t[3]..=t[2]).step_by(2) {
                    for e in (t[3] % 2..=t[3]).step_by(2) {
                        b.push([a, c, d, e]);
                    }
                }
            }
        }
        b
    }

    type C = M<V, i64>;
    fn dim(a: V) -> i64 {
        let mut x = 1i128;
        let mut y = 1i128;
        for i in 0..4 {
            let u = (7 - 2 * i) as i128;
            let p = a[i] as i128 + u;
            x *= p;
            y *= u;
            for j in 0..i {
                let v = (7 - 2 * j) as i128;
                let q = a[j] as i128 + v;
                x *= q * q - p * p;
                y *= v * v - u * u
            }
        }
        assert_eq!(x % y, 0);
        (x / y) as i64
    }
    fn total(x: &C) -> i64 {
        x.iter().map(|(&k, &n)| dim(k) * n).sum()
    }
    fn spin(w: V) -> C {
        let mut r = C::new();
        // F is the sum of its eight exterior modes, starting at the vacuum.
        for m in 0..256 {
            let mut x = [0, 0, 0, 4];
            for j in 0..8 {
                if m >> j & 1 == 1 {
                    for i in 0..4 {
                        x[i] += if j >> i & 1 == 1 { 1 } else { -1 }
                    }
                }
            }
            let mut s = 1;
            for i in 0..4 {
                x[i] += w[i] + 7 - 2 * i as i64;
                if x[i] < 0 {
                    x[i] = -x[i];
                    s = -s
                }
            }
            for i in 0..4 {
                for j in i + 1..4 {
                    if x[i] < x[j] {
                        x.swap(i, j);
                        s = -s
                    }
                }
            }
            if x[3] == 0 || x.windows(2).any(|p| p[0] == p[1]) {
                continue;
            }
            for i in 0..4 {
                x[i] -= 7 - 2 * i as i64;
            }
            *r.entry(x).or_default() += s;
        }
        r.retain(|_, m| *m != 0);
        assert!(r.values().all(|&n| n > 0));
        assert_eq!(total(&r), dim(w) * 256);
        r
    }
    fn tail(w: W, x: &mut C) {
        let [n, u, v, g, d] = w;
        for [a, b, c, z] in branches([u, v, g, d]) {
            let size = dimension([n, a, b, c, z]);
            let start = total(x);
            for i in (a..=n).step_by(2) {
                for j in (b..=a).step_by(2) {
                    for k in (c..=b).step_by(2) {
                        for t in (z..=c).step_by(2) {
                            *x.entry([i, j, k, t]).or_default() += if z == 0 { 1 } else { 2 };
                        }
                    }
                }
            }
            assert_eq!(total(x) - start, size);
        }
    }
    pub fn run() {
        let a = data();
        assert_eq!(
            spin([0; 4]),
            C::from([([2, 2, 2, 0], 1), ([4, 0, 0, 0], 1), ([3, 1, 1, 1], 1)])
        );
        for line in include_str!("ten_v19highest.log")
            .lines()
            .filter(|l| l.starts_with("pure "))
        {
            let s = nums(line);
            let (k, m) = (s[0], s[1]);
            if !((k == 1 && [20, 182, 240, 242, 244, 246].contains(&m))
                || (k == 4 && [22, 28, 30].contains(&m)))
            {
                continue;
            }
            let mut base = C::new();
            tail(a.keys[if k == 1 { 163 } else { 165 }], &mut base);
            let labs = if k == 1 {
                vec![149, 150, 151, 152, 153, 154, 155, 156]
            } else {
                vec![152, 156, 158, 160, 161]
            };
            for (j, &l) in labs.iter().enumerate() {
                if m >> j & 1 != 0 {
                    tail(a.keys[l], &mut base)
                }
            }
            let mut candidates = 0;
            let mut min = i64::MAX;
            for y in s[3..].chunks(5) {
                let w: V = y[0..4].try_into().unwrap();
                if w == [0; 4] && m != 20 {
                    continue;
                }
                if k == 1 && m != 240 && w == [7, 1, 1, 1] && m != 244 && m != 246 {
                    continue;
                }
                let mut diff = spin(w);
                for (v, &n) in &base {
                    if let Some(t) = diff.get_mut(v) {
                        *t -= n
                    }
                }
                diff.retain(|_, n| *n > 0);
                let price = total(&diff);
                println!("type {k} mask {m} spectator {w:?} extra {price} {:?}", diff);
                min = min.min(price);
                candidates += 1;
            }
            assert!(candidates > 0);
            println!(
                "case {k} {m} base {} plus {min} total {}",
                total(&base),
                total(&base) + min
            );
        }
    }
}
fn main() {
    check::run()
}
