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

        let mut need = C::new();
        for h in [0, 0, 2, 2, 4, 6] {
            for (w, n) in spin([h, 0, 0, 0]) {
                *need.entry(w).or_default() += n;
            }
        }
        assert_eq!(total(&need), 220 * 256);
        let mut base = C::new();
        for i in [163, 151, 153] {
            tail(a.keys[i], &mut base)
        }
        assert_eq!(total(&base), 486267);
        for (v, &n) in &base {
            if let Some(t) = need.get_mut(v) {
                *t -= n
            }
        }
        need.retain(|_, m| *m > 0);
        println!("restriction shortfall {:?} extra {}", need, total(&need));
        // All additional X packages come in tails from the Spin(10) inventory.
        let mut paid = 0;
        for parity in 0..2 {
            let mut cheap = 0;
            for (&w, &m) in &need {
                if w[0] % 2 != parity {
                    continue;
                }
                let mut l = vec![];
                for (i, &k) in a.keys.iter().enumerate() {
                    if k[0] % 2 != parity {
                        continue;
                    }
                    if (0..4).all(|j| w[j] <= k[j] && w[j] >= k[j + 1]) {
                        l.push((dimension(k), i, k))
                    }
                }
                l.sort();
                let price = l[0].0 * ((m + 1) / 2);
                cheap = cheap.max(price);
                println!("need {w:?} {m} cheapest {:?} price {price}", l[0])
            }
            println!("parity {parity} pays {cheap}");
            paid += cheap;
        }
        println!("total {}", 486267 + paid.max(total(&need)));
    }
}
fn main() {
    check::run()
}
