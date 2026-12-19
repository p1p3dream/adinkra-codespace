mod check {
    include!("ten_sparse.rs");
    type V = [i64; 4];
    type Ch = M<V, i64>;
    fn dim<const L: usize>(w: [i64; L]) -> i64 {
        let mut n = 1i128;
        let mut d = 1i128;
        for i in 0..L {
            let b = (2 * (L - i) - 1) as i128;
            let x = b + w[i] as i128;
            n *= x;
            d *= b;
            for j in 0..i {
                let a = (2 * (L - j) - 1) as i128;
                let y = a + w[j] as i128;
                n *= y * y - x * x;
                d *= a * a - b * b;
            }
        }
        assert_eq!(n % d, 0);
        (n / d).try_into().unwrap()
    }
    fn fold(w: V, ex: &Ch) -> Ch {
        let mut out = Ch::new();
        for (&t, &n) in ex {
            let mut y: V = std::array::from_fn(|i| w[i] + t[i] + 7 - 2 * i as i64);
            let mut u = n;
            for i in 0..4 {
                if y[i] < 0 {
                    y[i] *= -1;
                    u *= -1;
                }
                for j in 0..i {
                    if y[i] > y[j] {
                        y.swap(i, j);
                        u *= -1;
                    }
                }
            }
            if y[3] == 0 || y.windows(2).any(|z| z[0] == z[1]) {
                continue;
            }
            for i in 0..4 {
                y[i] -= 7 - 2 * i as i64;
            }
            *out.entry(y).or_default() += u;
        }
        out.retain(|_, n| *n != 0);
        assert!(out.values().all(|n| *n > 0));
        assert_eq!(
            dim(w) * ex.values().sum::<i64>(),
            out.iter().map(|(&v, &m)| dim(v) * m).sum::<i64>()
        );
        out
    }
    fn lweights() -> Ch {
        let mut v = vec![[0; 4]];
        for i in 0..4 {
            for x in [-2, 2] {
                let mut w = [0; 4];
                w[i] = x;
                v.push(w);
            }
        }
        let mut r = Ch::new();
        for i in 0..9 {
            for j in i..9 {
                *r.entry(std::array::from_fn(|k| v[i][k] + v[j][k]))
                    .or_default() += 1;
            }
            for j in i + 1..9 {
                for l in j + 1..9 {
                    *r.entry(std::array::from_fn(|k| v[i][k] + v[j][k] + v[l][k]))
                        .or_default() += 1;
                }
            }
        }
        *r.get_mut(&[0; 4]).unwrap() -= 1;
        assert_eq!(
            fold([0; 4], &r),
            Ch::from([([4, 0, 0, 0], 1), ([2, 2, 2, 0], 1)])
        );
        r
    }
    pub fn run() {
        let a = data();
        let mut alt = vec![Ch::new(); 17];
        alt[0].insert([0; 4], 1);
        for i in 0..16 {
            for k in (0..=i).rev() {
                for (t, n) in alt[k].clone() {
                    let w = std::array::from_fn(|j| t[j] + if i >> j & 1 == 0 { -1 } else { 1 });
                    *alt[k + 1].entry(w).or_default() += n;
                }
            }
        }
        let mut need = M::<W, i64>::new();
        for z in [[3, 1, 1, 1], [3, 3, 3, 3]] {
            let mut ts = M::<W, i64>::new();
            for (k, s) in alt.iter().enumerate() {
                for ([b, c, d, e], n) in fold(z, s) {
                    let w = [19 - k as i64, b, c, d, e];
                    assert!(w[0] >= b);
                    ts.insert(w, n);
                }
            }
            let t = dim([11, z[0], z[1], z[2], z[3]]);
            let amount = ts.iter().map(|(&w, &n)| dim(w) * n).sum::<i64>();
            assert_eq!(t * 65536, amount);
            let mut ids = vec![];
            for (i, &w) in a.keys.iter().enumerate() {
                if w[0] <= 11
                    && (0..4).all(|j| w[j] >= z[j] && z[j] >= w[j + 1] && (w[j] - z[j]) % 2 == 0)
                    && w[4] % 2 == 1
                {
                    ids.push(i);
                }
            }
            for (w, r) in &a.rows {
                assert_eq!(
                    ts.get(w).copied().unwrap_or(0),
                    ids.iter().map(|&i| r[i]).sum::<i64>()
                );
            }
            assert!(ts.keys().all(|w| a.rows.contains_key(w)));
            println!(
                "top {z:?}: {} rows {amount} components D {t} ids {ids:?}",
                ts.len()
            );
            if z[1] == 1 {
                need = ts;
            }
        }
        let l = lweights();
        let mut price = 457600 * 65536i64;
        for k in 0..=7 {
            let mut f = Ch::new();
            for (v, n) in fold([0; 4], &alt[k]) {
                if v[0] != k as i64 {
                    continue;
                }
                for (t, m) in fold(v, &l) {
                    *f.entry(t).or_default() += n * m;
                }
            }
            let mut add = 0;
            for (&[b, c, d, e], &n) in &f {
                let w = [18 - k as i64, b, c, d, e];
                assert!(w[0] >= b);
                assert!(a.rows.contains_key(&w));
                *need.entry(w).or_default() += n;
                add += n * dim(w);
            }
            price += add;
            println!(
                "k {k} types {} rank {add} cumulative {price} D >= {}",
                f.len(),
                (price + 65535) / 65536
            );
        }
        for (w, n) in &need {
            let r = a.rows[w];
            let actual = (0..N).map(|i| a.cap[i] * r[i]).sum::<i64>();
            assert!(actual >= *n, "{w:?} {n} actual {actual}");
            println!("need {w:?} {n} of {actual}");
        }
        println!(
            "profile 20 vertex lower {price} D >= {}",
            (price + 65535) / 65536
        );
    }
}
fn main() {
    check::run()
}
