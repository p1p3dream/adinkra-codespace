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

    type I = i128;
    pub fn run() {
        let a = data();
        let mut lower = M::new();
        for s in include_str!("ten_whole19.log")
            .lines()
            .filter(|s| s.starts_with("need "))
        {
            let v = nums(s);
            assert!(lower.insert(label(&v), v[5]).is_none());
        }
        let base = [148usize, 149, 150, 151, 153, 162, 163];
        let b = base.iter().map(|&i| dimension(a.keys[i])).sum::<i64>();
        assert_eq!(b, 486267);
        let rows: Vec<_> = a
            .rows
            .iter()
            .map(|(w, r)| {
                (
                    *w,
                    *r,
                    lower.get(w).copied().unwrap_or(0) - base.iter().map(|&i| r[i]).sum::<i64>(),
                )
            })
            .collect();
        assert!(lower.keys().all(|w| a.rows.contains_key(w)));
        let m = rows.len();
        let mut d: Vec<Vec<I>> = (0..N)
            .map(|i| {
                (0..=m)
                    .map(|j| {
                        if j == m {
                            dimension(a.keys[i]) as I
                        } else {
                            rows[j].1[i] as I
                        }
                    })
                    .collect()
            })
            .collect();
        d.push(
            (0..=m)
                .map(|j| if j == m { 0 } else { -(rows[j].2 as I) })
                .collect(),
        );
        let mut den = 1;
        let mut cols: Vec<_> = (0..m).collect();
        let mut basis: Vec<_> = (m..m + N).collect();
        let mut seen = Set::new();
        for step in 0..2000 {
            let Some(l) = (0..m)
                .filter(|&l| d[N][l] < 0)
                .min_by_key(|&l| (d[N][l], cols[l]))
            else {
                break;
            };
            let h = (0..N)
                .filter(|&h| d[h][l] > 0)
                .min_by(|&i, &j| (d[i][m] * d[j][l], basis[i]).cmp(&(d[j][m] * d[i][l], basis[j])))
                .unwrap();
            let z = d[h][l];
            for i in 0..=N {
                if i == h {
                    continue;
                }
                let p = d[i][l];
                for j in 0..=m {
                    if j == l {
                        continue;
                    }
                    let a = d[i][j] * z - p * d[h][j];
                    assert_eq!(a % den, 0);
                    d[i][j] = a / den;
                }
                d[i][l] = -p;
                assert!(d[i][m] >= 0)
            }
            d[h][l] = den;
            den = z;
            std::mem::swap(&mut basis[h], &mut cols[l]);
            let mut key = basis.clone();
            key.sort();
            assert!(seen.insert(key), "cycle {step}");
        }
        assert!(d[N].iter().all(|&x| x >= 0));
        let mut y = vec![0; m];
        for (i, &j) in basis.iter().enumerate() {
            if j < m {
                y[j] = d[i][m]
            }
        }
        let mut residual: Vec<_> = a.keys.iter().map(|&w| dimension(w) as I * den).collect();
        let mut price = 0;
        for (j, &v) in y.iter().enumerate() {
            assert!(v >= 0);
            if v == 0 {
                continue;
            }
            let (w, r, t) = rows[j];
            println!("dual {w:?} {v} adjusted {t}");
            for i in 0..N {
                residual[i] -= v * (r[i] as I);
            }
            price += v * (t as I);
        }
        assert_eq!(price, d[N][m]);
        assert!(residual.iter().all(|&v| v >= 0));
        println!(
            "pivots {} scale {den} objective {price} base {b} D >= {}",
            seen.len(),
            (price + den - 1) / den + b as I
        );
    }
}
fn main() {
    check::run()
}
