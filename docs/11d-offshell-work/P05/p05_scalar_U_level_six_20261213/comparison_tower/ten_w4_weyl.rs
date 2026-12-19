mod audit {
    include!("ten_sparse.rs");
    fn dim(w: W) -> i64 {
        let mut d = 1i128;
        let mut b = if w[4] > 0 { 2i128 } else { 1 };
        for j in 1..5 {
            for i in 0..j {
                let h = |r: usize| 8 - 2 * r as i128;
                let t = |r: usize| h(r) + i128::from(w[r]);
                d *= h(i).pow(2) - h(j).pow(2);
                b *= t(i).pow(2) - t(j).pow(2);
            }
        }
        assert_eq!(b % d, 0);
        (b / d).try_into().unwrap()
    }
    type B = [i64; 4];
    type C = M<B, i64>;
    fn spin(j: usize) -> C {
        let mut z = M::new();
        for x in 0..65536u32 {
            if x.count_ones() as usize != j {
                continue;
            }
            let w = std::array::from_fn(|a| {
                (0..16)
                    .filter(|&i| (x >> i) & 1 != 0)
                    .map(|i| if (i >> a) & 1 != 0 { 1i64 } else { -1 })
                    .sum::<i64>()
            });
            *z.entry(w).or_default() += 1;
        }
        z
    }
    fn mul(x: &C, y: &C) -> C {
        let mut z = M::new();
        for (a, i) in x {
            for (b, k) in y {
                *z.entry(std::array::from_fn(|j| a[j] + b[j])).or_default() += i * k;
            }
        }
        z
    }
    fn add(a: &mut C, b: C, n: i64) {
        for (t, i) in b {
            *a.entry(t).or_default() += n * i;
        }
    }
    fn dom(x: &B) -> bool {
        x[3] >= 0 && x.windows(2).all(|p| p[0] >= p[1])
    }
    fn irreps(mut x: C) -> C {
        for a in 0..4 {
            for b in a..4 {
                for s in if a == b { vec![0] } else { vec![1, -1] } {
                    let it = x.clone();
                    for (mut w, v) in it {
                        w[a] -= 2;
                        w[b] -= 2 * s;
                        if w[..a].iter().all(|&k| k >= 0) {
                            *x.entry(w).or_default() -= v;
                        }
                    }
                    x.retain(|w, v| *v != 0 && w[..a].iter().all(|&t| t >= 0));
                }
            }
        }
        x.retain(|w, v| dom(w) && *v != 0);
        x
    }
    fn main0() {
        let a = data();
        let (s, b, c) = (spin(1), spin(2), spin(3));
        let mut req = irreps(mul(&b, &b));
        let mix = irreps(mul(&s, &c));
        let alt = irreps(spin(4));
        assert_eq!(alt.values().sum::<i64>(), 5);
        assert_eq!(alt.get(&[2, 2, 0, 0]), None);
        println!("middle {req:?} mixed {mix:?} pure {alt:?}");
        add(&mut req, mix, 2);
        *req.entry([4, 0, 0, 0]).or_default() += 2;
        for h in [15, 16] {
            let log = include_str!("ten_upperwall_scan.log")
                .lines()
                .find(|l| l.starts_with(&format!("{h} upper")))
                .unwrap();
            let ids = nums(log.rsplit('[').next().unwrap());
            let ids: Vec<usize> = ids.iter().map(|&i| i as usize).collect();
            let sum = |w: W| {
                a.rows
                    .get(&w)
                    .map(|r| ids.iter().map(|&i| r[i]).sum::<i64>())
                    .unwrap_or(0)
            };
            let mut full = C::new();
            let mut raw = C::new();
            for &w in a.rows.keys() {
                if sum(w) == 0 || w[0] < 12 {
                    continue;
                }
                let v: B = w[1..].try_into().unwrap();
                println!("{w:?} {}", sum(w));
                if w[0] == 12 {
                    raw.insert(v, sum(w));
                }
                if w[0] == 14 {
                    for i in 0..4 {
                        for d in [-2, 2] {
                            let mut u = v;
                            u[i] += d;
                            if dom(&u) {
                                *full.entry(u).or_default() += sum(w);
                            }
                        }
                    }
                    if v[3] > 0 {
                        *full.entry(v).or_default() += sum(w);
                    }
                }
            }
            if h == 16 {
                for w in [[4, 0, 0, 0], [0; 4]] {
                    *full.entry(w).or_default() += 1;
                }
            }
            add(&mut full, raw, 1);
            add(&mut full, req.clone(), -1);
            println!("h{h} gap {full:?}");
        }
    }
    pub fn run() {
        main0()
    }
}
fn main() {
    audit::run()
}
