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

    type C = M<W, i64>;
    fn add(a: W, b: W) -> W {
        std::array::from_fn(|i| a[i] + b[i])
    }
    fn sub(a: W, b: W) -> W {
        std::array::from_fn(|i| a[i] - b[i])
    }
    fn wt(m: u32) -> W {
        std::array::from_fn(|i| if m >> i & 1 != 0 { 1 } else { -1 })
    }
    fn product(a: &C, b: &C) -> C {
        let mut c = C::new();
        for (&u, &i) in a {
            for (&v, &j) in b {
                *c.entry(add(u, v)).or_default() += i * j
            }
        }
        c
    }
    fn ext(a: &[W]) -> C {
        let mut x = C::from([([0; 5], 1)]);
        for &w in a {
            for (t, n) in x.clone() {
                *x.entry(add(t, w)).or_default() += n
            }
        }
        x
    }
    fn fold(mut a: C) -> C {
        let mut roots = vec![[2, -2, 0, 0, 0]];
        for i in 2..5 {
            for j in i + 1..5 {
                for v in [-2, 2] {
                    let mut w = [0; 5];
                    w[i] = 2;
                    w[j] = v;
                    roots.push(w)
                }
            }
        }
        for v in roots {
            for (w, n) in a.clone() {
                if n != 0 {
                    *a.entry(sub(w, v)).or_default() -= n
                }
            }
        }
        a.retain(|w, n| *n != 0 && w[0] >= w[1] && w[2] >= w[3] && w[3] >= w[4].abs());
        assert!(a.values().all(|&n| n > 0));
        a
    }
    fn run() {
        let a = data();
        let letters: Vec<_> = (0u32..32)
            .filter(|i| i % 4 == 1 || i % 4 == 2)
            .map(wt)
            .collect();
        let half: Vec<_> = (0u32..32)
            .filter(|i| (i % 4 == 1 || i % 4 == 2) && i.count_ones() % 2 == 1)
            .map(wt)
            .collect();
        let dual: Vec<_> = half.iter().map(|&w| sub([0; 5], w)).collect();
        let ext8 = ext(&half);
        let ext8d = ext(&dual);
        assert_eq!(product(&ext8, &ext8d), ext(&letters));
        let shift = [7, 7, 0, 0, 0];
        let s: Vec<_> = (0u32..8)
            .map(|x| add(shift, [0, 0, wt(x)[0], wt(x)[1], wt(x)[2]]))
            .collect();
        let z: C = s.iter().map(|&w| (w, 1)).collect();
        let mut b = C::new();
        for i in 0..8 {
            for j in i..8 {
                for l in j..8 {
                    let w = sub(sub(add(add(s[i], s[j]), s[l]), shift), shift);
                    *b.entry(w).or_default() += 1
                }
            }
        }
        for (&w, &n) in &z {
            *b.get_mut(&w).unwrap() -= n
        }
        let mut all = C::new();
        for (name, x, size) in [("Z", z, 8), ("B", b, 112)] {
            let xx = product(&x, &ext8d);
            assert_eq!(xx.values().sum::<i64>(), size * 256);
            let w = fold(xx);
            let mut d = 0;
            for (&k, &n) in &w {
                let mut h = k;
                h[4] = -h[4];
                assert_eq!(w[&h], n);
                if k[4] < 0 {
                    continue;
                }
                let i = a.keys.binary_search(&k).unwrap();
                *all.entry(k).or_default() += n;
                let cost = dimension(k) * n;
                d += cost;
                println!("{name} id {i} {k:?} x {n} costs {cost}")
            }
            println!("{name} face {} D >= {d}", size * 65536)
        }
        for (i, &k) in a.keys.iter().enumerate() {
            if k[0] + k[1] == 14 {
                assert_eq!(a.cap[i], all[&k])
            }
        }
        println!("all wall prices sum to inventory");
    }
    pub fn go() {
        run()
    }
}
fn main() {
    check::go()
}
