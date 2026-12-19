#![allow(dead_code)]
mod frame {
    include!("../p05_117_spinor1408_input_20261209/check.rs");
    fn plus(a: &T, b: &T, c: i32) -> T {
        let mut o = a.clone();
        for (&k, &v) in b {
            add(&mut o, k, c * v);
        }
        o
    }
    fn scale(a: &T, s: i32) -> T {
        a.iter()
            .filter_map(|(&k, &v)| (s * v != 0).then_some((k, s * v)))
            .collect()
    }
    fn ip(t: &T, dot: fn(usize) -> i32) -> V {
        let mut z = V::new();
        for (&(a, b, j), &x) in t {
            add(&mut z, (b, j), dot(a) * x);
            add(&mut z, (a, j), -dot(b) * x);
        }
        z
    }
    fn gvec(gs: &[M; 11], t: &T, a: usize, b: usize, cb: i32) -> T {
        let mut z = T::new();
        for (&(i, j, s), &x) in t {
            for (m, c) in col(&gs[a], s).chain(col(&gs[b], s).map(|(m, c)| (m, c * cb))) {
                add(&mut z, (i, j, m), x * c);
            }
        }
        z
    }
    fn op(gs: &[M; 11], a: usize, b: usize, t: &T) -> T {
        assert!(a < b);
        let z = act_t(a, b, &spin(gs, a, b), t);
        z.into_iter()
            .map(|(k, c)| {
                assert_eq!(c % 2, 0);
                (k, c / 2)
            })
            .collect()
    }
    fn jn(gs: &[M; 11], a: usize, t: &T) -> T {
        let la = if a < 1 {
            op(gs, a, 1, t)
        } else {
            scale(&op(gs, 1, a, t), -1)
        };
        let lb = if a < 6 {
            op(gs, a, 6, t)
        } else {
            scale(&op(gs, 6, a, t), -1)
        };
        plus(&la, &lb, 2)
    }
    fn lift_n28(gs: &[M; 11], u: &V) -> T {
        let mut z = T::new();
        for (&(a, s), &x) in u {
            wedge(&mut z, 1, a, s, 7 * x);
            wedge(&mut z, 6, a, s, 14 * x);
            for b in E {
                for (r, c) in col(&gs[1], s).chain(col(&gs[6], s).map(|(j, c)| (j, 2 * c))) {
                    for (j, d) in col(&gs[D[b]], r) {
                        wedge(&mut z, b, a, j, -x * c * d);
                    }
                }
            }
        }
        z
    }
    fn compact_rank(gs: &[M; 11], root: T) -> usize {
        const P: i32 = 65521;
        fn rem(x: i64) -> i32 {
            x.rem_euclid(i64::from(P)) as i32
        }
        fn inv(x: i32) -> i32 {
            let (mut n, mut z, mut x) = (P - 2, 1, x);
            while n > 0 {
                if n % 2 == 1 {
                    z = rem(i64::from(z) * i64::from(x));
                }
                x = rem(i64::from(x) * i64::from(x));
                n /= 2;
            }
            z
        }
        let mut q = std::collections::VecDeque::from([root]);
        let mut piv = BTreeMap::<(usize, usize, usize), T>::new();
        while let Some(mut x) = q.pop_front() {
            x.retain(|_, c| {
                *c = rem(i64::from(*c));
                *c != 0
            });
            while let Some((&l, &y)) = x.first_key_value() {
                if let Some(v) = piv.get(&l) {
                    for (&i, &c) in v {
                        let v = rem(i64::from(x.get(&i).copied().unwrap_or(0))
                            - i64::from(c) * i64::from(y));
                        if v != 0 {
                            x.insert(i, v);
                        } else {
                            x.remove(&i);
                        }
                    }
                } else {
                    let s = inv(y);
                    for v in x.values_mut() {
                        *v = rem(i64::from(*v) * i64::from(s));
                    }
                    for (j, &a) in E.iter().enumerate() {
                        for &b in &E[j + 1..] {
                            q.push_back(op(gs, a, b, &x));
                        }
                    }
                    piv.insert(l, x);
                    break;
                }
            }
        }
        piv.len()
    }
    include!("compile.inc.rs");
    pub fn run() {
        let raw = fs::read(std::env::args().nth(1).unwrap()).unwrap();
        assert_eq!(&raw[..8], b"SQPGATE1");
        let mut gs = [[[0; 32]; 32]; 11];
        for a in 0..11 {
            for i in 0..32 {
                for j in 0..32 {
                    let p = 72 + 2 * (a * 1024 + j * 32 + i);
                    gs[a][i][j] = i32::from(i16::from_le_bytes([raw[p], raw[p + 1]]))
                        * if (1..=5).contains(&a) { 2 } else { 1 };
                }
            }
        }
        // R=2v* and H=32 P560 R from the explicit signed 144 section.
        let r = T::from([((2, 6, 15), -1)]);
        let pdot = |a| match a {
            1 => -2,
            6 => 1,
            _ => 0,
        };
        let ndot = |a| match a {
            1 => 2,
            6 => 1,
            _ => 0,
        };
        let y = ip(&r, pdot);
        let mut sy = V::new();
        for (&(a, j), &x) in &y {
            for (s, c) in col(&gs[1], j).chain(col(&gs[6], j).map(|(m, c)| (m, -2 * c))) {
                add(&mut sy, (a, s), x * c);
            }
        }
        let mut h = scale(&r, 32);
        for (&(a, j), &x) in &y {
            wedge(&mut h, 1, a, j, 9 * x);
            wedge(&mut h, 6, a, j, -18 * x);
        }
        for (&(a, j), &x) in &sy {
            for b in 0..11 {
                for (s, c) in col(&gs[D[b]], j) {
                    wedge(&mut h, b, a, s, -x * c);
                }
            }
        }
        assert_eq!(
            h,
            T::from([
                ((0, 2, 31), 2),
                ((1, 2, 15), 7),
                ((2, 3, 27), 2),
                ((2, 4, 29), -2),
                ((2, 5, 30), 2),
                ((2, 6, 15), -14)
            ])
        );
        let hi = gvec(&gs, &h, 1, 6, -2);
        let top = |t: &T, ht: [i32; 4]| {
            assert!(tau(&gs, t).is_empty());
            assert!(ip(t, pdot).is_empty());
            for (a, b) in [(2, 8), (3, 9), (4, 10)] {
                assert!(op(&gs, a, b, t).is_empty());
            }
            assert!(scale(&op(&gs, 0, 5, t), -1).is_empty());
            for (a, m) in (2..6).zip(ht) {
                assert_eq!(op(&gs, a, a + 5, t), scale(t, -m));
            }
        };
        top(&h, [3, 1, 1, 1]);
        top(&hi, [3, 1, 1, 1]);
        let d = jn(&gs, 3, &h);
        let di = jn(&gs, 3, &hi);
        assert!(!d.is_empty());
        assert!(!di.is_empty());
        assert!(jn(&gs, 2, &h).is_empty() && jn(&gs, 2, &hi).is_empty());
        top(&d, [3, 3, 1, 1]);
        top(&di, [3, 3, 1, 1]);
        assert!(ip(&d, ndot).is_empty() && ip(&di, ndot).is_empty());
        assert_eq!(
            d,
            gvec(&gs, &di, 1, 6, -2)
                .into_iter()
                .map(|(k, c)| (k, c / -4))
                .collect()
        );
        assert_eq!(gvec(&gs, &d, 1, 6, -2), di);
        assert_eq!(gvec(&gs, &hi, 1, 6, -2), scale(&h, -4));
        println!("128 top (2H -/+ iHi)/256 H={h:?} Hi={hi:?}");
        println!("432 top (2D -/+ iDi)/256, derivative J_(a3,n): D={d:?} Di={di:?}");
        println!(
            "n-contractions of 128: {:?} {:?}",
            ip(&h, ndot),
            ip(&hi, ndot)
        );
        // Reverse highest-weight projection: i_n J_(a8,n) on the pure 432.
        // Since a8 has weight -e2, this is the highest 128 row after i_n.
        println!(
            "n-contraction of reverse derivative {:?} {:?}",
            ip(&jn(&gs, 8, &d), ndot),
            ip(&jn(&gs, 8, &di), ndot)
        );
        // Contract and reconstruct the pure 128 part of all nine derivatives on both signed halves.
        // lift_n28 is 28 times the unique screen gamma-traceless section for i_n.
        for t in [&h, &hi] {
            assert_eq!(lift_n28(&gs, &ip(t, ndot)), scale(t, 28));
            for a in E {
                let z = jn(&gs, a, t);
                assert!(tau(&gs, &z).is_empty() && ip(&z, pdot).is_empty());
                let u = ip(&z, ndot);
                let j = lift_n28(&gs, &u);
                assert_eq!(
                    ip(&j, ndot),
                    u.into_iter().map(|(k, c)| (k, 28 * c)).collect()
                );
                assert!(tau(&gs, &j).is_empty());
                assert!(ip(&plus(&scale(&z, 28), &j, -1), ndot).is_empty());
            }
        }
        // Independent finite-field floor on compact orbit dimensions. Exact B4 highest
        // weights and Weyl dimensions supply matching characteristic-zero upper bounds.
        for s in [-24297, 24297] {
            assert_eq!(compact_rank(&gs, plus(&scale(&h, 2), &hi, s)), 128);
            assert_eq!(compact_rank(&gs, plus(&scale(&d, 2), &di, s)), 432);
        }
        println!(
            "PASS exact nine-direction split on both signed halves; per-chirality compact orbit ranks 128 and 432 modulo 65521"
        );
        let args: Vec<_> = std::env::args().collect();
        if args.len() == 4 {
            compile(&gs, &h, &hi, &d, &di, &args);
        }
    }
}
fn main() {
    frame::run()
}
