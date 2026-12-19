#![allow(dead_code)]
mod frame {
    include!("../../../p05_117_spinor1408_input_20261209/check.rs");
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
        const P: i32 = 65537;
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
    include!("geometry_compile.inc");
    pub fn run() {
        let args: Vec<_> = std::env::args().collect();
        assert_eq!(args.len(), 4);
        let raw = fs::read(&args[1]).unwrap();
        assert_eq!(&raw[..8], b"SQPGATE1");
        let mut gs = [[[0; 32]; 32]; 11];
        for a in 0..11 {
            for i in 0..32 {
                for j in 0..32 {
                    let p = 72 + 2 * (1024 * a + j * 32 + i);
                    gs[a][i][j] = i32::from(i16::from_le_bytes([raw[p], raw[p + 1]]))
                        * if (1..=5).contains(&a) { 2 } else { 1 };
                }
            }
        }
        // Calibrated geometrical 560 vacuum anchor, not a 1408 source or test.
        let h = T::from([
            ((0, 2, 31), 2),
            ((1, 2, 15), 7),
            ((2, 3, 27), 2),
            ((2, 4, 29), -2),
            ((2, 5, 30), 2),
            ((2, 6, 15), -14),
        ]);
        let hi = gvec(&gs, &h, 1, 6, -2);
        let d = jn(&gs, 3, &h);
        let di = jn(&gs, 3, &hi);
        compile(&gs, &h, &hi, &d, &di, &args);
    }
}
fn main() {
    frame::run()
}
