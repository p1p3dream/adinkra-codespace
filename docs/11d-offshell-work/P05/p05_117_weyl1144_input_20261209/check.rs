#![allow(dead_code)]
mod model {
    include!("../p05_117_spinor1408_input_20261209/check.rs");
    type R = BTreeMap<[usize; 4], i32>;
    type K2 = BTreeMap<[usize; 2], i32>;
    type L = Vec<(usize, i32)>;
    fn comb<K: Ord + Copy>(a: &mut BTreeMap<K, i32>, b: &BTreeMap<K, i32>, s: i32) {
        for (&k, &v) in b {
            add(a, k, v * s);
        }
    }
    fn scale2<K: Ord + Copy>(x: &BTreeMap<K, i32>, c: i32) -> BTreeMap<K, i32> {
        let mut r = BTreeMap::new();
        comb(&mut r, x, c);
        r
    }
    fn pair2(a: &L, b: &L) -> K2 {
        let mut o = K2::new();
        for &(i, c) in a {
            for &(j, d) in b {
                add(&mut o, [i, j], c * d);
                add(&mut o, [j, i], -c * d);
            }
        }
        o
    }
    fn sq(a: &K2, b: &K2) -> R {
        let mut o = R::new();
        for (&[i, j], &c) in a {
            for (&[k, l], &d) in b {
                add(&mut o, [i, j, k, l], c * d);
            }
        }
        o
    }
    fn kul(a: &K2, b: &K2) -> R {
        let mut o = R::new();
        for (&[i, k], &c) in a {
            for (&[j, l], &d) in b {
                add(&mut o, [i, j, k, l], c * d);
                add(&mut o, [j, i, l, k], c * d);
                add(&mut o, [i, j, l, k], -c * d);
                add(&mut o, [j, i, k, l], -c * d);
            }
        }
        o
    }
    fn trace(t: &R) -> K2 {
        let mut z = K2::new();
        for (&[a, b, c, d], &q) in t {
            add(&mut z, [b, d], q * g(a, c));
        }
        z
    }
    fn dd(t: &R, v: &L, transverse: bool) -> K2 {
        let mut z = K2::new();
        for (&[a, b, c, d], &q) in t {
            if transverse && (!E.contains(&b) || !E.contains(&d)) {
                continue;
            }
            for &(i, f) in v {
                for &(j, h) in v {
                    add(&mut z, [b, d], q * g(i, a) * g(j, c) * f * h);
                }
            }
        }
        z
    }
    fn contract_legs(t: &R, v: &L, leg: usize) -> BTreeMap<[usize; 3], i32> {
        let mut z = BTreeMap::new();
        for (&k, &q) in t {
            let r: Vec<_> = k
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != leg)
                .map(|(_, x)| *x)
                .collect();
            for &(i, c) in v {
                add(&mut z, [r[0], r[1], r[2]], q * c * g(i, k[leg]));
            }
        }
        z
    }
    fn curv(t: &R) {
        let val = |x| t.get(&x).copied().unwrap_or(0);
        for (&[a, b, c, d], &q) in t {
            assert_eq!(val([b, a, c, d]), -q);
            assert_eq!(val([a, b, d, c]), -q);
            assert_eq!(val([c, d, a, b]), q);
        }
        let mut bi = R::new();
        for (&[a, b, c, d], &q) in t {
            add(&mut bi, [a, b, c, d], q);
            add(&mut bi, [a, c, d, b], q);
            add(&mut bi, [a, d, b, c], q);
        }
        assert!(bi.is_empty());
    }
    fn act_r(a: usize, b: usize, x: &R) -> R {
        let mut z = R::new();
        for (&key, &v) in x {
            for i in 0..4 {
                for (j, d) in rot(a, b, key[i]) {
                    let mut k = key;
                    k[i] = j;
                    add(&mut z, k, v * d);
                }
            }
        }
        z
    }
    fn act_screen(a: usize, b: usize, x: &K2) -> K2 {
        let mut z = K2::new();
        for (&[i, j], &v) in x {
            for (q, d) in rot(a, b, i) {
                if E.contains(&q) {
                    add(&mut z, [q, j], d * v);
                }
            }
            for (q, d) in rot(a, b, j) {
                if E.contains(&q) {
                    add(&mut z, [i, q], d * v);
                }
            }
        }
        z
    }
    fn weyl(l: &[i128], btype: bool) -> i128 {
        let n = l.len();
        let r: Vec<i128> = (0..n)
            .map(|i| 2 * (n - i - 1) as i128 + i128::from(btype))
            .collect();
        let (mut a, mut b) = (1, 1);
        for i in 0..n {
            if btype {
                a *= l[i] + r[i];
                b *= r[i];
            }
            for j in i + 1..n {
                a *= (l[i] + r[i]).pow(2) - (l[j] + r[j]).pow(2);
                b *= r[i] * r[i] - r[j] * r[j];
            }
        }
        assert_eq!(a % b, 0);
        a / b
    }
    pub fn go() {
        let raw = fs::read(std::env::args().nth(1).unwrap()).unwrap();
        assert_eq!(&raw[..8], b"SQPGATE1");
        let gtab: [M; 11] = std::array::from_fn(|a| {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let p = 72 + 2 * (a * 1024 + j * 32 + i);
                    i32::from(i16::from_le_bytes([raw[p], raw[p + 1]]))
                        * if (1..=5).contains(&a) { 2 } else { 1 }
                })
            })
        });
        for a in 0..11 {
            for b in 0..11 {
                let u = prod(&gtab[a], &gtab[b]);
                let v = prod(&gtab[b], &gtab[a]);
                for i in 0..32 {
                    for j in 0..32 {
                        assert_eq!(u[i][j] + v[i][j], 2 * g(a, b) * i32::from(i == j));
                    }
                }
            }
        }
        let k = vec![(1, 1)];
        let ell = vec![(6, 1)];
        let x = vec![(2, 1)];
        let p = vec![(1, 1), (6, -2)];
        let n = vec![(1, 1), (6, 2)];
        let inner = |a: &L, b: &L| {
            a.iter()
                .flat_map(|&(i, c)| b.iter().map(move |&(j, d)| c * d * g(i, j)))
                .sum::<i32>()
        };
        assert_eq!(
            (
                inner(&p, &p),
                inner(&n, &n),
                inner(&p, &n),
                inner(&x, &x),
                inner(&k, &ell)
            ),
            (-4, 4, 0, 0, 1)
        );
        let mut f = vec![vec![(0, 2)]];
        for j in 2..=5 {
            f.push(vec![(j, 1), (D[j], 2)]);
            f.push(vec![(j, 1), (D[j], -2)]);
        }
        f.push(n.iter().map(|&(i, c)| (i, 2 * c)).collect());
        for a in 0..10 {
            for b in 0..10 {
                assert_eq!(
                    inner(&f[a], &f[b]),
                    if a == b {
                        4 * [1, 1, -1, 1, -1, 1, -1, 1, -1, 4][a]
                    } else {
                        0
                    }
                );
            }
        }
        let l = pair2(&ell, &x);
        let nn = pair2(&n, &x);
        let pp = pair2(&p, &x);
        let refp = sq(&l, &l);
        let ev = K2::from([([2, 2], 1)]);
        assert_eq!(dd(&refp, &k, true), ev);
        let mut wg4 = K2::new();
        for &a in &E {
            add(&mut wg4, [a, D[a]], 4);
        }
        for &(a, f) in &n {
            for &(b, g) in &n {
                add(&mut wg4, [a, b], f * g);
            }
        }
        let kk4 = kul(&wg4, &ev);
        // Exact 128 times each branch.
        let mut c770 = scale2(&sq(&nn, &nn), 8);
        comb(&mut c770, &kk4, -1);
        let mut c320 = scale2(&sq(&nn, &pp), -8);
        comb(&mut c320, &sq(&pp, &nn), -8);
        let mut c54 = scale2(&sq(&pp, &pp), 8);
        comb(&mut c54, &kk4, 1);
        let mut reconstruction = c770.clone();
        comb(&mut reconstruction, &c320, 1);
        comb(&mut reconstruction, &c54, 1);
        assert_eq!(reconstruction, scale2(&refp, 128));
        for z in [&refp, &c770, &c320, &c54] {
            assert!(!z.is_empty());
            curv(z);
            assert!(trace(z).is_empty());
        }
        for leg in 0..4 {
            assert!(contract_legs(&c770, &p, leg).is_empty());
        }
        assert!(dd(&c320, &p, false).is_empty());
        assert_eq!(dd(&c54, &p, false), K2::from([([2, 2], 128)]));
        for (a, b) in [(2, 8), (3, 9), (4, 10), (5, 0)] {
            for z in [&refp, &c770, &c320, &c54] {
                assert!(act_r(a, b, z).is_empty());
            }
        }
        let full = sq(&pair2(&k, &x), &pair2(&k, &x));
        for (a, b) in [(1, 7), (2, 8), (3, 9), (4, 10), (5, 0)] {
            assert!(act_r(a, b, &full).is_empty());
        }
        for a in 1..=5 {
            assert_eq!(
                act_r(D[a], a, &full),
                scale2(&full, if a <= 2 { 2 } else { 0 })
            );
        }
        assert_eq!(act_r(6, 1, &refp), scale2(&refp, -2));
        assert_eq!(weyl(&[4, 4, 0, 0, 0], true), 1144);
        assert_eq!(weyl(&[4, 4, 0, 0, 0], false), 770);
        assert_eq!(weyl(&[4, 2, 0, 0, 0], false), 320);
        assert_eq!(weyl(&[4, 0, 0, 0, 0], false), 54);
        assert_eq!(weyl(&[4, 0, 0, 0], true), 44);
        let mut nc = 0;
        for a in 0..11 {
            for b in a + 1..11 {
                if !(E.contains(&a) && E.contains(&b)
                    || a == 1 && E.contains(&b)
                    || b == 1 && E.contains(&a))
                {
                    continue;
                }
                for i in 0..11 {
                    for j in i + 1..11 {
                        for l in 0..11 {
                            for m in l + 1..11 {
                                let u = sq(
                                    &pair2(&vec![(i, 1)], &vec![(j, 1)]),
                                    &pair2(&vec![(l, 1)], &vec![(m, 1)]),
                                );
                                assert_eq!(
                                    dd(&act_r(a, b, &u), &k, true),
                                    act_screen(a, b, &dd(&u, &k, true))
                                );
                                nc += 1;
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(nc, 45 * 55 * 55);
        println!("PASS CAR 121 matrices; marked transverse signed metric; detector equivariance {nc} ambient columns; unit dd(v*,k)=(2,2):1");
        println!("PASS signed Weyl, Bianchi, traces, boost and highest roots, branch reconstruction; dimensions 1144 = 770 + 320 + 54, null quotient 44");
        for (name, z) in [("770", c770), ("320", c320), ("54", c54)] {
            // Canonical bivector-pair entries, retaining pair transpose by symmetry.
            println!(
                "{name} /128 {:?}",
                z.iter()
                    .filter(|(&[a, b, c, d], _)| a < b && c < d)
                    .collect::<Vec<_>>()
            );
        }
    }
}
fn main() {
    model::go();
}
