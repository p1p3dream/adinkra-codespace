mod audit {
    #![allow(dead_code)]
    include!("../../../p05_117_spinor1408_input_20261209/check.rs");
    use serde_json::json;
    use sha2::{Digest, Sha256};
    const P: i64 = 65521;
    type A<K> = BTreeMap<K, i64>;
    type Geo = A<(usize, usize, usize)>;
    type Compact = A<usize>;
    type Pivot = BTreeMap<usize, (Compact, [Geo; 2])>;
    fn f(x: i64) -> i64 {
        x.rem_euclid(P)
    }
    fn inv(mut x: i64) -> i64 {
        let (mut n, mut z) = (P - 2, 1);
        while n > 0 {
            if n & 1 == 1 {
                z = z * x % P
            }
            x = x * x % P;
            n >>= 1;
        }
        z
    }
    fn accum<K: Copy + Ord>(z: &mut A<K>, k: K, x: i64) {
        let y = f(z.get(&k).copied().unwrap_or(0) + x);
        if y == 0 {
            z.remove(&k);
        } else {
            z.insert(k, y);
        }
    }
    fn add_scaled<K: Copy + Ord>(z: &mut A<K>, a: &A<K>, v: i64) {
        for (&k, &x) in a {
            accum(z, k, x * v);
        }
    }
    fn g8(i: usize, u: usize) -> Option<(usize, i64)> {
        let b = i.min(15 - i);
        let m = 1 << b;
        if (u & m != 0) != (i < 8) {
            return None;
        }
        let sg = |k: u32| if k % 2 == 0 { 1 } else { -1 };
        Some((
            u ^ m,
            sg((u & (m - 1)).count_ones())
                * if i < 8 {
                    2 * sg((b & 5).count_ones())
                } else {
                    1
                },
        ))
    }
    fn left_ops(gs: &[M; 11], a: usize, b: usize) -> Vec<Compact> {
        let sp = spin(gs, a, b);
        (0..256)
            .map(|w| {
                let mut q = Compact::new();
                for i in 0usize..16 {
                    for j in 0..16 {
                        let c = sp[i + 16][j + 16];
                        if c == 0 {
                            continue;
                        }
                        let h = if (i.min(15 - i) & 5).count_ones() % 2 == 0 {
                            1
                        } else {
                            -1
                        };
                        if let Some((u, x)) = g8(15 - i, w) {
                            if let Some((v, y)) = g8(j, u) {
                                accum(&mut q, v, i64::from(-c) * h * x * y * inv(8));
                            }
                        }
                    }
                }
                q
            })
            .collect()
    }
    fn geometry_op(gs: &[M; 11], a: usize, b: usize, z: &Geo) -> Geo {
        let (a, b, sign) = if a < b { (a, b, 1) } else { (b, a, -1) };
        // act_t is 4J in the archived transposed Clifford frame.
        let as_int: T = z.iter().map(|(&k, &x)| (k, x as i32)).collect();
        act_t(a, b, &spin(gs, a, b), &as_int)
            .into_iter()
            .filter_map(|(k, x)| {
                let y = f(i64::from(x) * sign * inv(2)); // return exactly 2J
                (y != 0).then_some((k, y))
            })
            .collect()
    }
    fn jn(gs: &[M; 11], x: usize, z: &Geo) -> Geo {
        let mut a = Geo::new();
        let mut q = vec![(1, 1), (6, 2)];
        // native compact vector in the normalized split frame.
        let v = match x {
            0 => vec![(0, 1)],
            1..=8 => {
                let t = (x - 1) / 2;
                vec![(t + 2, inv(2)), (t + 7, if x % 2 == 1 { 1 } else { -1 })]
            }
            _ => panic!(),
        };
        for (x, a0) in v {
            for &(y, c) in &q {
                add_scaled(&mut a, &geometry_op(gs, x, y, z), f(a0 * c * inv(2)));
            }
        }
        q.clear();
        a
    }
    fn matrix(gs: &[M; 11]) -> Pivot {
        let h = T::from([
            ((0, 2, 31), 2),
            ((1, 2, 15), 7),
            ((2, 3, 27), 2),
            ((2, 4, 29), -2),
            ((2, 5, 30), 2),
            ((2, 6, 15), -14),
        ]);
        let mut hi = T::new();
        for (&(a, b, s), &x) in &h {
            for (t, v) in col(&gs[1], s).chain(col(&gs[6], s).map(|(t, c)| (t, -2 * c))) {
                add(&mut hi, (a, b, t), x * v);
            }
        }
        let hs = [-1, 1].map(|eps| {
            let mut q = Geo::new();
            for (&k, &x) in &h {
                accum(&mut q, k, i64::from(x) * 2 * inv(256));
            }
            for (&k, &x) in &hi {
                accum(&mut q, k, i64::from(x) * (-eps) * 41224 * inv(256));
            }
            q
        });
        let mut gens = vec![];
        for (i, &a) in E.iter().enumerate() {
            for &b in &E[i + 1..] {
                gens.push((a, b, left_ops(gs, a, b)));
            }
        }
        let mut q = std::collections::VecDeque::from([(Compact::from([(128, 1)]), hs)]);
        let mut p: Pivot = Pivot::new();
        while let Some((mut w, mut g)) = q.pop_front() {
            while let Some((&j, &x)) = w.first_key_value() {
                if let Some((u, h)) = p.get(&j) {
                    add_scaled(&mut w, u, -x);
                    for i in 0..2 {
                        add_scaled(&mut g[i], &h[i], -x);
                    }
                } else {
                    let u = inv(x);
                    for t in w.values_mut() {
                        *t = f(*t * u);
                    }
                    for h in &mut g {
                        for t in h.values_mut() {
                            *t = f(*t * u);
                        }
                    }
                    for (a, b, ops) in &gens {
                        let mut z = Compact::new();
                        for (&j, &x) in &w {
                            add_scaled(&mut z, &ops[j], x);
                        }
                        q.push_back((z, g.each_ref().map(|y| geometry_op(gs, *a, *b, y))));
                    }
                    p.insert(j, (w.clone(), g.clone()));
                    w.clear();
                    g.iter_mut().for_each(|z| z.clear());
                }
            }
            assert!(
                g.iter().all(|z| z.is_empty()),
                "dependent compact spin relation failed modulo p"
            );
        }
        assert_eq!(p.len(), 128);
        p
    }
    fn lift(g: &Pivot, epsilon: i64, mut w: Compact) -> Geo {
        let mut z = Geo::new();
        while let Some((&k, &x)) = w.first_key_value() {
            let (v, y) = &g[&k];
            add_scaled(&mut w, v, -x);
            add_scaled(&mut z, &y[usize::from(epsilon > 0)], x);
        }
        z
    }
    fn hsh(a: &[u8]) -> String {
        format!("{:x}", Sha256::digest(a))
    }
    fn read(p: &str, h: &str) -> Vec<u8> {
        let b = fs::read(p).unwrap();
        assert_eq!(hsh(&b), h);
        b
    }
    pub fn check_all() {
        let a: Vec<_> = std::env::args().collect();
        assert_eq!(
            a.len(),
            8,
            "GAMMA CALIBRATION_LOG GEOMETRY_DIR TRANSPORT_DIR GRADE GEOMETRY_SHA TRANSPORT_SHA"
        );
        let raw = read(
            &a[1],
            "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
        );
        let _ = read(
            &a[2],
            "8f253145b21c2fd155970b400ecb4fc730ec295b391ea9a1cb23a320bf67bc67",
        );
        let gs: [M; 11] = std::array::from_fn(|a| {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let p = 72 + 2 * (a * 1024 + j * 32 + i);
                    i32::from(i16::from_le_bytes(raw[p..p + 2].try_into().unwrap()))
                        * if (1..=5).contains(&a) { 2 } else { 1 }
                })
            })
        });
        let p = matrix(&gs);
        let degree = a[5].parse::<u32>().unwrap();
        assert!([1,3,5,7].contains(&degree));
        let cases = [(degree, a[6].as_str(), a[7].as_str())];
        let mut results = vec![];
        for (j, gh, th) in cases {
            let b = read(&format!("{}/j{j}-native.tsv", a[3]), gh);
            let u = read(&format!("{}/j{j}/transport.tsv", a[4]), th);
            let mut geom = BTreeMap::<(&str, i64, u16), Geo>::new();
            for l in std::str::from_utf8(&b).unwrap().lines().skip(1) {
                let (id, s) = l.split_once('\t').unwrap();
                let [e, m, a, b, s, v]: [i64; 6] = s
                    .split('\t')
                    .map(|x| x.parse().unwrap())
                    .collect::<Vec<_>>()
                    .try_into()
                    .unwrap();
                assert!(
                    geom.entry((id, e, m as u16))
                        .or_default()
                        .insert((a as usize, b as usize, s as usize), v)
                        .is_none()
                );
            }
            let mut trans = BTreeMap::<(&str, i64, u16), BTreeMap<i64, Compact>>::new();
            for l in std::str::from_utf8(&u).unwrap().lines().skip(1) {
                let (id, s) = l.split_once('\t').unwrap();
                let [e, m, w, a, v]: [i64; 5] = s
                    .split('\t')
                    .map(|x| x.parse().unwrap())
                    .collect::<Vec<_>>()
                    .try_into()
                    .unwrap();
                assert!(
                    trans
                        .entry((id, e, m as u16))
                        .or_default()
                        .entry(a)
                        .or_default()
                        .insert(w as usize, v)
                        .is_none()
                );
            }
            assert!(geom.keys().eq(trans.keys()));
            let manifest=std::fs::read(format!("{}/j{j}-native.json",a[3])).unwrap();
            let side:serde_json::Value=serde_json::from_slice(&manifest).unwrap();
            assert_eq!(side["sha"],gh);
            let idlist=side["maps"].as_array().unwrap();
            let mut seen=std::collections::BTreeSet::new();
            let mut structural_zero_ids=vec![];
            for row in idlist {
                let id=row["map_id"].as_str().unwrap();
                assert!(seen.insert(id));
                let n=geom.iter().filter(|((v,_,_),_)|*v==id).map(|(_,g)|g.len()).sum::<usize>();
                assert_eq!(n,row["terms"].as_u64().unwrap() as usize);
                if n==0 {structural_zero_ids.push(id);}
            }
            assert!(geom.keys().all(|(id,_,_)|seen.contains(id)));
            let mut groups = 0;
            let mut total = 0;
            let mut compact_sectors = 0;
            let mut derivatives = 0;
            for (k, ls) in trans {
                let mut y = Geo::new();
                let mut der = Geo::new();
                for (a, w) in ls {
                    compact_sectors += 1;
                    let q = lift(&p, k.1, w);
                    if a < 0 {
                        add_scaled(&mut y, &q, 1);
                    } else {
                        add_scaled(&mut der, &jn(&gs, a as usize, &q), 1);
                        derivatives += 1;
                    }
                }
                // The derivative component is pure compact 432 by vanishing n-contraction.
                let mut nd = A::<(usize, usize)>::new();
                let dot = |i| match i {
                    1 => 2,
                    6 => 1,
                    _ => 0,
                };
                for (&(a, b, s), &v) in &der {
                    accum(&mut nd, (b, s), dot(a) * v);
                    accum(&mut nd, (a, s), -dot(b) * v);
                }
                assert!(
                    nd.is_empty(),
                    "nonzero compact-128 leakage in derivative rail {k:?}"
                );
                add_scaled(&mut y, &der, 1);
                assert_eq!(y, geom[&k], "{k:?}");
                groups += 1;
                total += y.len();
            }
            results.push(json!({"degree":j,"native_geometry_sha":gh,"production_transport_sha":th,"native_receipt_sha":hsh(&manifest),"all_ids":seen.len(),"structural_zero_ids":structural_zero_ids,"checked_geometry_entries":total,"checked_mask_rails":groups,"checked_compact_vectors":compact_sectors,"checked_noncompact_vectors":derivatives,"full_inverse_pass":true}));
            eprintln!("inverse grade {j}: {groups} complete mask/rails, {total} geometry entries");
        }
        println!(
            "{}",
            json!({"scope":"independent inverse source-only audit; geometry input and transport are residue data, not a proof of physical pole values","inherited":"degree-one 128 vacuum anchor and epsilon assignment, compact generator/creator frame and calibrated normalized highest H","fresh":"reverse each physical left mask packet on 128 by independent elimination, then apply literal adjoint J on recovered geometric packet, check no compact-128 leakage on the derivative part and all signed residue entries","results":results,"physical_reads":0})
        );
    }
}
fn main() {
    audit::check_all();
}
