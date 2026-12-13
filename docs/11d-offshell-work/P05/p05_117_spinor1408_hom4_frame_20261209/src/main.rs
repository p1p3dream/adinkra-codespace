mod frame {
    #![allow(dead_code)]
    include!("../../p05_117_spinor1408_hom_frame_20261209/src/main.rs");
    type K = [usize; 7];
    type M = Map<usize, i128>;
    fn mput(a: &mut M, k: usize, x: i128, p: i128) {
        let w = (a.get(&k).copied().unwrap_or(0) + x).rem_euclid(p);
        if w == 0 {
            a.remove(&k);
        } else {
            a.insert(k, w);
        }
    }
    fn pow(mut x: i128, mut n: i128, p: i128) -> i128 {
        let mut z = 1;
        while n > 0 {
            if n & 1 == 1 {
                z = z * x % p;
            }
            x = x * x % p;
            n >>= 1;
        }
        z
    }
    fn action(k: K, i: usize, up: bool) -> Map<K, Q> {
        let (e, f) = root(i, up);
        let mut z = Map::new();
        for t in 0..4 {
            if let Some((v, x)) = ss(k[t], e, f) {
                if k[..4].contains(&v) {
                    continue;
                }
                let mut l = k;
                l[t] = v;
                let inv = (0..4)
                    .flat_map(|a| ((a + 1)..4).map(move |b| (a, b)))
                    .filter(|&(a, b)| l[a] > l[b])
                    .count();
                l[..4].sort_unstable();
                put(&mut z, l, x * sign(inv as u32));
            }
        }
        for ([a, b, s], x) in roots([k[4], k[5], k[6]], i, up) {
            let mut l = k;
            l[4..].copy_from_slice(&[a, b, s]);
            put(&mut z, l, x);
        }
        z
    }
    fn rect(cp: u32, gp: u32, degree: usize, w: W) -> (Vec<K>, Map<(usize, K), Row>, usize) {
        let all: Vec<_> = (0..32usize).filter(|s| s.count_ones() % 2 == cp).collect();
        let mut keys = vec![];
        let mut maxgeo = 0;
        for mask in 0..65536u32 {
            if mask.count_ones() as usize != degree {
                continue;
            }
            let q: Vec<_> = all
                .iter()
                .enumerate()
                .filter_map(|(j, &s)| ((mask >> j) & 1 != 0).then_some(s))
                .collect();
            let (chunk, sg) = if degree == 4 {
                (q, 1)
            } else {
                (
                    all.iter()
                        .enumerate()
                        .filter_map(|(j, &s)| ((mask >> j) & 1 == 0).then_some(s))
                        .collect(),
                    -1,
                )
            };
            let ww: W = std::array::from_fn(|i| sg * chunk.iter().map(|&x| sw(x)[i]).sum::<i32>());
            let mut geo = 0;
            for a in 0..10 {
                for b in a + 1..10 {
                    for s in 0..32usize {
                        let g = suw([a, b, s]);
                        if s.count_ones() % 2 == gp && (0..5).all(|i| ww[i] + g[i] == w[i]) {
                            keys.push([chunk[0], chunk[1], chunk[2], chunk[3], a, b, s]);
                            geo += 1;
                        }
                    }
                }
            }
            maxgeo = maxgeo.max(geo);
        }
        let mut out = Map::<(usize, K), Row>::new();
        for (n, &k) in keys.iter().enumerate() {
            for ((a, b), c) in tr([k[4], k[5], k[6]]) {
                let mut t = k;
                t[4..].copy_from_slice(&[a, 0, b]);
                put(out.entry((0, t)).or_default(), n, c);
            }
            // degree 12 is represented by the dual of wedge four, via signed complement in the determinant line.
            for i in 0..5 {
                for (l, c) in degree_action(k, i, true, degree, &all) {
                    put(out.entry((i + 1, l)).or_default(), n, c);
                }
            }
        }
        (keys, out, maxgeo)
    }
    fn degree_action(k: K, i: usize, up: bool, degree: usize, all: &[usize]) -> Map<K, Q> {
        let mut z = Map::new();
        if degree == 4 {
            for (l, c) in action(k, i, up) {
                put(&mut z, l, c);
            }
        } else {
            let (e, f) = root(i, up);
            let occupied: Vec<_> = all
                .iter()
                .copied()
                .filter(|x| !k[..4].contains(x))
                .collect();
            let comp_sign = |holes: &[usize]| {
                sign(
                    holes
                        .iter()
                        .map(|x| all.binary_search(x).unwrap())
                        .sum::<usize>() as u32,
                )
            };
            for (h, &x) in occupied.iter().enumerate() {
                if let Some((y, c)) = ss(x, e, f) {
                    if !occupied.contains(&y) {
                        let mut l = k;
                        let t = l[..4].iter().position(|z| *z == y).unwrap();
                        l[t] = x;
                        l[..4].sort_unstable();
                        let h2 = occupied.iter().filter(|&&z| z < y && z != x).count();
                        put(
                            &mut z,
                            l,
                            c * sign((h + h2) as u32) * comp_sign(&k[..4]) * comp_sign(&l[..4]),
                        );
                    }
                }
            }
            for ([a, b, s], c) in roots([k[4], k[5], k[6]], i, up) {
                let mut l = k;
                l[4..].copy_from_slice(&[a, b, s]);
                put(&mut z, l, c);
            }
        }
        z
    }
    fn rr(x: i128, m: i128) -> Option<Q> {
        let bound = if m == P { 181 } else { 1_000_000_000 };
        let (mut a, mut b, mut t, mut u) = (m, x, 0, 1);
        while b.abs() > bound {
            let q = a / b;
            (a, b) = (b, a - q * b);
            (t, u) = (u, t - q * u);
        }
        (u != 0 && u.abs() <= bound).then(|| Q::n(b, u))
    }
    pub fn go() {
        let a: Vec<_> = std::env::args().collect();
        let raw = fs::read(&a[1]).unwrap();
        let sha = h(&raw);
        let mut ch = Map::new();
        for x in std::str::from_utf8(&raw)
            .unwrap()
            .lines()
            .filter(|x| x.starts_with("1408 Fock"))
        {
            let pre = x.split_ascii_whitespace().nth(1).unwrap().as_bytes();
            let cp = (pre[4] - b'0') as u32;
            let gp = (pre[10] - b'0') as u32;
            let b = x[x.find('[').unwrap()..]
                .split_once(']')
                .unwrap()
                .0
                .to_string()
                + "]";
            let w: W = serde_json::from_str(&b).unwrap();
            let t: Vec<usize> = serde_json::from_str(x.split_once(" grades ").unwrap().1).unwrap();
            for d in [4, 12] {
                assert!(ch.insert((d, cp, gp, w), t[d]).is_none());
            }
        }
        fs::create_dir_all(&a[2]).unwrap();
        let ds: Vec<usize> = if a.len() > 3 {
            vec![a[3].parse().unwrap()]
        } else {
            vec![4, 12]
        };
        for d in ds {
            for kind in [560, 144] {
                for chi in 0..2 {
                    for cp in 0..2 {
                        for gp in 0..2 {
                            let (top, probe) = projection(kind, chi);
                            let pb = pab(probe.clone(), top);
                            assert_eq!(src_apply(&pb, top), probe);
                            let all: Vec<_> =
                                (0..32usize).filter(|s| s.count_ones() % 2 == cp).collect();
                            let w = suw(top);
                            let expected = ch[&(d, cp, gp, w)];
                            let (keys, eq, maxgeo) = rect(cp, gp, d, w);
                            let mut comb = Map::<usize, M>::new();
                            let mut modulus = 1;
                            let mut proof = vec![];
                            let mut out = vec![];
                            let mut missing = vec![];
                            let mut pivot_columns = vec![];
                            for prime in [P, 65519, 65497, 65479] {
                                let mut ps = Map::<usize, M>::new();
                                let mut piv = vec![];
                                let mut maxrow = 0;
                                let mut operations = 0usize;
                                for (ord, r) in eq.values().enumerate() {
                                    let mut z: M = r
                                        .iter()
                                        .map(|(&k, &v)| {
                                            (
                                                k,
                                                (v.0 * pow(v.1, prime - 2, prime))
                                                    .rem_euclid(prime),
                                            )
                                        })
                                        .filter(|x| x.1 != 0)
                                        .collect();
                                    while let Some((&k, &x)) = z.first_key_value() {
                                        if let Some(p) = ps.get(&k) {
                                            operations += p.len();
                                            assert!(operations < 100_000_000);
                                            for (&j, &y) in p {
                                                mput(&mut z, j, -x * y, prime);
                                            }
                                        } else {
                                            let q = pow(x, prime - 2, prime);
                                            z.values_mut().for_each(|v| *v = *v * q % prime);
                                            maxrow = maxrow.max(z.len());
                                            piv.push([ord, k, x as usize]);
                                            ps.insert(k, z);
                                            break;
                                        }
                                    }
                                }

                                assert_eq!(
                                    keys.len() - ps.len(),
                                    expected,
                                    "degree={d} cp={cp} gp={gp} kind={kind} chi={chi}"
                                );
                                let cols: Vec<_> = ps.keys().copied().collect();
                                if modulus == 1 {
                                    pivot_columns = cols;
                                } else if pivot_columns != cols {
                                    continue;
                                }
                                let inv = pow(modulus % prime, prime - 2, prime);
                                for f in (0..keys.len()).filter(|i| !ps.contains_key(i)) {
                                    let mut z = M::from([(f, 1)]);
                                    for (&j, p) in ps.iter().rev() {
                                        let x = p
                                            .iter()
                                            .filter(|(k, _)| **k != j)
                                            .map(|(k, v)| *v * z.get(k).copied().unwrap_or(0))
                                            .sum::<i128>();
                                        mput(&mut z, j, -x, prime);
                                    }
                                    let v = comb.entry(f).or_default();
                                    for k in 0..keys.len() {
                                        let a = v.get(&k).copied().unwrap_or(0);
                                        let b = z.get(&k).copied().unwrap_or(0);
                                        let c = a + modulus * ((b - a) * inv).rem_euclid(prime);
                                        if c != 0 {
                                            v.insert(k, c);
                                        }
                                    }
                                }
                                modulus *= prime;
                                proof.push(json!({"prime":prime,"max_support":maxrow,"updates":operations,"pivots":piv}));
                                out.clear();
                                missing.clear();
                                for (&f, z) in &comb {
                                    let exact = z
                                        .iter()
                                        .map(|(&i, &x)| rr(x, modulus).map(|v| (i, v)))
                                        .collect::<Option<Row>>();
                                    if let Some(v) = exact.filter(|v| {
                                        eq.values().all(|r| {
                                            r.iter()
                                                .map(|(i, x)| *x * v.get(i).copied().unwrap_or(O))
                                                .fold(O, |x, y| x + y)
                                                == O
                                        })
                                    }) {
                                        let z: Map<K, Q> =
                                            v.iter().map(|(&i, &x)| (keys[i], x)).collect();
                                        let mut ev = Map::new();
                                        let mut moves = 0;
                                        for (word, c) in &pb {
                                            let mut stage = z.clone();
                                            for &i in word {
                                                let mut nxt = Map::new();
                                                for (&k, &a) in &stage {
                                                    for (l, b) in
                                                        degree_action(k, i, false, d, &all)
                                                    {
                                                        moves += 1;
                                                        put(&mut nxt, l, a * b);
                                                    }
                                                }
                                                stage = nxt;
                                            }
                                            add(&mut ev, &stage, *c);
                                        }
                                        assert!(!ev.is_empty());
                                        assert!(
                                            z.values().chain(ev.values()).all(|q| q.1 % P != 0)
                                        );
                                        let mut trv = Map::new();
                                        for (&k, &v) in &ev {
                                            for ((a, b), c) in tr([k[4], k[5], k[6]]) {
                                                let mut t = k;
                                                t[4..].copy_from_slice(&[a, 0, b]);
                                                put(&mut trv, t, v * c);
                                            }
                                        }
                                        assert!(trv.is_empty());
                                        out.push(json!({"free":f,"coordinates":ser(&z),"vstar_without_common_c":ser(&ev),"vstar_charge_groups":ev.keys().map(|k|[k[0],k[1],k[2],k[3]]).collect::<std::collections::BTreeSet<_>>().len(),"vstar_sparse_root_moves":moves}));
                                    } else {
                                        missing.push(f);
                                    }
                                }
                                if missing.is_empty() {
                                    break;
                                }
                            }
                            let r = json!({"schema":"p05-1408-hom4-highest-v1","degree":d,"charge_key":if d==4{"occupied increasing"}else{"hole increasing; signed complement via volume, sign=(-1)^sum(hole_ordinals)"},"probe_common_c_omitted":kind==560,"prime":P,"character_sha":sha,"charge":cp,"geometry":gp,"source":kind,"chirality":chi,"weight":w,"columns":keys.len(),"equations":eq.len(),"rank":pivot_columns.len(),"character_nullity":expected,"max_geometries_per_charge_tuple":maxgeo,"prime_passes":proof,"exact_kernel":out,"modular_only":missing});
                            let p = format!("{}/{d}-{cp}-{gp}-{kind}-{chi}.json", a[2]);
                            let tmp = format!("{p}.tmp");
                            fs::write(&tmp, serde_json::to_vec(&r).unwrap()).unwrap();
                            fs::rename(&tmp, p).unwrap();
                            eprintln!(
                                "d{d} cp{cp} gp{gp} {kind}/{chi} {}x{} rank {} exact {}/{}",
                                eq.len(),
                                keys.len(),
                                pivot_columns.len(),
                                out.len(),
                                expected
                            );
                        }
                    }
                }
            }
        }
    }
}
fn main() {
    frame::go();
}
