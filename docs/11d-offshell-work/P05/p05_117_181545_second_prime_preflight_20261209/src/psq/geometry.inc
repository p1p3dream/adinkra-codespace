const Q: i128 = 4293001441;
type Gm<K> = BTreeMap<K, i128>;
type Rhs = Gm<(usize, usize)>;
type GK = (usize, usize, usize);
fn mr(x: i128) -> i128 {
    x.rem_euclid(Q) as i128
}
fn mm(a: i128, b: i128) -> i128 {
    mr(i128::from(a) * i128::from(b))
}
fn mi(a:i128)->i128{let(mut r,mut n,mut s,mut t)=(Q,a.rem_euclid(Q),0,1);while n!=0{let q=r/n;(r,n,s,t)=(n,r-q*n,t,s-q*t);}assert_eq!(r,1,"nonunit geometry pivot");mr(s)}
fn ma<K: Ord + Copy>(a: &mut Gm<K>, b: &Gm<K>, s: i128) {
    for (&k, &x) in b {
        let y = mr(i128::from(a.get(&k).copied().unwrap_or(0)) + i128::from(mm(x, s)));
        if y == 0 {
            a.remove(&k);
        } else {
            a.insert(k, y);
        }
    }
}
fn unit<K: Ord>(k: K, x: i128) -> Gm<K> {
    Gm::from([(k, x)])
}
fn spin_left(i: usize, u: usize) -> Option<(usize, i128)> {
    let j = i.min(15 - i);
    let b = 1 << j;
    if (u & b != 0) != (i < 8) {
        return None;
    }
    let sg = |n: u32| if n % 2 == 0 { 1 } else { -1 };
    Some((
        u ^ b,
        sg((u & (b - 1)).count_ones())
            * if i < 8 {
                2 * sg((j & 5).count_ones())
            } else {
                1
            },
    ))
}
fn lift_compact(gs: &[M; 11], a: usize, b: usize) -> Vec<Gm<usize>> {
    // Physical spin label actions are on the untransposed active block.
    let sp = spin(gs, a, b);
    let mut out = vec![Gm::new(); 256];
    for i in 0usize..16 {
        for j in 0..16 {
            let h = if (i.min(15 - i) & 5).count_ones() % 2 == 0 {
                1
            } else {
                -1
            };
            let v = mm(mr(i128::from(-h * sp[i + 16][j + 16])), mi(8));
            if v == 0 {
                continue;
            }
            for (u, z) in out.iter_mut().enumerate() {
                if let Some((r, c)) = spin_left(15 - i, u) {
                    if let Some((w, d)) = spin_left(j, r) {
                        ma(z, &unit(w, v), c * d);
                    }
                }
            }
        }
    }
    out
}
fn rhs_act(sp: &[Gm<usize>], a: usize, b: usize, t: &Rhs) -> Rhs {
    let mut z = Gm::new();
    for (&(x, w), &v) in t {
        for (&k, &c) in &sp[w] {
            ma(&mut z, &unit((x, k), v), c);
        }
        if x != 11 {
            for (y, c) in rot(a, b, x) {
                if c != 0 {
                    ma(&mut z, &unit((y, w), v), 2 * c);
                }
            }
        }
    }
    z
}
fn basis(
    gs: &[M; 11],
    acts: &[(usize, usize, Vec<Gm<usize>>)],
    g: T,
    y: Rhs,
    count: usize,
) -> BTreeMap<GK, (T, Rhs)> {
    let mut q = std::collections::VecDeque::from([(g, y)]);
    let mut p = BTreeMap::<GK, (T, Rhs)>::new();
    while let Some((mut x, mut y)) = q.pop_front() {
        x.retain(|_, c| {
            *c = mr(i128::from(*c));
            *c != 0
        });
        while let Some((&i, &v)) = x.first_key_value() {
            if let Some((g, s)) = p.get(&i) {
                ma(&mut x, g, -v);
                ma(&mut y, s, -v);
            } else {
                let inv = mi(v);
                for a in x.values_mut() {
                    *a = mm(*a, inv)
                }
                for a in y.values_mut() {
                    *a = mm(*a, inv)
                }
                for (a, b, sp) in acts {
                    q.push_back((op(gs, *a, *b, &x), rhs_act(sp, *a, *b, &y)));
                }
                p.insert(i, (x.clone(), std::mem::take(&mut y)));
                break;
            }
        }
        assert!(
            y.is_empty(),
            "formal transport not well-defined; residual={y:?}"
        );
    }
    assert_eq!(p.len(), count);
    p
}
fn compile(gs: &[M; 11], h: &T, hi: &T, d: &T, di: &T, args: &[String]) {
    let f = fs::read_to_string(&args[2]).unwrap();
    let header = f.lines().next().unwrap();
    let hom = header == "map_id\tepsilon\tpair_mask\ta\tb\tspin\tresidue";
    assert!(
        hom || header
            == "chirality\tcompact_dim\tpair_mask\ta\tb\tspin\treal_num\tc_num\tdenominator"
    );
    assert!(hom, "requires a selected 1144 map ID");
    let mut input_keys = std::collections::BTreeSet::new();

    let c = 1808748429;
    let mut tensors = BTreeMap::<(String, i128, usize, usize), T>::new();
    let mut roles = BTreeMap::<(String, i128, usize), T>::new();
    for l in f.lines().skip(1) {
        if hom {
            let v: Vec<_> = l.split('\t').collect();
            assert_eq!(v.len(), 7);
            let e = v[1].parse::<i128>().unwrap();
            let nums: Vec<usize> = v[2..].iter().map(|n| n.parse().unwrap()).collect();
            let (m, a, b, s, w) = (nums[0], nums[1], nums[2], nums[3], nums[4]);
            assert!(
                e.abs() == 1
                    && [1, 3, 5, 7].contains(&(m as u16).count_ones())
                    && m < 65536
                    && a < b
                    && b < 11
                    && s < 32
                    && w < Q as usize
            );
            assert!(input_keys.insert((v[0],e,m,a,b,s)),"duplicate geometry row");

            if w != 0 {
                ma(
                    roles.entry((v[0].into(), e, m)).or_default(),
                    &unit((a, b, s), w as i128),
                    1,
                );
            }
            continue;
        }
        let x: Vec<i128> = l.split('\t').map(|s| s.parse().unwrap()).collect();
        assert_eq!(9, x.len());
        let key = (String::new(), x[0] as i128, x[1] as usize, x[2] as usize);
        let w = mm(mr(x[6] + i128::from(c) * x[7]), mi(mr(x[8])));

        if w != 0 {
            ma(
                tensors.entry(key).or_default(),
                &unit((x[3] as usize, x[4] as usize, x[5] as usize), w),
                1,
            );
        }
    }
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
    for ((name, e, m), z) in &roles {
        if z.is_empty() {
            continue;
        }
        assert!(
            tau(gs, z).values().all(|&x| mr(i128::from(x)) == 0),
            "gamma trace: {name} {e} {m}"
        );
        assert!(
            ip(z, pdot).values().all(|&x| mr(i128::from(x)) == 0),
            "p contraction: {name} {e} {m}"
        );
        let mut trace = gvec(gs, z, 1, 6, -2);
        ma(&mut trace, z, -2 * e * c);
        assert!(
            trace.values().all(|&x| mr(i128::from(x)) == 0),
            "chirality: {name} {e} {m}"
        );
        let u = ip(z, ndot);
        let mut proj = T::new();
        ma(&mut proj, &lift_n28(gs, &u), mi(28));
        let mut rem = z.clone();
        ma(&mut rem, &proj, -1);
        assert!(ip(&rem, ndot).values().all(|&x| mr(i128::from(x)) == 0));
        if !proj.is_empty() {
            tensors.insert((name.clone(), *e, 128, *m), proj);
        }
        if !rem.is_empty() {
            tensors.insert((name.clone(), *e, 432, *m), rem);
        }
    }
    let mut acts = vec![];
    for (j, &a) in E.iter().enumerate() {
        for &b in &E[j + 1..] {
            acts.push((a, b, lift_compact(gs, a, b)));
        }
    }
    let f = lift_compact(gs, 3, 7); // 2F, F=L(a3,a7).
    let mut rhs_hi = unit((3, 128), 2);
    for (&w, &x) in &f[128] {
        ma(&mut rhs_hi, &unit((2, w), x), 1);
    }
    let mut merged: Gm<(&str, i128, usize, usize, i128)> = Gm::new();
    for chi in [-1, 1] {
        let g = plus(&scale(h, 2), hi, -chi * c);
        let mut gm = T::new();
        ma(&mut gm, &g, mi(256));
        let u = plus(&scale(d, 2), di, -chi * c);
        let mut um = T::new();
        ma(&mut um, &u, mi(128));
        let b128 = basis(gs, &acts, gm, unit((11, 128), 1), 128);
        let b432 = basis(gs, &acts, um, rhs_hi.clone(), 432);
        for ((name, sg, dim, pm), t) in &tensors {
            let (sg, dim, pm) = (*sg, *dim, *pm);
            if sg != chi {
                continue;
            }
            let bp = if dim == 128 {
                &b128
            } else {
                assert_eq!(dim, 432);
                &b432
            };
            let mut t = t.clone();
            let mut y = Rhs::new();
            while let Some((&k, &x)) = t.first_key_value() {
                let (v, s) = &bp[&k];
                ma(&mut t, v, -x);
                ma(&mut y, s, x);
            }
            for ((a, w), x) in y {
                let native: Vec<(usize, i128)> = match a {
                    11 => vec![(11, 1)],
                    0 => vec![(0, 1)],
                    2..=5 => vec![(2 * a - 3, 1), (2 * a - 2, 1)],
                    7..=10 => vec![(2 * a - 13, mi(2)), (2 * a - 12, -mi(2))],
                    _ => panic!(),
                };
                for (a, d) in native {
                    let derivative = if a == 11 { -1 } else { a as i128 };
                    ma(
                        &mut merged,
                        &unit((name.as_str(), chi, pm, w, derivative), x),
                        d,
                    );
                }
            }
        }
    }
    let mut out = String::from(if hom { "map_id\t" } else { "" });
    out += "epsilon\tpair_mask\tw\tderivative\tcoefficient_mod_4293001441\n";
    for ((name, chi, pm, w, a), x) in &merged {
        if hom {
            out += name;
            out.push('\t');
        }
        out += &format!("{chi}\t{pm}\t{w}\t{a}\t{x}\n");
    }
    fs::write(&args[3], out).unwrap();
    let records = merged.len();
    if hom {
        let mut columns = BTreeMap::<&str, Gm<(i128, usize, usize, i128)>>::new();
        for ((name, e, m, w, a), v) in &merged {
            columns
                .entry(name)
                .or_default()
                .insert((*e, *m, *w, *a), *v);
        }
        let mut piv = BTreeMap::<(i128, usize, usize, i128), Gm<(i128, usize, usize, i128)>>::new();
        let expected = columns.len();

        let mut independent = vec![];
        for (name, mut v) in columns {
            while let Some((&k, &a)) = v.first_key_value() {
                if let Some(b) = piv.get(&k) {
                    ma(&mut v, b, -a);
                } else {
                    let inv = mi(a);
                    for x in v.values_mut() {
                        *x = mm(*x, inv);
                    }
                    piv.insert(k, v);
                    independent.push(name);
                    break;
                }
            }
        }
        assert_eq!(piv.len(),expected,"marked source columns lost rank in geometric transport");
        eprintln!(

            "native geometry column rank {} at 4293001441, independent IDs {independent:?}; no terminal implication",
            piv.len()
        );
    }
    eprintln!(
        "compiled {} nonzero pair slots to {records} terms",
        tensors.len()
    );
}
