mod four {
    include!("ten_sparse.rs");
    type P = [i128; 4];
    fn dot(x: P, y: P) -> i128 {
        (0..4).map(|j| x[j] * y[j]).sum()
    }
    fn sum(x: P, y: P, t: i128) -> P {
        std::array::from_fn(|j| x[j] + t * y[j])
    }
    fn gcd(a: i128, b: i128) -> i128 {
        if b == 0 {
            a.abs()
        } else {
            gcd(b, a % b)
        }
    }
    fn prim(x: P) -> P {
        let g = x.iter().copied().fold(0, gcd).max(1);
        x.map(|i| i / g)
    }
    fn unit(j: usize) -> P {
        std::array::from_fn(|k| i128::from(j == k))
    }
    // Strict positivity of every coordinate plus homogeneous weak inequalities.
    // Eliminate one positive variable at a time. Every variable retained is positive.
    fn test(raw: &[P], strict: P) -> bool {
        let mut s = M::new();
        for &x in raw {
            if x.iter().any(|&v| v < 0) {
                s.insert(prim(x), false);
            }
        }
        if strict == [0; 4] {
            return false;
        }
        if strict.iter().any(|&v| v < 0) {
            s.insert(prim(strict), true);
        }
        for _ in 0..4 {
            if s.is_empty() {
                return true;
            }
            if s.keys().any(|x| x.iter().all(|&v| v <= 0)) {
                return false;
            }
            let k = (0..4)
                .min_by_key(|&i| {
                    let l = s.keys().filter(|x| x[i] < 0).count();
                    let h = s.keys().filter(|x| x[i] > 0).count();
                    if l + h > 0 {
                        l * (h + 1)
                    } else {
                        usize::MAX
                    }
                })
                .unwrap();
            let mut next = M::new();
            for (&x, &a) in &s {
                if x[k] == 0 {
                    *next.entry(x).or_insert(false) |= a;
                }
                if x[k] >= 0 {
                    continue;
                }
                let mut q = x;
                q[k] = 0;
                if q.iter().all(|&v| v <= 0) {
                    return false;
                }
                if q.iter().any(|&v| v < 0) {
                    next.insert(prim(q), true);
                }
                for (&y, &b) in &s {
                    if y[k] <= 0 {
                        continue;
                    }
                    let r = prim(std::array::from_fn(|j| x[j] * y[k] - y[j] * x[k]));
                    if r == [0; 4] && (a || b) {
                        return false;
                    }
                    if r.iter().any(|&v| v < 0) {
                        if r.iter().all(|&v| v <= 0) {
                            return false;
                        }
                        *next.entry(r).or_insert(false) |= a || b;
                    }
                }
            }
            s = next;
        }
        assert!(s.is_empty());
        true
    }
    fn feasible(raw: &[P]) -> bool {
        test(raw, [1; 4])
    }
    fn pf(w: W) -> i128 {
        (0..5).map(|i| (w[i] + 8 - 2 * i as i64) as i128).product()
    }
    fn below(w: W, u: W) -> bool {
        w[0] % 2 == u[0] % 2 && (0..5).all(|i| w[i] >= u[i] && (i == 4 || u[i] >= w[i + 1]))
    }
    fn scale(w: W) -> i128 {
        if w[0] % 2 == 1 {
            1581170716125
        } else {
            16605388800
        }
    }
    pub fn run() {
        let mut a = data();
        for l in include_str!("ten_integer.log").lines().skip(1) {
            let t = nums(l);
            let i = a.keys.binary_search(&label(&t)).unwrap();
            for e in t[5..].chunks(6) {
                a.pf.entry(label(e)).or_insert([0; N])[i] = e[5];
            }
        }
        let mut spec = M::<W, Vec<Vec<(i64, i64)>>>::new();
        for line in include_str!("ten_spectra.log")
            .lines()
            .chain(include_str!("ten_axes.log").lines())
        {
            let v = nums(line);
            let b = spec.entry(label(&v)).or_insert_with(|| vec![vec![]; N]);
            for e in v[5..].chunks(3) {
                b[e[0] as usize].push((e[1], e[2]));
            }
        }
        let mut out = vec![];
        let mut counts = [0; 5];
        for l in include_str!("ten_four_clauses.log")
            .lines()
            .filter(|l| l.starts_with("list "))
        {
            let z = nums(l);
            let ids: [usize; 4] = std::array::from_fn(|i| z[i] as usize);
            let r = |v: &Row| ids.map(|i| v[i] as i128);
            let mut rules: Vec<_> = constraints(&a).iter().map(r).collect();
            if !feasible(&rules) {
                counts[0] += 1;
                continue;
            }
            let possible = |v: P, rules: &[P]| {
                let mut h = rules.to_vec();
                h.push(v.map(|x| -x));
                feasible(&h)
            };
            let mut mono = vec![];
            let mut lift = vec![];
            let mut by = M::<W, Vec<(W, M<i128, P>)>>::new();
            for (&u, t) in &spec {
                let mut es = M::new();
                for (i, &id) in ids.iter().enumerate() {
                    for &(j, m) in &t[id] {
                        es.entry(j as i128).or_insert([0i128; 4])[i] = m as i128;
                    }
                }
                if es.is_empty() {
                    continue;
                }
                for (&w, v) in &a.rows {
                    let d = r(v);
                    if d == [0; 4] || !below(w, u) {
                        continue;
                    }
                    by.entry(w).or_default().push((u, es.clone()));
                }
            }
            for (&w, list) in &by {
                let d = r(&a.rows[&w]);
                let price = a.pf.get(&w).map_or([0; 4], r);
                for (u, es) in list {
                    if es.len() != 1 {
                        continue;
                    }
                    let slope = *es.keys().next().unwrap();
                    let e = std::array::from_fn(|i| pf(*u) * price[i] - slope * scale(*u) * d[i]);
                    mono.extend([e, e.map(|x| -x)]);
                    if pf(*u) == 0 {
                        continue;
                    }
                    for (v, degs) in list {
                        for j in degs.keys() {
                            if j * pf(*u) == slope * pf(*v) {
                                continue;
                            }
                            let mut ok = d.map(|x| -x);
                            for (k, s) in degs {
                                if j != k {
                                    ok = sum(ok, *s, 1);
                                }
                            }
                            lift.push(ok);
                        }
                    }
                }
            }
            rules.extend(mono);
            if !feasible(&rules) {
                counts[1] += 1;
                continue;
            }
            rules.extend(lift);
            if !feasible(&rules) {
                counts[2] += 1;
                continue;
            }
            let m = NAMES.map(|w| r(&a.rows[&w]));
            let mut cool = true;
            while cool && feasible(&rules) {
                cool = false;
                let mut eq = vec![];
                for (&w, t) in &a.pf {
                    let v = r(t);
                    if v != [0; 4] && !test(&rules, r(&a.rows[&w])) {
                        eq.push(v);
                    }
                }
                if !test(&rules, m[1]) && !test(&rules, sum(m[6], m[0], -1)) {
                    eq.push(sum(r(&a.cost), m[0], -11));
                }
                if [0, 2, 5].iter().all(|&j| !test(&rules, m[j]))
                    && !test(&rules, sum(m[6], m[1], -1))
                {
                    eq.push(sum(r(&a.cost), m[1], 9));
                    rules.extend([sum(m[3], m[1], -1), sum(sum(m[3], m[4], 1), m[1], -3)]);
                }
                for v in eq {
                    if !rules.contains(&v) || !rules.contains(&v.map(|i| -i)) {
                        cool = true;
                        rules.extend([v, v.map(|i| -i)]);
                    }
                }
            }
            if !feasible(&rules) || !test(&rules, sum(m[8], m[9], 1)) {
                counts[3] += 1;
                continue;
            }
            counts[4] += 1;
            out.push(ids);
        }
        println!("exact elimination {counts:?}");
        let target: Vec<[usize; 4]> = include_str!("ten_four_rank.log")
            .lines()
            .filter(|s| s.starts_with("list "))
            .map(|s| {
                let v = nums(s);
                std::array::from_fn(|i| v[i] as usize)
            })
            .collect();
        for id in &out {
            println!("retained {id:?}");
        }
        assert_eq!(out, target);
        assert_eq!(out.len(), 10);
        assert!(!test(&[[1, -1, 0, 0], [-1, 1, 0, 0]], [1, -1, 0, 0]));
        assert!(test(&[[1, -1, 0, 0]], [1, -1, 0, 0]));
        assert!(!test(
            &[[-1, 1, 0, 0], [0, -1, 1, 0], [0, 0, -1, 1], [1, 0, 0, -1]],
            [1, -1, 0, 0]
        ));
        println!(
            "independent support match; strict equality and omitted constraint controls passed"
        );
    }
}
fn main() {
    four::run();
}
